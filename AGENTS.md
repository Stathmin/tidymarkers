# Agent instructions — tidymarkers

Project-specific rules for agents working in this repository. Read these before
changing anything, then read `README.md`, `CONTRIBUTING.md`, `ROADMAP.md` (the open
queue) and `VALIDATION.md` (what the rules rest on).

## Running anything (read first — the environment is NOT the default library)

The lockfile targets **R 4.6.1 / Bioconductor 3.23**. On this machine that R is
`/opt/R-4.6.1`; the default `/usr/bin/R` (4.5) does **not** match the lockfile and
cannot load the renv library. No `.Rprofile`/`renv/` is committed on purpose
(activation would make `R CMD build` run against an empty library; see README
§Reproducibility). Run `Rscript` from the project root; activate renv manually
only when you need the pinned snapshot. The external tools (OligoArrayAux) live in
`.tools/` and are found by the package at run time.

Always prefix commands with:

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
```

`R_LIBS_USER` is not the project library, and the `.tmp-rt/lib` path in old handoffs
is dead. `R_LIBS_SITE` puts the R 4.6.1 site library after the two system ones; check
it with `vapply(c("GenomicRanges", "Rsamtools", "TmCalculator", "tidygraph",
"DECIPHER"), requireNamespace, logical(1), quietly = TRUE)` → all `TRUE`.
Do **not** set `R_LIBS` to that path: R then puts it first and loads system-R's
`rlang.so`, and every package needing rlang fails with
`undefined symbol: R_MakeMissingBinding`. `ggforce` is the tell: it resolves and
`GenomicRanges` does not (or the reverse) means the library order is wrong.
`/opt/R-4.6.1/lib/R/library/ggforce` is a broken 0.5.0 build
(`undefined symbol: R_getRegisteredNamespace`); the working copy is 0.4.2 from
`/usr/lib/R/site-library`, and the package only uses `facet_zoom` and `geom_arc`.

`/tmp` is a 15 GB tmpfs here and is often nearly full. A tool that cannot write
its index fails in a way that reads like a package bug: `Rsubread`'s
`buildindex()` prints "successfully built" after writing only its log, and
`align()` then stops with `Error in .stop_quietly():` (ADR 0138). Point `TMPDIR`
at the workspace disk for the heavy cross-checks:

```sh
mkdir -p /root/development/.tmp-epic
TMPDIR=/root/development/.tmp-epic Rscript dev/test.R '^genome$'
```

### R behaviour on this build that has bitten real work

These are measured on R 4.6.1 here, not general R folklore. Each one silently
returned a wrong answer before it was found, so treat the symptoms as a signal
to check the idiom, not to lengthen the code. The six base-R claims below are
re-measured by `dev/check-idioms.R` on every gate run: when this build changes
one, the gate says so, not a reader.

- **`%in%` maps an unknown to `FALSE` and never looks inside a string.**
  `NA %in% c("A", "C")` is `FALSE`, while `match(NA, c("A", "C"))` is
  `NA_integer_`;
  `"AC" %in% c("A", "C")` is also `FALSE`. The answer has `length(x)`, so
  `isTRUE()` on a vector answer keeps only the first member. Use
  `!is.na(match(x, code))` whenever the answer may be unknown (ADR 0154).
- **`which()` skips an `NA`, and a logical `NA` index answers `NA` in place.**
  `which(c(TRUE, NA, TRUE))` is `c(1L, 3L)`; `c(1, 2, 3)[NA]` is
  `c(NA, NA, NA)` and `c(1, 2, 3)[c(TRUE, NA, TRUE)]` is `c(1, NA, 3)`. A
  length-0 answer makes `x[[i]]` throw instead of reporting "no hit". Resolve
  `NA` before the lookup.
- **`substr()` is vectorised over `x`, not over `from`/`stop`.** It returns
  `length(x)` values: `substr(c("abcd", "efgh"), 1, 2)` is `c("ab", "ef")`, but
  `substr("ACGT", 1:3, 2:4)` is `"AC"` — the first slice only, while
  `substring("ACGT", 1:3, 2:4)` gives `c("AC", "CG", "GT")`. Use
  `substring()` for per-position slices, `substr()` for one slice per string.
- **`c()` on a matrix unlists every element.**
  `length(c(matrix(1:6, 2), TRUE, FALSE))` is `8`, not `4`: the logicals land
  after all six cells. `as.vector()` when you need the length.
- **`paste0()` treats a zero-length argument as empty text, not as empty
  output.** `paste0("x: ", character(0))` is `"x: "`, and
  `length(paste0("x: ", character(0)))` is `1`, so a message vector built from a
  possibly-empty subset grows a bare prefix instead of nothing. Build each
  message inside `vapply()` over the subset, or guard the subset with
  `if (any(...))`.
- **`x[cbind(i, j)]` is pairwise only when `x` is a matrix.** A matrix and a
  data frame answer pairwise (`m[cbind(c(1, 1), c(1, 2))]` is `c(1L, 3L)`); an
  atomic vector flattens the index matrix instead
  (`v[cbind(c(1, 1), c(1, 2))]` returns four values). Build a linear index for a
  vector.
- `pkgload::load_all()` caches a compiled/lazyloaded copy: if a function you
  edited still behaves like the old body, `recompile = TRUE`.
- **`load_all()` defaults to `helpers = TRUE`**, which sources
  `tests/testthat/helper-oligoarrayaux.R` and prepends `.tools/bin` to `PATH`;
  `oligoarrayaux_paths()` also walks up from `getwd()`. A test for the
  _absent_-tool branch therefore needs `helpers = FALSE` **and** a cwd outside
  the repo, or the tool is found and the branch never runs.
- **`BSgenome` sequence-cache entries are weakly linked.** A mock written into
  `@.seqs_cache` with a bare `assign()` records no link, so GC evicts it
  mid-proof and the test silently reports "no collision". Pin
  `link_counts[[name]] <- 1e6L`.
- **`roxygenise(load_code = "source")` drops S3 method attribution.** It rewrites
  every `\method{plot}{marker_assay}(...)` usage in `man/` to a plain
  `plot.marker_assay(...)`, so an audit run leaves eleven changed `.Rd` files that
  are worse than `HEAD`. Audit links with plain `roxygenise()`. Note the gate
  compares `man/` before/after, not against `HEAD`, so that drift passes
  `dev/check.R` — revert it rather than committing it.

Then the usual commands:

```sh
# load the package from source
Rscript -e 'pkgload::load_all(".")'
# fast tests (core contracts; external cross-checks skip)
Rscript dev/test.R
# the same, one file/scheme, and the full external suite
Rscript dev/test.R crispr
Rscript dev/test.R --full          # Opt-in; R CMD check always runs it
# the internal gate (styler, lintr, roxygen sync, figures, install smoke)
Rscript dev/check.R              # add --full for R CMD check, --no-render to skip figures
```

If `pkgload::load_all()` cannot find a dependency, run `Rscript dev/install-deps.R`.
It installs the hard `Imports`, the small dev/test tools and the package itself; add
`--with-suggests` only when you need the heavy annotation/BLAST/Rsubread cross-checks.
Tests never install anything: `dev/test.R` stops if the package is not installed.
`renv::restore()` also works but restores the historical 262-package snapshot and is
much slower. Do **not** conclude the code or deps are missing.

## When something is slow, profile before editing

A straight pipeline with nested helpers hides its cost. Profile it, do not guess:

```sh
Rscript -e 'Rprof("x.out", interval = 0.01); <the call>; Rprof(NULL)'
Rscript -e 'summaryRprof("x.out")'
```

- `summaryRprof()` aggregates by function name and **hides callers**. When the
  question is "who repeats this?", parse the raw `x.out` lines and read the
  innermost frame together with its parent; `rle()` the parent chain to find the
  repeated run.
- A profile dominated by `validObject` / `initialize` / `getClassDef` /
  `standardGeneric` / `getClassesFromCache` is **S4 object construction**, not
  the algorithm. The fix is to build fewer objects, not to rewrite the maths.
- A grid search multiplies every axis. Count the objects a call builds (strands x
  lengths x positions x bases) before optimising any one of them.
- Fix the cheap doomed path first: when the whole grid is built and then
  discarded, answer the discard condition before the grid exists.
- RDF export is not an R debugging standard (it is an interchange format, and R's
  call graph knows nothing about it). `Rprof` is the standard here.

## Reading the literature (never from memory)

The scientific sources behind `inst/extdata/scientific_sources.csv` live in the
operator's Zotero library, collection `tidymarkers — marker design sources`
(`4RSE6KC2`, tag `merovingen:tidymarkers`). At the 2026-11 sweep the collection held
119 records, all with a DOI and 42 with a full-text attachment. Exactly one row of
`scientific_sources.csv` is `DOI-UNRESOLVED` — `lamp_mismatch_scan_negative`, which
is a documented negative search, not a paper. Read the full text through Merovingen's
read-only MCP lane before you rely on a claim:

```sh
cd /root/development/Merovingen
ZOTERO_MCP_ENABLED=true ZOTERO_MCP_MODE=live .venv/bin/python \
  data/scratch/reports/scripts/zotero_read_items.py <ITEM_KEY>   # -> /tmp/read/<KEY>.md
ZOTERO_MCP_ENABLED=true ZOTERO_MCP_MODE=live .venv/bin/python \
  data/scratch/reports/scripts/zotero_quote.py --grep "phrase"  # phrase across the library
```

From Python, the tools are `zotero_get_collection_items`, `zotero_get_item_metadata`,
`zotero_get_item_fulltext`, `zotero_get_pdf_outline` and `zotero_read_pdf_pages` in
`src.tools.readonly.zotero_bridge` (allowlist `zotero/allowlist.v1.yaml`).
Writes to the library are an operator action (ADR-0037) — an agent cites, it does
not add records. Check the `claim` column of `scientific_sources.csv` against the
sentence in the fulltext, not against the title: a title can neither confirm nor
refute a number. A source without an attachment is cited only for what is visible
in its abstract, and the gap is noted in `access_detail`.

## Merge gate

`Rscript dev/check.R` must pass (with the env above). It is the local equivalent
of CI: `.github/workflows/R-CMD-check.yaml` runs `R CMD check --as-cran` on push
and pull request, while `dev/check.R` also gates style, roxygen sync, figures and
artifact hashes. `--full` adds `R CMD check --as-cran` locally.

## Conventions

- tidyverse style (`|>`, `.data$`, `snake_case`); `styler` + `lintr` clean.
- New behaviour → a test in `tests/testthat/`; significant change → `NEWS.md` +
  `ROADMAP.md`.
- Keep the tree minimal; prefer editing existing files.

## Current work

The open queue is the `- [ ]` items in `ROADMAP.md`. As of 2026-12-09 it is
empty: 0 open, 175 `[x]`, 24 `[—]` (each deferred row names its blocker and
return gate). The closure marker is `dev/runlogs/roadmap-complete`.
`T-DEBT-CLEAN.3` (a `marker_doomed` row in `marker_design_checks()`) and
`T-DEBT-CLEAN.4` (keep the killed panel locus as the exact-off-target door's
documented outcome) are closed `[x]` rows.

`N-T02` and `T-PCR-DOOMED-SCAN` are closed (`[x]` rows); they are named here
only so a reader does not reopen them. `ZV185` is not open work either: it is
deferred to the operator (decision of 2026-12-01) on where the RPA anchor
score is reported. The 2026-11-27 integration programme and the DAG rebuild
(`dev/dag-rebuild-plan.md`, §8 closed 2026-11-19) are finished.

## Operating rules for an agent in this repo (2026-12-13)

These are binding, the same way the environment block is.

- **Report only what a command showed.** Every status line is either
  `VERIFIED <command> -> <output>` or `ASSUMED <why>`. "Pre-existing" is
  forbidden without a per-test table: name each fail/error and run only that
  test at the base commit (never a full suite on the baseline); the single full
  suite runs on the merged head.
- **No budgets.** Session context, wall-clock and token cost are properties of
  the agent, not of the task. Never shorten scope, skip a gate or write "given
  constraints" because of them. If context runs out: write the state into
  `TASKS.md` plus a commit and continue in a new session.
- **No shims.** A symbol replaced by the plan grammar is deleted, with every
  reference fixed in the same commit (ADR 0233). `dev/check-no-ghost.R` proves
  it. Never add `deprecated()` wrappers or aliases.
- **Measure before and after, always.** Stage timers, counters and `Rprof` by
  default; artifacts under `docs/metrics/profile/<date>-<label>/`. A change is
  claimed as speed only when the dominant stage falls materially; otherwise it
  is claimed as architecture, or reverted.
- **Read first.** README, AGENTS, ROADMAP + archive, every ADR the task
  touches, and the process skills. A report without `read:` and
  `adr_summary:` is not accepted.
- **Steer a running agent through the API**, not `opencode run -s`:
  `opencode api post /api/session/<id>/prompt --data '{"text":"..."}'`.
