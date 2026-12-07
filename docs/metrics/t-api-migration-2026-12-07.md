# T-API-MIGRATION — public API is the plan grammar

Date: 2026-12-07. Task: sprint 2026-11-30, `T-API-MIGRATION`.
Branch: `main` (one writer). ADR: `docs/adr/0225-public-api-is-the-plan-grammar.md`.

The nominal sprint branch deadline (18:00) had already passed when this worker
started at 19:24 MSK; the clock is recorded here rather than hidden. No
orchestrator channel exists in the repository, so every choice is recorded in
this file and in ADR 0225.

## Goal

After `T-GRAMMAR-DSL` the package has two design paths: the plan grammar
(`marker_plan()` + `marker_solve()`) and the older flag-heavy entry points.
This task makes the grammar the public path, migrates the executable examples,
scripts and public tests to it, and gives every legacy entry either a
`lifecycle::deprecate_warn()` wrapper or a documented removal.

The boundary is explicit: **public** means a row with `user_facing = TRUE` in
`docs/user-api-surface.csv`. That is the same ledger the user-API gate reads, so
the claim is checkable, not prose.

## Public surface

| measure | before | after |
|---|---|---:|
| exports in `NAMESPACE` | 170 | 171 (`marker_crate_policy()`) |
| `docs/user-api-surface.csv` rows | 224 | 225 |
| `user_facing = TRUE` | 157 | 144 |
| `user_facing = FALSE` | 67 | 81 |
| user-facing exports with > 8 formals | 19 | 0 |

Reclassified as internal (`user_facing = TRUE` → `FALSE`):

- per-scheme registry designers: `design_sanger_marker()`,
  `design_castpcr_marker()`, `design_crispr_marker()`,
  `design_snapshot_marker()`, `design_taqman_marker()`, `design_dpcr_marker()`,
  `design_lamp_marker()`, `design_rpa_marker()`,
  `design_indel_size_marker()`, `design_ssr_marker()`;
- assembly / orchestration: `assemble_kasp_assay()`,
  `assemble_primer_assay()`, `marker_locus_crate()`,
  `marker_design_panel()`.

They stay exported because the registry and existing callers use them;
`user_facing = FALSE` says they are not the supported public entry. The public
single-locus and panel entry is the plan grammar, and the batch entry stays
`design_kasp_markers()` (8 formals).

## Deprecated APIs and call counts

Counts are `git grep -o -E '\bNAME\('` over tracked files at `HEAD`
(`720ac2e3`), before this migration. They count occurrences, not distinct
programs; `R/` includes the definition and internal registry references.

| API | occurrences at HEAD | disposition |
|---|---:|---|
| `assemble_kasp_assay()` | 333 | internal; examples migrated to `marker_solve()` |
| `marker_targets()` | 224 | crate policy split out; `type =` removed |
| `design_kasp_markers()` | 153 | kept public; trap flags docs-only deprecated (ADR 0224) |
| `pick_target_snp()` | 115 | `variant_id =` removed |
| `marker_design_panel()` | 90 | internal; plan grammar is the public panel entry |
| `assemble_primer_assay()` | 68 | internal |
| `marker_locus_crate()` | 69 | internal |
| `design_lamp_marker()` | 61 | internal registry designer |
| `design_sanger_marker()` | 55 | internal registry designer |
| `design_crispr_marker()` | 44 | internal registry designer |
| `marker_genome_index()` | 43 | `verify =` removed |
| `design_taqman_marker()` | 35 | internal registry designer |
| `design_indel_size_marker()` | 33 | internal registry designer |
| `kasp_mix_recipe()` | 31 | `as_uM =`, `com_uM =` → `working_uM =` |
| `design_ssr_marker()` | 32 | internal registry designer |
| `design_rpa_marker()` | 25 | internal registry designer |
| `design_snapshot_marker()` | 20 | internal registry designer |
| `marker_phase_locus()` | 20 | `beagle =`, `java =`, `threads =` → `phasing =` |
| `design_dpcr_marker()` | 17 | internal registry designer |
| `design_castpcr_marker()` | 14 | internal registry designer |
| `design_marker()` | 9 | `lifecycle` warning → `design_auto_marker()` |
| `write_kasp_results()` | 7 | `lifecycle` warning → `write_marker_results()` |
| `criterion_tbl()` | 11 | not exported; `calibrated =` stays docs-only (batch `note`) |

Runtime deprecations added under version 0.4.1:

- `design_marker()` → `design_auto_marker()`;
- `write_kasp_results()` → `write_marker_results()`;
- legacy `marker_crate(gwas, dossier, genome, ...)` → `marker_crate(plan)`.

The four `design_kasp_markers()` trap arguments and the `calibrated` argument
of the internal, unexported `criterion_tbl()` remain a **documented** soft
deprecation only. A runtime warning would be captured by the batch into its
`note` column and change a documented verdict field; ADR 0224 records why for
the trap flags, and the full test run caught the same effect for
`criterion_tbl()` before it was reverted.

## Argument changes

| function | before | after | formals |
|---|---|---|---:|
| `marker_targets()` | `data, chrom, pos, ref, alt, alt2, type, label, strand, allow_linked_targets, ld_min, maf_min, dossier` | `data, chrom, pos, ref, alt, alt2, label, strand` | 13 → 8 |
| `marker_crate_policy()` (new) | — | `allow_linked_targets, ld_min, maf_min, dossier` | 4 |
| `pick_target_snp()` | `... variant_id, clean_3p, ...` | `variants, genome, gene, clean_3p, specificity_candidates, BPPARAM, scheme, max_tries` | 9 → 8 |
| `marker_genome_index()` | `... dir, threads, verify` | `crop, build, strategy, cache_dir, chrom_map, chroms, dir, threads` | 9 → 8 |
| `kasp_mix_recipe()` | `... as_uM, com_uM ...` | `... working_uM = c(AS1 =, AS2 =, COM =) ...` | 9 → 8 |
| `marker_phase_locus()` | `... beagle, java, threads` | `... phasing = list(beagle, java, threads)` | 10 → 8 |

The first cut of `working_uM` used the `AS1` value for both allele-specific
primers. The final code reads `AS1`, `AS2` and `COM` independently and a test
(`the two allele-specific primers keep their own working concentration`) pins
that; the defaults are still 12/12/30.

`marker_targets(type = )` is removed rather than moved: the type is already
derived from the alleles by the target normaliser, and no live caller passed
it except the plan grammar's own tests. `marker_genome_index(verify = )` was
never passed by a caller; downloads are verified by default.
`pick_target_snp(variant_id = )` had no live caller (one commented example now
filters with `dplyr` directly).

## Gate

New `dev/check-api-size.R`, wired into the existing `dev/check.R` user-API
step (no new gate banner): every export with `user_facing = TRUE` must have at
most 8 formals. It self-tests its own scanner with a 9-formal fixture, then
reports:

```
ok every user_facing export has at most 8 arguments (127 checked)
```

The 144 `TRUE` rows include S3 methods and aliases that the scanner resolves to
their exported function; 127 distinct exported units are checked.

`R CMD check` is run on the tarball with `_R_CHECK_FORCE_SUGGESTS_=false` (the
six heavy Suggests are not installed here, as in `dev/check.R`) and with
`--no-tests`: the full suite already ran once through `dev/test.R --full`, and
`dev/check.R` deliberately does not run it a second time inside `R CMD check`.

## Verification

- Final `Rscript dev/check.R --quick` → `all checks passed` after the
  BiocCheck repairs (roxygen, styler, lintr, all ledgers, user API, API-size,
  docs, artifacts).
- Full `dev/check.R --full` with an empty `R_USER_CACHE_DIR`: 49098 pass /
  1 fail / 39 skip. The single failure is the pre-existing
  `test-invariants.R:290` cell below; `test-plan.R` passes its 180 assertions
  with the empty cache and skips the five cache-dependent cases.
  `docs/artifacts` is fresh; `R CMD check` therefore stops only on that one
  assertion.
- BiocCheck reaches its allowlisted result: 1 ERROR (support site) and
  1 WARNING (`.Deprecated`), after the E1 and `set.seed()` repairs below.
- `Rscript dev/test.R mix-recipe` → 61 pass after the `working_uM` fix.
- `Rscript dev/test.R 'plan|crate|mix|phase|target|output'` → 696 pass at the
  first run; the 6 errors were the `lifecycle` deprecation spec (`what` must be
  a single function call) and two crate tests still passing policy to
  `marker_targets()`. Fixed; `crate|crate-plan` then passed 518/518.
- `git grep` confirms the public examples in `README.md`, all four KASP
  vignettes and the three executable scripts now use
  `marker_plan() + marker_targets() + marker_context() + marker_tech()` and
  `marker_solve()`; no `assemble_kasp_assay()` remains in those files.
- No `test_that()` block exercises both design paths, except two deliberate
  equivalence tests: `plan trap layers and the batch wrapper agree`
  (`test-competitive-homologs.R`) and the mocked registry test in
  `test-plan.R`, which asserts that `marker_solve()` reaches every scheme.
  Unit tests of an internal seam (`assemble_kasp_assay()`,
  `assemble_primer_assay()`, `marker_locus_crate()`, `marker_design_panel()`)
  stay in their own blocks; `test-alignment.R` is one file where a
  legacy-engine test and a plan-layer test sit side by side, each in its own
  block.

## Known environment failures, not regressions

Three `test-plan.R` assertions (`all(report$ok)`, `marker_primers()` and
`marker_tubes()` on the solved example) fail on this machine's warm demo cache
because the cached TAIR10 genome gives the first example target more than one
exact genome match (`pair: Every screened pairing has a primer with more than
one exact genome match`). CI run 47863521195 at `720ac2e3` failed on the same
three assertions on macOS and Windows, and `T-DEBT-CLEAN.4` is the open item
for them; the gate's `dev/test.R --full` points `R_USER_CACHE_DIR` at an empty
directory, where `test-plan.R` passes 180 and skips the five cache-dependent
cases. They are reported here rather than waived or edited out of the tests.

`test-invariants.R:290` (`ZW0 M5`) also fails on this machine: one of six
pinned synthetic cells no longer designs, so `covered` is 5 instead of 6. The
test calls `marker_design_at()`, a path this migration did not touch. A clean
`HEAD` worktree at `720ac2e3` fails the identical assertion at the identical
line (14-minute run, log
`/root/development/.tmp-epic/head-invariants.log`), so it is a pre-existing
designability baseline on this machine, not a regression. Because `R CMD check`
runs the full suite, it reports this one failure; the packaged code, docs and
examples themselves are clean (the check log names only this assertion).

## BiocCheck repair found by the full gate

The first `--full` run exposed two BiocCheck regressions that were not in the
migration plan: the E1 runnable-example ratio and a forbidden `set.seed()`.

- E1 (`checkExportsAreDocumented`) sat at 132/168 = 0.786, below the 0.80
  gate, before this task; the new `marker_crate_policy()` page could not lift
  it by itself. Three pages now have runnable examples: `primer_thermo()` and
  `fold_amplicon()` need no engine (they report `NA`/`unknown` without it), and
  `assemble_kasp_assay()` keeps only its engine call inside `\dontrun{}`. The
  ratio is now 136/169 = 0.8047, recomputed with the ledger method in ROADMAP
  `ZY9`.
- `R/marker_export_outcomes.R` used `set.seed(NULL)` for the export salt.
  BiocCheck forbids it even under `withr::with_preserve_seed()`; the draw now
  uses `withr::with_seed(clock + pid)`, which still leaves the caller's stream
  untouched. `test-outcomes-crate.R` passes 44/44.
- With a cleared BiocCheck cache, the gate's allowlist matches exactly:
  1 ERROR (support site, operator action) and 1 WARNING (`.Deprecated`, the
  lifecycle warnings). Log: `/root/development/.tmp-epic/bioccheck-last.log`.

## Residual debt

- Internal `R/` callers still use the registry designers and
  `assemble_kasp_assay()`; that is intended (one design primitive, one public
  surface), not un-migrated public code.
- `design_kasp_markers()` keeps its 8 formals and the three trap flags; only
  documentation marks them deprecated (ADR 0224).
- Four scheme-mechanics vignettes (`markers-crispr-sequencing`,
  `markers-gel`, `markers-isothermal`, `markers-probe`) still show an
  `eval = FALSE` snippet of the per-scheme designer
  (`design_crispr_marker()`, `design_sanger_marker()`,
  `design_indel_size_marker()`, `design_lamp_marker()`,
  `design_rpa_marker()`, `design_taqman_marker()`). They explain what that
  scheme does, not the supported entry; `design_caps_marker()` there is still
  public (five arguments). Replacing those snippets with `marker_tech()`
  needs a validated plan-path report per scheme; that was not done here, and
  the metric does not claim it.
- Historical ADRs and metrics still describe the old signatures; they are
  records of the decisions at their date and were not rewritten.
- `docs/user-api-surface.md` prose still names some reclassified functions in
  historical edge examples; the gated inventory rows and counts are current.
