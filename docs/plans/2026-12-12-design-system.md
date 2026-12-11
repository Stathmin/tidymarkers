# Plan — unified marker system entry (`design_system`), 2026-12-12

- Status: planning only. No implementation in this change.
- Decision record: [ADR 0229](../adr/0229-design-system.md) (proposed).
- Source request: `/root/TASKS.md`, "Единый вход" and "Доминантность в выборе
  схемы".
- Branch base: `67dd1a4b` (`feat(plan): avoid layer, trap fields, scheme task
  filter, script gate`).

## Goal

One entry takes the alleles of a locus, the chemistries a lab can run, the
context around the locus and the homologs that must not be touched, and returns
a marker system that distinguishes every allele:

```r
design_system(
  alleles = <table>,
  chemistries = <chr>,
  context = <marker_plan>,
  traps = <homolog_set or target-scoped table>,
  policy = c("reject", "penalise", "report"),
  task = c("any", "codominant", "dominant"),
  ...
)
```

It returns one marker per allele, the shared `COM` when one exists, an
allele × arm matrix, a dimer matrix and the uncovered-allele report.

## Non-goals

- No new chemistry, gate, thermodynamic model or ranking rule.
- No new table format: `alleles`, `traps` and `context` use the shapes the
  package already normalises.
- No wet-lab claim. A `pass` still means "cleared the declared gates on the
  declared reference".
- No change to a verdict under `task = "any"`.

## Current state audit

Measured on `67dd1a4b` with `pkgload::load_all(".")`.

| Verb | Formals today | Returns / stores | Gap for a system |
| --- | --- | --- | --- |
| `marker_plan()` | `genome, targets, region` | `marker_plan` list; no `task`, no `avoid` slot | needs `task = "any"` |
| `marker_targets()` | `data, chrom, pos, ref, alt, alt2, label, strand` | one or more REF/ALT rows | no "allele" identity, no role |
| `marker_context()` | `variants, haplotypes, depth, avoid, min_depth, min_weight` | `plan$variants`, `$haplotypes`, `$depth`, `$avoid` | `check_avoid()` refuses a `homolog_set`; see ADR 0229 gap 1 |
| `marker_tech()` | `schemes, costs, preset, exclude, priors` | `plan$schemes`, `$costs`, `$exclude`, `$priors` | no `task` |
| `marker_traps()` | `traps, max_mismatch` | named list per target + `"*"` | none |
| `marker_trap_policy()` | `policy` | `plan$trap_policy` | none |
| `marker_solve()` | `plan, ..., cache, all, progress` | `marker_solved`: `report`, `attempts`, `plan`, `schemes`, `cache`, `knobs` | per-target; may mix chemistries and `COM`s |
| `marker_schemes_for()` | `task` | filtered `marker_schemes()` | exists and is correct; not read by `marker_tech()` |
| `marker_technologies()` | none | 7-column tibble of session technologies | no `task`, no `zygosity` |
| `assemble_primer_assay()` | `genome, snp, primers, variants, flank, scheme, salt_method, cores, BPPARAM, diagnostic_positions, engines` | one `marker_assay` | biallelic only; no `avoid` |
| `primer_set_compatibility()` | `primers, min_cross_run, max_selfcomp, conditions` | `a`, `b`, `kind`, `run`, `dg`, `pass` | none; it is the dimer matrix |
| `in_silico_pcr()` | `f_primer, r_primer, genome, max_mismatch, BPPARAM, scheme` | one row per product | one pair at a time; the system loops |
| `marker_design_checks()` | `assay, limits, scheme, engines` | criterion rows | grades one assay |

Registry facts (same run): 20 schemes; `codominant` 18, `dominant` 4
(`duplex`, `castpcr`, `crispr`, `lamp`), overlapping on `duplex`, `crispr`,
`lamp`; `per_locus_schemes()` has 18 ids and excludes `primer` and `duplex`.
`marker_technologies()` currently returns 0 rows, 7 columns (`scheme`, `base`,
`family`, `specificity`, `params`, `blocks`, `calibration_evidence`).

## Proposed shapes

### `alleles`

| column | required | rule |
| --- | --- | --- |
| `allele` | yes | unique name (`B1a`, `B1b`, …) |
| `chrom` | yes | one value across the table |
| `pos` | yes | one whole position across the table |
| `ref` | yes | one reference base across the table |
| `alt` | yes | this allele's base; the `ref` row has `alt == ref` |
| `role` | no | `ref` / `alt` / `avoid`; default from `alt == ref` |
| `frequency` | no | carried metadata, not a filter |
| `label` | no | display label |

Exactly one `ref` row; at least one `alt` row. An `avoid` row is screened
against but is not required to be callable.

### System result

```r
list(
  system     = <allele, scheme, ok, verdict, marker, checks>,
  arms       = <allele, role, sequence, tm, gc>,
  allele_arm = <allele, arm, product, width, pass>,
  dimers     = <primer_set_compatibility()>,
  uncovered  = <character()>,
  shared_com = <logical>,
  com        = <character()>,
  solved     = <marker_solved>,
  plan       = <marker_plan>
)
```

## Phases

Each phase is independently shippable and keeps the previous verdicts. The
first two are the only ones this plan asks to start with; phases 3–4 need the
`assemble_primer_system()` seam.

### Phase 1 — zygosity enters the tech layer

**Why.** `marker_schemes_for(task)` exists and the MCP tool
`design_chemistries` already uses it, but the plan ladder does not. A
codominant question can end on `castpcr` (dominant mutant detection).

**Edit.**

1. `R/marker_plan.R`
   - `marker_plan()`: initialise `task = "any"` in the list.
   - `marker_tech()`: add `task = c("any", "codominant", "dominant")` as the
     sixth formal; `task <- match.arg(task)`; store `plan$task`.
   - `plan_schemes()`: after `allowed` is resolved and before `cost` is read,
     intersect with `marker_schemes_for(plan$task)$scheme`. An explicit
     `schemes=` id that the task excludes is refused in `marker_tech()` with a
     message naming the id and the task; a `preset` is intersected silently.
2. `R/marker_technology.R`
   - `marker_technologies(task = c("any", "codominant", "dominant"))` filters
     composed rows by the `base` scheme's zygosity; add a `zygosity` column
     read from `marker_schemes()[match(base, scheme), "zygosity"]`.
3. `R/marker_object.R` / `R/marker_crate.R` compatibility wrappers, if they
   build a `marker_tech()` call, pass `task` through unchanged (`NULL` stays
   absent).
4. MCP: `design_marker`, `design_scheme`, `design_markers` gain
   `task` in `inputSchema` and pass it to the ladder; `design_chemistries`
   already has it.

**Reuse.** `marker_schemes_for()`, `scheme_task_match()`; no new matcher.

**Tests.**

- `tests/testthat/test-scheme-task.R` (extend the existing file): a plan with
  `task = "codominant"` never tries `castpcr`; `task = "dominant"` never tries
  `snp` unless the registry says the scheme can do both; `task = "any"` is
  identical to today.
- `marker_tech(schemes = "castpcr", task = "codominant")` aborts and names
  `castpcr`.
- `marker_technologies()` gains `zygosity`; a composed technology over
  `castpcr` disappears under `task = "codominant"` and remains under
  `task = "dominant"`.
- MCP: one test per tool that `task` reaches the ladder; a bad value is
  `invalid params`, not a silent `any`.

**Acceptance.** `Rscript dev/test.R 'scheme|technology|mcp'` green; the frozen
KASP 60 / Omsk 51 verdicts unchanged under `task = "any"`.

### Phase 2 — MCP `design_system`

**Why.** The task file asks for the MCP tool first, then the plan layer.

**Edit.** `inst/mcp/tools.R`: one registry entry `design_system` with the
schema in ADR 0229 §5. Handler:

```r
plan <- marker_plan(mcp_genome(args)) +
  marker_context(...) +
  marker_tech(schemes = mcp_chr(args, "chemistries"), task = task) +
  marker_traps(...) +
  marker_trap_policy(policy)
```

then the same expansion as phase 3. Until phase 3 lands, the handler composes
the existing verbs directly and returns the summary.

**Reuse.** `mcp_genome()`, `mcp_snp()`, `mcp_arg()`, `mcp_chr()`,
`mcp_int()`, `mcp_scheme_ids()`, `mcp_marker_summary()`.

**Tests.** `tests/testthat/test-mcp.R`: the tool is in `tools/list`;
`inst/mcp/schema.json` matches `mcp_tool_specs()` (regenerate with
`Rscript dev/mcp-schema.R --write`); a missing `alleles` is `invalid params`
naming `alleles`; an unknown `chemistries` id is a tool error from
`marker_tech()`, not a protocol error.

**Acceptance.** `Rscript dev/check-mcp-parity.R` green; `inst/mcp/schema.json`
regenerated and committed with the tool.

### Phase 3 — the package composition

**Edit.** New `R/marker_system.R` (one file, one public verb).

1. `design_system()` normalises the `alleles` table, requires the one `ref`
   row, builds the per-alt targets and the per-target avoid rows.
2. It reads `context` (a `marker_plan`) and refuses targets/tech/traps already
   present.
3. It builds the layer stack from ADR 0229 §1 and calls `marker_solve()`.
4. It joins the per-arm `marker_design_checks()` rows into `system`; it builds
   `allele_arm` with `in_silico_pcr()` and `dimers` with
   `primer_set_compatibility()`; it computes `shared_com` by comparing the
   chosen `COM` sequences.
5. It returns the list shape above. No new class; `print()` is the tibble
   print.

**Reuse, in order.**

| Step | Function | Role |
| --- | --- | --- |
| 1 | `marker_plan()` | genome holder and context base |
| 2 | `marker_targets()` | one biallelic target per non-ref allele |
| 3 | `marker_context(avoid =)` | other alleles as the off set |
| 4 | `marker_tech(schemes =, task =)` | allowed ladder, narrowed by task |
| 5 | `marker_traps()` + `marker_trap_policy()` | homologs and the hit policy |
| 6 | `marker_solve()` | per-arm design and trap verdict |
| 7 | `marker_design_checks()` | per-arm criterion rows |
| 8 | `in_silico_pcr()` | allele × arm matrix |
| 9 | `primer_set_compatibility()` | dimer matrix |
| 10 | `assemble_primer_assay()` | only for the fixed-`COM` re-assembly seam |

**Tests.** A synthetic three-allele fixture where one arm distinguishes two
alleles and the third is `uncovered`; a fixture where the three alleles share
one `COM` and `shared_com` is `TRUE`; a fixture where they do not and it is
`FALSE`; a trap row that makes one arm `reject` under `policy = "reject"` and
`warn` under `"penalise"`; a `task = "codominant"` run that has no dominant
scheme in `attempts`.

**Acceptance.** `Rscript dev/test.R 'system|plan|checks'` green; the
`design_system` row is added to `docs/user-api-surface.csv` with
`user_facing = TRUE`, `required_args = alleles`, and at most eight formals;
`Rscript dev/check-api-size.R` green.

### Phase 4 — fixed-`COM` reconciliation (only if phase 3 measures a mixed `COM`)

**Edit.** Internal `assemble_primer_system()` in `R/marker_system.R`:
take the chosen arms, pick one `COM` (the first arm's, or a caller-named one),
re-assemble every arm with `assemble_primer_assay()` on that `COM`, re-grade
with `marker_design_checks()`, then rebuild the allele × arm matrix. It is
internal: the public surface stays `design_system()`.

**Limit.** `assemble_primer_assay()` has no `avoid`; the other alleles are
caught by the matrix, not the objective. ADR 0228's avoid seam must be widened
before that changes.

**Acceptance.** A before/after table on the three-allele fixture: `shared_com`
`FALSE` → `TRUE`, every arm still passes its own checks, and the matrix is
unchanged or better. If the re-assembly lowers a verdict, keep the per-arm
result and report `shared_com = FALSE`; do not trade a sound arm for a tube.

### Phase 5 — records and docs

- `NEWS.md`: one row for `design_system()` and one for `marker_tech(task=)`.
- `ROADMAP.md`: the open row is the "Единый вход" item; the entry names the
  test id and the ADR.
- `docs/user-api-surface.csv`: `design_system` row; `marker_tech` note gains
  `task`; `marker_technologies` note gains the filter (it stays
  `user_facing = FALSE`).
- `vignettes/markers-kasp.Rmd`: a three-allele example, executed (not
  `eval = FALSE`) so the build runs it.
- `dev/check-docs.R`: the ADR and this plan must be linked from
  `docs/INDEX.md`; the ADR row must say `proposed` while the code gate is open.

## Risks and open questions

1. **A mixed `COM` is the likely first result.** Each KASP arm chooses its own
   `COM`; the system must report `shared_com = FALSE` rather than imply a
   one-tube assay. The fixed-`COM` seam is phase 4, not phase 3.
2. **`avoid` is not universal.** It reaches `snp`, `indel`, `multi`, `lax`
   only. A system that lands on CAPS/HRM relies on `marker_traps()` and the
   allele × arm matrix. Do not describe the objective as "all chemistries".
3. **`check_avoid()` contradicts ADR 0228 §1.** It refuses a `homolog_set`,
   while the ADR and the `marker_context()` docs say it accepts one. Either
   widen `check_avoid()` or correct the two documents; the system currently
   routes homologs through `traps`.
4. **Recessive is not a task value.** A recessive screen is a dominant
   presence/absence readout of the mutant allele; a zygosity call needs
   `codominant`. `task = "recessive"` stays a `match.arg` refusal. If the
   programme needs a distinct name, that is a registry vocabulary change, not
   a filter.
5. **`marker_technologies()` is `user_facing = FALSE`.** Adding `task` and
   `zygosity` changes a documented internal table; no export is added and the
   api-counts do not move.
6. **A system may mix chemistries.** `marker_solve()` walks per target. A
   one-chemistry system is a `chemistries` choice; the report names the mix
   rather than hiding it.
7. **Open owner questions from `/root/TASKS.md`.** Whether Rht-B1p (47
   differences from B1a) and Rht-D1b belong in the same system, and whether
   the format is two wells or one three-arm KASP. This plan does not answer
   them; the `alleles` table can express either.

## Order of work

1. Phase 1 (filter) — smallest, unblocks the task row and touches no design.
2. Phase 2 (MCP) — the task file's stated first deliverable.
3. Phase 3 (composition) — the public verb.
4. Phase 4 only if phase 3 measures a mixed `COM` on the real panel.
5. Phase 5 records.

Each phase ends with `Rscript dev/check.R` (env per `AGENTS.md`); phases 2–3
also run the frozen KASP 60 / Omsk 51 comparison so a refactor cannot move a
verdict.
