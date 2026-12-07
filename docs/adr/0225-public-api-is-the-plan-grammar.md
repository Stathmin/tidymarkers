# ADR 0225 — The public API is the plan grammar, and a public entry takes at most eight arguments

- Status: accepted
- Date: 2026-12-07
- Builds on: ADR 0209 (a plan is a list of layers), ADR 0224 (traps are plan
  layers), ADR 0106 (an argument no body reads is not API)
- Closes: ROADMAP T-API-MIGRATION

## Context

`marker_plan() + marker_solve()` became the design grammar in ADR 0209.  The
flag-heavy entry points that predate it are still exported and still carry
their full argument grid: `assemble_kasp_assay()` has 33 formals,
`marker_locus_crate()` 14, `marker_design_panel()` 12 and the per-scheme
`design_*_marker()` builders 9–14.  Two readers of the same package therefore
see two public APIs, and only one of them is the seam the package promises.

The task also requires that no public function take more than eight arguments.

## Decision

- **Public** means a row in `docs/user-api-surface.csv` with
  `user_facing = TRUE`.  That roster is the claim, not the NAMESPACE alone: an
  export a public verb calls is an implementation seam, not an entry point.
- The plan grammar is the only public design entry:
  `marker_plan()`, `marker_targets()`, `marker_crate_policy()`,
  `marker_context()`, `marker_tech()`, `marker_traps()`,
  `marker_trap_policy()`, `marker_solve()`, and the terminal
  `marker_crate()` / `write_marker_crate()`.
- The registry designers (`assemble_kasp_assay()`, `assemble_primer_assay()`,
  every per-scheme `design_*_marker()` with more than eight formals) and the
  older orchestrators (`marker_design_panel()`, `marker_locus_crate()`) are
  reclassified `user_facing = FALSE`.  They stay exported because
  `marker_solve()` and the batch wrappers call them, and their documentation
  says which public verb reaches them.
- A `user_facing = TRUE` export carries at most eight formals.  The roster is
  enforced by `dev/check-api-size.R`, which reads the CSV for the
  classification and `R/` for the count.
- `marker_targets()` loses its crate policy: `allow_linked_targets`, `ld_min`,
  `maf_min` and `dossier` move to the new `marker_crate_policy()` layer.  The
  unused explicit `type=` argument is removed; a `data=` table still carries a
  `type` column.  The layer may run before or after `marker_targets()`; a
  dossier added later is attached to the GWAS context already in the plan.
- Four entries are narrowed rather than reclassified:
  - `kasp_mix_recipe()` replaces `as_uM`/`com_uM` with one named
    `working_uM = c(AS1 = 12, AS2 = 12, COM = 30)` vector;
  - `marker_genome_index()` drops the never-passed `verify` (the fetch step
    verifies by default);
  - `pick_target_snp()` drops `variant_id` (a caller filters `variants`
    itself);
  - `marker_phase_locus()` replaces `beagle`/`java`/`threads` with one
    `phasing` list.
- Deprecation uses `lifecycle::deprecate_warn()`: `design_marker()`,
  `write_kasp_results()` and the data-and-policy `marker_crate()` signature.
  The trap flags of `design_kasp_markers()` and the argument of the internal,
  unexported `criterion_tbl()` stay documentation-only for the reason in ADR
  0224: the batch captures warnings into `note`, so a runtime warning would
  change a verdict's documented columns.  Removal is recorded in `NEWS.md`;
  `lifecycle` becomes an `Imports` entry.

## Consequences

- The export count does not fall, but the public count does: the artifact
  `docs/metrics/t-api-migration-2026-12-07.md` records 157 → 144 user-facing
  entries and names every one moved.
- A new reader learns one grammar.  A caller of an old builder keeps a working
  call, documented as internal, until the wrapper is removed in a later
  release; no public call is deleted without a NEWS row.
- The eight-formal rule is checked at the gate, so a future flag cannot be
  added to a public entry without either narrowing it or moving it behind a
  layer.
