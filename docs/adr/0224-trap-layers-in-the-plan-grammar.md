# ADR 0224 — Homolog traps are two layers of the plan grammar

- Status: accepted
- Date: 2026-12-07
- Builds on: ADR 0209 (a plan is a list of layers), ADR 0011 §3 (an
  empty set satisfies a rule it does not read)
- Closes: ROADMAP T-GRAMMAR-DSL

## Context

`design_kasp_markers()` grew three trap arguments — `traps`,
`trap_policy` and `trap_max_mismatch` — beside its design arguments
(`genome`, `loci`, `variants`, `BPPARAM`, `...`).  They are plan policy, not
design knobs: they say what the plan does with a competitive homolog, and
`marker_plan()` already carries policy layers (`marker_targets()`,
`marker_context()`, `marker_tech()`).  Two entries of the grammar were missing,
so the only way to use traps was the batch verb.

The names had to be decided here because the task forbade inventing primitives
that do not exist.  There is no `kasp_assay()`, `traps()` or
`reject_on_trap()` in this package; this ADR does not add them.

## Decision

- The plan gains two layers, both built on the existing internal
  `marker_layer()` and added with the existing `+.marker_plan`:
  - `marker_traps(traps = NULL, max_mismatch = 1L)` — the set of competitive
    homologs (a `homolog_set` or any data frame with a `sequence` column) and
    the mismatch budget.  `NULL` is the off switch and stays the default.
  - `marker_trap_policy(policy = c("reject", "penalise", "report"))` — what a
    hit does to the verdict.  `"reject"` is the default, matching the batch
    wrapper.
- `marker_plan()` gains the matching fields `traps`, `trap_policy` and
  `trap_max_mismatch`, so a plan reads as one list and a layer writes only its
  own fields.
- `design_kasp_markers(traps =, trap_policy =, trap_max_mismatch =)` stays a
  supported call with its eight formals.  Its body builds
  `marker_plan(genome) + marker_traps(...) + marker_trap_policy(...)` and reads
  the resolved fields, so the flags and the layers cannot validate differently.
  The flags are soft-deprecated in the documentation, not by a runtime warning:
  the batch captures warnings into `note`, and a deprecation warning there
  would change a verdict's documented columns.
- `marker_solve()` applies the same two layers on the plan-native path.  A KASP
  assay with hits carries `trap_hits`, `trap_note` and `trap_policy`; `"reject"`
  moves its own verdict to `"fail"` so `marker_ok()` tries the next chemistry,
  `"penalise"` moves a non-failing verdict to `"warn"`, and `"report"` only
  records the hits.  `attempt_cause()` names the trap when a scheme is refused.
  No hits, no traps, or a non-KASP chemistry leaves the marker untouched.
- `marker_design_panel()` remains the panel wrapper it is; the layer seam is
  `marker_plan() + marker_traps() + marker_trap_policy()`, and the panel is
  documented as the older, higher-level entry.

## Consequences

- A default plan (`traps = NULL`) is byte-identical to the pre-ADR plan: the
  new fields default to the off state and no code path reads them.
- The batch wrapper and the layer path share `homolog_trap_hits()`,
  `apply_trap_verdict()` and `homolog_trap_note()`, so a hit is judged by one
  rule.  The differential check on the frozen Omsk 51 and KASP 60 verdicts is
  in `docs/metrics/t-grammar-dsl-2026-12-07.md`.
- The public surface grows by two documented constructors.  Both have two and
  one arguments respectively; `design_kasp_markers()` keeps eight.
- A plan-native reject can move the solver to another chemistry, which the
  batch verb cannot do.  That is the intended gain from putting the policy in
  the grammar.
