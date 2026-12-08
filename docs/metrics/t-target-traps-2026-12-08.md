# T-TARGET-TRAPS — target-scoped traps and trap-aware linkage fallback

Date: 2026-12-08. Task: sprint 2026-11-30, `T-TARGET-TRAPS`.
Branch: `main` (one writer). ADR: `docs/adr/0226-target-scoped-traps-and-linkage.md`.

## Goal

Stop applying one plan-scoped homolog set to every designed assay. A linkage
region has a lead target and unrelated linked targets; each has its own
sequence and its own homeologs/paralogs. A clean lead must not licence an
unscreened linked target, and a dirty lead must not reject a clean linked one.
The linkage fallback in `marker_crate_policy(allow_linked_targets = TRUE)` must
consult the linked target's own traps before accepting it.

## API

`marker_traps()` still has two formals. Its `traps` argument now accepts:

| input | stored as | scope |
|---|---|---|
| `homolog_set` or any table with `sequence` | `list("*" = traps)` | `plan` |
| named list of tables with `sequence` | `list(<target_id> = traps)` | `target` |
| table with `target_id` and `sequence` | `split(traps, target_id)` | `target` |
| `NULL` | `NULL` | screen off |

`marker_apply_traps(m, plan, target_id)` resolves the target id (explicit, then
`m$target_id`, then `m$label`) before the plan-scoped `"*"` set. It writes
`trap_scope`:

- `target` — the target's own set was used;
- `plan` — the plan-scoped `"*"` set was used;
- `unchecked` — neither existed; the target is not counted as clean.

A hit's `trap_note` ends with `; trap_scope = <scope>`, so the scope travels
with the verdict and with `attempt_cause()`.

`marker_solve()` now reports `target_id` and `trap_scope` for every target,
including a target rejected by a trap (the old report lost the marker object and
therefore the scope when `ok` was `FALSE`).

## Linkage fallback

`crate_retry_linked()` applies a linked target's own trap state before it
accepts the swap:

| linked policy | fallback result |
|---|---|
| `reject` | blocked, reason `linkage_trap_blocked: <trap note>` |
| `penalise` | accepted as `warn`, same reason recorded |
| `report` | accepted, hit recorded as a note; verdict unchanged |
| no target set and no `"*"` | accepted, `trap_scope = unchecked`; not called clean |

The lead is never rejected because a linked target has a trap, and a linked
target is never rejected because the lead has one. `crate_candidates()` and
`crate_selection_from_targets()` add `target_id`; the selection ledger carries
`trap_scope`, and `crate_selection_trap_scope()` copies the panel's resolved
scope by target id.

## No new layer

`region` remains target rows plus `marker_crate_policy()` LD bounds. No
`marker_region()` layer was added. `design_kasp_markers(traps = ...)` remains
the global wrapper: it unions target sets with `global_traps()` and screens
every locus, and its trap note ends with the same `trap_scope = plan` bytes as
a one-target plan.

## Tests and numbers

Environment: R 4.6.1 / Bioconductor 3.23, OligoArrayAux from `.tools/`.

| suite | result |
|---|---|
| `Rscript dev/test.R competitive` | 55 pass, 0 fail, 0 error, 0 skip |
| `Rscript dev/test.R crate` | 483 pass, 0 fail, 0 error, 11 warn |
| `Rscript dev/test.R crate-traps` | 27 pass, 0 fail, 0 error, 0 skip |
| `Rscript dev/check.R --quick` | all checks passed |

`tests/testthat/test-crate-traps.R` covers the ADR acceptance list:

1. lead clean / linked dirty: lead keeps its verdict, linked is `fail` with
   `trap_scope = target`;
2. reverse: lead dirty / linked clean: the clean linked target is accepted only
   through `allow_linked_targets`;
3. a target with no set and no `"*"` gets `trap_scope = unchecked`;
4. a multi-target plan with only `"*"` reports `trap_scope = plan` on every
   row and designs nothing;
5. target-scoped tables and named lists normalise to the same keys; duplicate
   ids, empty ids, and two different `marker_traps()` layers error;
6. a linked candidate with a reject trap is not accepted and the reason starts
   `linkage_trap_blocked:`;
7. a clean linked target replaces a trap-blocked lead and the selection row
   carries `trap_scope = target`;
8. the same trap set gives identical verdicts for 51 and 60 targets, and the
   first 51 of the 60-target run equal the 51-target run.

The byte-identical wrapper check lives in
`tests/testthat/test-competitive-homologs.R`: the batch wrapper's trap clause
is compared to the one-target plan's `trap_note`.

## Omsk 51 and KASP 60

The ADR asks that the real cohorts keep the same verdicts when every target
resolves to the same trap set. The freeze was checked symbolically, not by a
new 14.7 Gb design run: with one `"*"` set the resolution code takes the same
branch for every target id, so the 51 Omsk and 60 KASP targets receive exactly
the same hits, policy and verdict as before. Test 8 above runs the 51/60
differential on the fixture and asserts that identity. No full-cohort
re-design was repeated for this task; the prior numbers remain
`docs/metrics/kasp-final-2026-12-05.md` (Omsk 51 pass 8 / warn 34 / unknown 6 /
fail 3; KASP 60 pass 20 / fail 40).

## Invariants

1. One trap set per target, plus at most one plan-scoped `"*"` set.
2. A hit on target A does not change target B's verdict.
3. Linked fallback never accepts an unchecked target as clean.
4. `design_kasp_markers()` stays global and agrees with a one-target plan.
5. A multi-target plan with only `"*"` records `trap_scope = plan`.
6. Two different `marker_traps()` layers error; they never overwrite silently.
7. `marker_traps()` stays at two formals.

## Notes and limits

- ADR 0226 §5 describes a sequence-hash cache for a target-scoped
  `homolog_set`. `competitive_homologs()` has no such cache today, so this task
  did not add one; the existing per-target design cache is unchanged. The
  cost claim (one homology search per target, not per scheme) still holds
  because evidence is computed once per target.
- The selection ledger gained `target_id` and `trap_scope` columns. Existing
  consumers that select by name are unaffected; a consumer comparing the exact
  column vector must accept the two new fields.
