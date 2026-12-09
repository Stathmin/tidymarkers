# T-TRAP-EMPTY — an empty trap set is unchecked, not clean

Date: 2026-12-09. Branch: `t-trap-empty-2026-12-09` (base `origin/main`
`446fc29a`).

## Why

The Omsk report (Discussion #2, commit `284364b`) printed `Гомологи 0`,
`Попаданий 0`, `scope target` for all 49 markers. The trap set it passed was
empty, so no copy was screened. The code reported a scope that had run and found
nothing, which reads as "clean".

## What changed

`trap_scope` is now four honest states:

| state | meaning |
|---|---|
| `unchecked` | no trap layer was declared |
| `empty` | a layer was declared but holds zero copies |
| `target` | the target's own set was screened |
| `plan` | the shared `"*"` set was screened |

`trap_n` is the number of copies in the resolved set and `trap_hits_n` is the
number of primer hits. A declared empty set moves a non-failing verdict to
`unknown` with `reason_kind = "trap_empty"`, both in the batch wrapper
(`design_kasp_markers()`) and in the plan path (`marker_apply_traps()` /
`marker_solve()`). An already failing design keeps `fail`: an empty screen must
not turn a failed design into a selected one.

`marker_design_summary()` projects `trap_scope`, `trap_n` and `trap_hits_n`
beside the verdict and reason. `marker_solved$report` carries the same columns,
so `print()` shows them. `as_marker_solved()` keeps them when it wraps a batch.

No path can report `target` or `plan` with `nrow(traps) == 0`. The state is
resolved once by `trap_layer_state()`, and both paths use that helper.

## Behaviour pinned by tests

`tests/testthat/test-trap-empty.R` (4 tests, 23 assertions):

- declared empty set → `unknown`, `reason_kind = "trap_empty"`,
  `trap_scope = "empty"`, `trap_n = 0`, `trap_hits_n = 0`;
- non-empty set without hits → `trap_scope = "plan"`, `trap_n = 1`,
  `trap_hits_n = 0`, and the base verdict/reason unchanged;
- no layer → `trap_scope = "unchecked"`, `trap_n = 0`;
- batch empty, plan-wide empty, and target-scoped empty all avoid
  `target`/`plan`; `marker_solve()` reports `empty`, `0`, `0`.

Existing tests were moved to the new contract:
`test-competitive-homologs.R` ("an empty declared trap set is unknown, not
clean") and the empty-set branch of `test-crate-traps.R`. The exact report
schemas in `test-batch.R`, `test-scenario-j2.R` and `test-verdict-reason.R`
include the three new columns and the `trap_empty` vocabulary.

## Targeted verification (worker gate)

Environment: `R 4.6.1` at `/opt/R-4.6.1`, `R_LIBS_SITE` site library,
`TMPDIR=/root/development/.tmp-epic`.

| run | files | pass | fail |
|---|---|---|---|
| `trap-empty`, `competitive-homologs`, `crate-traps`, `verdict-reason`, `scenario-j2` | 5 | 233 | 0 |
| `batch`, `plan` | 5 | 348 | 0 (1 warn, 1 skip) |

The design counts 213/216 are untouched: this patch changes only the trap
bookkeeping and the empty-set verdict, not the design/search path.

## Files

- `R/marker_solve.R` — `trap_layer_state()`, `trap_empty_reason()`,
  `marker_apply_traps()`, `solve_one()` report columns.
- `R/marker_object.R` — `verdict_cause()` `trap_empty`, batch schema,
  `marker_design_summary()`.
- `R/marker_batch.R` — `as_marker_solved()` keeps the trap columns.
- `tests/testthat/test-trap-empty.R` (new), plus schema updates in
  `test-batch.R`, `test-competitive-homologs.R`, `test-crate-traps.R`,
  `test-scenario-j2.R`, `test-verdict-reason.R`.

## Gate

Worker contract is targeted tests plus this artifact; the full
`Rscript dev/check.R --full` belongs to CI/merge and was not run here.
`Rscript dev/check.R` (non-full) is green. Its BiocCheck step cannot finish
locally because the support-site check answers HTTP 429; that request is removed
from `dev/check.R` in `chore/bioc-offline`, so CI no longer waits on it.

## Limit

An `error` or doomed row keeps its own verdict/reason (`unevaluated`) and only
carries `trap_scope`/`trap_n`/`trap_hits_n`; it is already not a pass, so the
empty layer does not overwrite the design failure.
