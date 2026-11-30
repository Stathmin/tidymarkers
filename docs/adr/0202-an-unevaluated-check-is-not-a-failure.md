# ADR 0202 — A check that was not evaluated is not a failure

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0154, ADR 0191, ZV271

## Context

Every acceptance check has three outcomes, not two: `pass`, `fail` and
`unknown` (the check was not evaluated, or its observation is not a number).
`marker_evaluation_table()` owns that policy and stores it in a `status`
column; for a table written before statuses existed it also keeps the raw
logical `pass`, where `NA` means unknown. The one reader that resolves the
two layouts is `evaluation_row_status()`, and the verdict
(`evaluation_verdict()`) already answers `unknown` when nothing failed but
something was not tested.

`marker_risk()` did not use that reader. It asked the stored column directly:

```r
failed <- ev$criterion[!ev$pass]
```

The constructor writes `pass = status == "pass"`, so an unknown row is
stored as `FALSE`, and `!FALSE` is `TRUE`: every unevaluated check was
selected, counted in `n_failed` and named in `failed`. An assay whose ALT
frequency was absent and whose off-target scan had not run reported
`n_failed = 2`, `failed = "ALT freq | off-target exact primer hits (n)"`
and `risk = "high"`, while `evaluation_verdict()` on the same table answered
`unknown`. The two readers disagreed about the same rows.

This is the family ADR 0154 named: a two-valued test applied to a
three-valued answer. Here the cost is concrete — the high band is what tells
an experimenter to discard a marker, and the marker was never tested for the
check that "failed". The documented inputs reach it: a `marker_doomed`
object carries the partial evaluation it died with, and a stored legacy
table has only `pass`, with `NA` for unevaluated.

## Decision

A risk verdict reads the shared row status. `failed`/`n_failed` hold only
rows whose status is `fail`; a new `unknown` list-column and `n_unknown`
hold the rows that were not evaluated. The verdict is:

- `high` when a grave check really failed (or the discrimination margin
  grades `high`),
- `medium` when another check really failed (or the margin grades
  `medium`),
- `unknown` when nothing failed but at least one check was not evaluated,
- `low` when every check passed.

`unknown` is not folded into `low`: an untested check is not evidence of
safety. It is also not folded into `high`: it is not evidence of failure.
The caller that grades quality from the verdict
(`pareto_risk_quality()`) already maps an unrecognised band to `NA`, so a
partially evaluated marker is excluded from the ordering rather than
ranked as bad. The front had to learn the same rule: an incomplete axis
reached `if (NA)` in the dominance loop and stopped the whole front, so a
candidate with an unknown axis is now off the front and neither dominates
nor is dominated.

## Consequences

- The two readers of one evaluation table now agree. A regression test pins
  the probe case: unknown rows are named in `unknown`, `n_failed` is `0`,
  and the verdict is `unknown`.
- A partial evaluation no longer earns a `high` label it did not measure.
  It also no longer earns `medium` for a benign criterion it never tested —
  the same bug read in the other direction. Both bands are claims about a
  measurement, and neither had one.
- The returned tibble gains two columns. Existing consumers read `risk`,
  `n_failed` and `failed`, all unchanged in meaning.
- `risk` gains one value. Any `switch()` over it must keep a default;
  `pareto_risk_quality()` does, and a new value there is a deliberate
  `NA`, not a silent zero.

## Amendment (2026-11-30)

Kwok 1990 does not publish a 3'-terminal class for every substitution pair
(A>C and G>T are examples). The `AS 3' mismatch base pair` row reports
`unknown` for such a pair: the severity was not graded, so the report must not
claim a `pass`. A GWAS crate keeps the locus anyway: `crate_usable()` treats
that one ungraded row as advisory, because a missing published class is not
evidence against the primer. Every other `unknown` row still keeps the verdict
`unknown` and the target out of the crate.
