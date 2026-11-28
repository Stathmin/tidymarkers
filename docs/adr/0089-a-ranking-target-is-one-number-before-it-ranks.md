# ADR 0089 — A ranking target is one number before it ranks

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0057 (a call argument is judged where the caller names it),
  ADR 0081 (a threshold is judged by its spelling), ADR 0088 (a window is
  judged before it filters)

## Context

Three exported entries rank their candidates by the distance to a preferred
value:

```r
dplyr::arrange(abs(.data$com_tm - target_tm))          # design_common_primers()
dplyr::arrange(-abs(.data$tm - tm_target))             # grade_as_candidates()
dplyr::arrange(-abs(.data$com_tm - com_tm_target))     # grade_assay_pairs()
```

`design_common_primers()` takes `target_tm`.  `assemble_kasp_assay()` takes
`as_tm_target` and `com_tm_target` and hands them to the two graders.  None of
the three was judged at the public entry, although every neighbouring window
was (ADR 0088).

Measured on the tree before this decision, `design_common_primers()` on a 600 bp
window at `snp_i = 300`, every other argument default:

| `target_tm` | result |
|---|---|
| default `COM_TM_TARGET` | the five candidates nearest the target, best first |
| `NA` | a ranked tibble whose ranks 1–3 are the grid's input order; the preferred-Tm ranking silently disappeared |
| `c(50, 70)` | a different top set (the first rows were ~63.5 °C candidates), because the pair is recycled across `abs(com_tm - target_tm)` |

`abs(NA)` is `NA`, so `arrange()` has no key and keeps the order it was given;
that order is the candidate grid, not a ranking.  A recycled pair is worse: it
invents a per-row target the caller never wrote and changes which primers the
design returns.  In both cases the caller gets a plausible design, not a
refusal, and nothing in the result says the ranking was not theirs.

The same shape reached the KASP selection stage through `as_tm_target` and
`com_tm_target`; on the `snp_fixture()` the winner did not change for the probed
values, so the defect is silent rather than always visible.

## Decision

1. `check_target(x, arg)` in `R/marker_validate.R` accepts one finite number and
   returns it unchanged.  `NA`, `NaN`, `Inf`, an empty vector, a pair, a
   non-numeric spelling or a multi-element value is refused with the argument
   named and the value shown.
2. The guard runs at the public entry, before any candidate exists:
   `design_common_primers()` judges `target_tm`; `assemble_kasp_assay()` judges
   `as_tm_target` and `com_tm_target`.
3. `n` in `design_common_primers()` is the same kind of unjudged value one step
   further: `n = 2.5` reached `dplyr::slice_head()` and the caller saw dplyr's
   "`n` must be a round number".  It is judged with the existing
   `check_scan_radius(n, "n", min = 1L)`, so the message names the caller's
   argument.
4. A derived target stays derived.  `design_lamp_marker()` computes
   `mean(inner_tm)` and `design_sanger_marker()` computes `mean(tm_range)` from a
   window that `check_window()` already judged; neither is a caller-named
   target and neither gets a second guard.

## Rejected alternatives

- Read `NA` as "no preference": that is a feature nobody asked for, and it
  would make the same call mean two different rankings depending on a missing
  value.
- Take `target_tm[[1L]]`: the first element of a pair guesses which target the
  caller meant, the same reason ADR 0088 refused to sort a reversed window.
- Use `mean(target_tm)`: a pair then becomes a target the caller never wrote,
  and an `NA` still poisons the mean.
- Guard inside `grade_as_candidates()`/`grade_assay_pairs()` only: those are
  shared internal graders whose caller is not the user (ADR 0057); the refusal
  belongs where the argument name is the caller's.  The public entries guard
  before the ranking, and the graders keep their defaults.

## Consequences

- A malformed ranking target stops with `` `target_tm` must be one finite
  number; got [NA] `` instead of silently returning an unranked or
  differently-ranked design.
- `design_common_primers(n = 2.5)` stops with `` `n` must be one positive whole
  number `` instead of dplyr's message.
- The ASQ wrapper passes constants it owns (`ASQ_AS_TM_TARGET`,
  `mean(lim$com_tm)`); the guard sees those values and accepts them, so the
  scheme is unchanged.
- Other distance-ranked values that are not Tm targets are out of scope here and
  stay tracked by the repair lane.

## Verification

`Rscript dev/test.R '(design-common-primers|marker-assemble)'` — 44 pass / 0
fail.  Each new test asserts the argument name, so a guard that fires on the
wrong argument fails.
