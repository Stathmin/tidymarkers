# 0151. A checks input that is not an assay is refused by its argument name

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV202
- Builds on: ADR 0150 (a record that is not one is refused by its argument
  name), ADR 0149 (a parallel backend that is not one is refused by its
  argument name), ADR 0134 (an unnamed record is refused, not written as `NA`)

## Context

`marker_design_checks(assay, ...)` and `marker_risk(assay, limits)` take "an
assembled assay" — or a `marker_solved` / `marker_doomed` object, which are
also list-shaped — and read `assay$evaluation`, `assay$scheme` and
`assay$limits` before anything judges the container.  Measured on `481fac2b`:

```r
marker_risk(42)
#> Error in assay$evaluation: $ operator is invalid for atomic vectors
marker_risk(data.frame(a = 1))
#> # A tibble: 1 x 5   (risk NA, n_failed NA, ...)
marker_design_checks("a")
#> Error in assay$scheme: $ operator is invalid for atomic vectors
```

The atomic case aborts in base R at the `$`, naming neither function nor
argument.  The data-frame case is worse: it is a list, so it passes every
shape test, carries no `evaluation`, and the roll-up answers the documented
"nothing to grade" row for a value that is not an assay at all — and a data
frame prints like a table, so the mistake is likely to survive review.
`marker_design_checks(NULL)` reached vctrs with `` `x` must be a vector, not
NULL``, which names a vctrs argument, not the caller's.

The empty list is the one value that must keep working: `marker_risk(list())`
is the documented "nothing to grade" answer, and `tests/testthat/test-risk.R`
pins it.

## Decision

One internal `check_assay_record(assay, info = ...)` in `R/marker_validate.R`
judges the container before the first `$` access:

- a value that is not a list, or is a data frame, is refused by argument name:
  `` `assay` is not an assembled assay: it is <character>.`` with a one-line
  hint to pass what a `design_*_marker()` call returned;
- an empty list is a record with nothing to grade and stays accepted;
- the check is called at the top of `marker_design_checks()` and
  `marker_risk()`, and `check_assay_gene()` (ADR 0150) delegates its `assay`
  branch to it with its own remedy line, so the rule has one definition.

## Consequences

- A number, string, `NULL` or data frame passed where an assay belongs fails
  at the argument, naming it and its class, instead of at a base `$` error or
  as a plausible-looking NA row.
- The data-frame case is now a refusal rather than a silent NA verdict; no
  documented call passes one, and a real `marker_assay` / `marker_solved` /
  `marker_doomed` is a plain list and passes untouched.
- `marker_risk(list())` still returns the one-row NA tibble.
