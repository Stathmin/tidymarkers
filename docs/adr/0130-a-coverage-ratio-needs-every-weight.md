# ADR 0130 — A coverage ratio needs every weight

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0086 (a frequency outside `[0, 1]` is refused, not scored),
  ADR 0129 (a haplotype frequency is a proportion in its own spelling)

## Context

`marker_population_checks()` (`R/marker_haplotypes.R:540`) builds the display
rows of the check column, among them `hap covered`: the frequency-weighted share
of haplotypes the ALT primer binds. The row is graded `ok` at 95 % and `broken`
below it, and `marker_population_gate()` turns that row into `pass` / `fail`.

The ratio was computed with `na.rm = TRUE` on both sides:

```r
total <- sum(hits$freq, na.rm = TRUE)
cov <- sum(hits$freq[hits$binds], na.rm = TRUE) / total
```

A haplotype whose frequency is `NA` therefore left the denominator *and* the
numerator, so the ratio was taken over the described part of the population and
reported as the population. Measured on the current tree, three haplotypes, one
measured at 0.05 that the primer binds, two unmeasured that it does not:

```
hap covered   ok   100%
```

while the same marker object answered `NA` from
`panel_footprint_dropout()` (`R/marker_panel.R:320`), which sums without
`na.rm = TRUE` and is documented as "frequency-weighted fraction of haplotypes
the ALT primer does not bind". Two functions, one quantity, two rules — and the
one that faces the acceptance gate was the optimistic one. An `NA` in `binds`
was dropped the same way: `hits$freq[hits$binds]` yields `NA` entries, which
`na.rm = TRUE` removed, so an unresolved binding counted as a non-binder (the
safe direction for the ratio, but still a silent substitution of a fact).

The package already has the right vocabulary for this: `marker_population_gate()`
reads a `"-"` value as `pass = NA` ("a fact whose value could not be computed is
unknown, not a failure"), and `marker_population_checks()` already writes `"-"`
when the ratio itself is undefined (no measured frequencies at all). The partial
case was the one gap.

## Decision

`marker_population_checks()` computes `hap covered` only when every weight in the
ratio is known:

- any `NA` in `hits$freq` or `hits$binds` → the value is `"-"`, which the gate
  grades `unknown` (never `pass`, never `fail`);
- otherwise the ratio is the plain `sum(freq[binds]) / sum(freq)`, with no
  `na.rm` on either side, and a zero total keeps its existing `"-"`.

Nothing else changes: the displayed rows, the 95 % threshold, the status
vocabulary (`ok` / `broken`) and `panel_footprint_dropout()`'s `NA` stay as they
were.

## Consequences

- A marker whose population table is fully measured grades exactly as before
  (the `0.98 / 0.01 / 0.01` case stays `ok`, the `0.05 / 0.475 / 0.475` case
  stays `broken`), so no accepted design changes verdict on measured data.
- A marker with an unmeasured haplotype now reports `hap covered = "-"` and the
  gate answers `unknown` instead of `ok`; the same marker already answered `NA`
  from `panel_footprint_dropout()`, so the two functions now agree.
- A verdict that depends on coverage must be resolved by measuring the missing
  share, not by the package assuming it is zero. The ROADMAP item names the
  measured cases; `tests/testthat/test-haplotypes.R` pins them.
