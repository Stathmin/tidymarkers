# ADR 0132 — An unknown frequency is answered, not crashed

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0086 (a frequency outside `[0, 1]` is refused, not scored),
  ADR 0130 (a coverage ratio needs every weight),
  ADR 0131 (a partial sum is not a total)

## Context

`informativeness_haplotypes()` (`R/marker_informativeness.R:261`) scores every
target against the haplotype frequency model:

```r
total <- sum(freqs)
p <- if (total > 0) sum(freqs[carriers]) / total else NA_real_
```

`normalise_haplotypes()` documents `freq = NA` as "not measured" and accepts it
(ADR 0129), so `sum(freqs)` is `NA` — and `if (NA > 0)` does not answer `NA`, it
stops the call with `missing value where TRUE/FALSE needed`. Measured on the
current tree with `H1 0.3 / H2 NA / H0 0.7`:

```
marker_informativeness(targets, haplotypes = h)
Error in `if (total > 0) ...`: missing value where TRUE/FALSE needed
```

The unknown every other reader answers `NA` (ADR 0130, 0131) is a hard error
here, and it aborts the whole table, not one target: `purrr::list_rbind()` never
starts, so the caller loses the measurable targets too.

## Decision

The scorer answers the unknown instead of testing it:

- `measured <- !anyNA(freqs)`; `total` keeps its `NA`, and the frequency is
  `sum(freqs[carriers]) / total` only when `measured && total > 0`, otherwise
  `NA_real_`.
- `status` stays `no_data` with `alt_freq`, `het`, `pic` and
  `distinguishable_pairs` all `NA` — the same shape the empty-table case
  already returns.
- The `reason` distinguishes the two causes: an unmeasured share reads "A
  haplotype share is not measured.", the all-zero table keeps "The haplotype
  table carries no frequency mass."

## Consequences

- A partially measured table now returns one `no_data` row per target instead of
  an error; the measured targets are still answered.
- A fully measured table answers exactly as before (the `0.4/0.6` fixture still
  reports `0.6`, PIC `0.3648`, `ok`), so no accepted design changes verdict.
- The three readers of a haplotype frequency (the coverage ratio, the ALT
  frequency, the informativeness scorer) now agree: an unmeasured share is
  unknown everywhere, never zero and never a crash.
