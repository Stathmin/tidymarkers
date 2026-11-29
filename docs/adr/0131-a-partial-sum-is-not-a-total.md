# ADR 0131 — A partial sum is not a total

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0086 (a frequency outside `[0, 1]` is refused, not scored),
  ADR 0130 (a coverage ratio needs every weight)

## Context

Two readers added up the frequencies of the haplotypes that carry the target's
ALT allele and both passed `na.rm = TRUE`:

- `marker_attach_haplotypes()` (`R/marker_haplotypes.R:433`) stores the answer as
  `$population$alt_freq` (and `ref_freq = 1 - alt_freq`), which is the number the
  display row `ALT freq` prints and the floor `min_alt_freq` is compared with;
- `marker_alt_alleles()` (`R/marker_checks.R:106`) recomputes it per ALT allele
  for the acceptance gate, which reads an `NA` there as "the frequency is not
  known" and grades the row `unknown`.

`na.rm = TRUE` makes the sum of the *measured* carriers look like the sum of the
carriers. Measured on the current tree with one carrier measured at 0.06 and one
unmeasured:

```
population$alt_freq   0.06      (a claim that the ALT allele is at 6 %)
ALT freq row          ok  6%    (above the 1 % floor)
marker_alt_alleles()  0.06      (no NA, so the gate never asks)
```

The unmeasured carrier may be common; the displayed 6 % is a lower bound
presented as a measurement, and the gate's "unknown frequency" branch — the one
`marker_population_gate()` documents at length — can never fire, because the
value is never `NA`. `marker_alt_alleles()` was already written to answer `NA`
"when none of its haplotypes carries one"; the gap was *some* of them.

## Decision

A frequency is summed only over carriers that all carry one:

- `marker_attach_haplotypes()` sums without `na.rm`, so a partially measured ALT
  frequency is `NA` (and `ref_freq` with it). A target with no ALT haplotype
  still sums the empty vector to `0`: that site really is monomorphic, and the
  gate's existing `no ALT allele -> fail` branch keeps it.
- `marker_alt_alleles()` sums without `na.rm`; `NA` means "any carrier is
  unmeasured", which is what `marker_population_gate()` already reads as
  `unknown`.
- `marker_population_checks()` prints `"-"` instead of `"NA%"` when the ALT
  frequency is not finite, the same spelling `hap covered` uses for a fact it
  could not compute. The gate already maps `"-"` to `pass = NA`.

The floor comparison and `marker_population_warnings()` keep their `is.finite()`
guards, so an unknown frequency warns about nothing and gates nothing.

## Consequences

- A fully measured population table answers exactly as before (the
  `0.55/0.55/0.25/0.20` fixture still reports `80%` and `ok`), so no accepted
  design changes verdict.
- A partially measured table now reports `ALT freq = "-"` and gates `unknown`
  instead of `ok` at the measured part; to pass, the missing share has to be
  measured. This matches `hap covered` (ADR 0130): an unmeasured haplotype is
  unknown everywhere, not absent from whichever sum is convenient.
- `$population$alt_freq` and `$population$ref_freq` may be `NA`; a caller that
  stored the old partial number must resolve the missing share. Every in-package
  reader already guards with `is.finite()`.
