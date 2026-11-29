# ADR 0133 — A Tm gap needs every measurement

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0086 (a frequency outside `[0, 1]` is refused, not scored),
  ADR 0130 (a coverage ratio needs every weight),
  ADR 0131 (a partial sum is not a total),
  ADR 0132 (an unknown frequency is answered, not crashed)

## Context

`marker_generic_checks()` (`R/marker_checks_generic.R:261`) grades the row
`probe Tm - primer Tm (C)` for the probe family (`taqman`, `dpcr`, `snapshot`,
`castpcr`). The criterion asks that every probe sit at least 5 C above the
flanking primers, so the observed value is the *worst* pair's gap:

```r
observed[i] <- min(pr$tm, na.rm = TRUE) - max(ptm, na.rm = TRUE)
pass[i] <- is.finite(observed[i]) && observed[i] >= 5
```

A probe whose Tm is not measured (`NA`, the value the package uses for
"unknown") therefore left the minimum, and the gap was taken over the probes
that happened to be measured. Measured on the current tree with a designed
TaqMan marker whose second probe Tm was set to `NA`:

```
observed 5.74   pass TRUE   status pass
```

The unknown probe could sit anywhere — at 40 C the real gap is negative — so the
row reported a pass on a partially measured probe pair. The all-unmeasured case
was worse in a different way: `min(numeric(0) with NA, na.rm = TRUE)` returns
`Inf` and emits base R's `no non-missing arguments to min; returning Inf`, so
the caller saw a stray warning and an `Inf` observation before the row was
classified `unknown`.

The probe table is exactly the kind of table the previous night shifts closed
for haplotype weights: a set of members whose sum or bound is only known when
every member is. ADR 0130 said a coverage ratio needs every weight, ADR 0131
that a partial sum is not a total, ADR 0132 that an unknown is answered rather
than crashed. A gap between two sets is the same question: it is only known
when both sides are measured.

## Decision

The row is unknown until every probe and every primer has a finite Tm:

- `observed` and `pass` stay `NA` when any `probes$tm` or any `primer_tm(dna)`
  is not finite; `marker_evaluation_table()` therefore grades it `unknown`.
- A fully measured probe set computes `min(probes$tm) - max(primer_tm)` exactly
  as before, so no accepted design changes status.
- The `na.rm` arguments are gone, so the empty-set case no longer builds `Inf`
  or leaks a base-R warning; an empty probe table is unknown too.

The Tm values are not judged for spelling here: the row reads a marker object
already built by a designer (or a marker the caller assembled), and the Tm
columns are numeric by construction. The rule is about the *set* being
complete, not about one value's spelling — that is the designer's gate
(ADR 0088 and its amendments).

## Consequences

- A partially measured probe pair now grades `unknown`; the decision cannot
  claim the probe-Tm criterion is met on the measured allele alone.
- The row no longer prints `Inf` or a base-R warning for an empty/unmeasured
  probe table.
- A fully measured TaqMan/Digital PCR/SNaPshot/castPCR marker is byte-for-byte
  unchanged: the worst pair's gap was already the minimum over a complete set.
- This is the fourth reader of the "unknown is not a value" family, and the
  first that is not a frequency. The roster of `na.rm = TRUE` sites is now
  checked by `dev/check-missing.R` (amendment), so the next one is either
  fixed or justified rather than remembered.
