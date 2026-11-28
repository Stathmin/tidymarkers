# ADR 0087 — A frequency ranks nothing until it is a proportion

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0086 (a frequency is a proportion before it weighs anything)

## Context

ADR 0086 judged `pop_freq` where it *weighs* a variant: `variant_load_in()`,
`zone_dropout()` and `marker_variant_alleles()`. The same column also *ranks*:
`pick_target_snp()` uses it as the last tie-break among otherwise equal
candidates ("prefer the more informative (higher-MAF) locus") through

```r
pf <- v[["pop_freq"]]
maf = if (is.null(pf)) NA_real_ else pmin(pf, 1 - pf)
```

`pmin(pf, 1 - pf)` is a minor-allele frequency only for `pf` in `[0, 1]`.
Outside that domain it is not a MAF and the ordering it produces is not the
documented one. Measured on the tree before this decision (400 bp all-A genome,
two candidates differing only in `pop_freq`, `specificity_candidates = 0L`):

| `pop_freq` of the two rows | picked | should pick |
|---|---|---|
| `5` and `50` (one percent-scale table) | the `5` row | the `50` row |
| `0.01` and `5` (mixed spellings) | the `0.01` row | the `5` row |
| `0.01` and `0.5` (proportions) | the `0.5` row | the `0.5` row |

The percent table is not a caller's inconsistency between two rows: one unit
used throughout gives `pmin(5, -4) = -4` and `pmin(50, -49) = -49`, so the
candidate with the *higher* frequency ranks *lower*. The mixed table is worse:
two spellings of the same share order differently. No later seam catches it —
the design is run afterwards on the picked SNP alone, so `check_variant_weights()`
never sees the table this ranking read. The answer is silently the wrong locus.

## Decision

1. `pick_target_snp()` judges the `pop_freq` column with `bad_proportion()`
   before the MAF term is built, and refuses the table by row, the same message
   vocabulary as `check_variant_weights()`: one frequency in `[0, 1]` per row.
2. `NA` keeps its meaning. The tie-break treats an absent frequency as unknown
   (`maf` stays `NA`, which sorts last), so a table that binds rows without a
   frequency still designs; only a *present* value outside the domain refuses.
   `check_variant_weights()` is therefore not reused here: its documented
   `NA -> 1` fallback is right for a weight and wrong for a tie-break.
3. Only the ranking seam changes. `marker_variant_alleles()` keeps the
   `check_variant_weights()` guard from ADR 0086.

## Rejected alternatives

- Clamp `pf` to `[0, 1]` before `pmin()`: `5` would silently become `1` and the
  caller would never learn the column is in the wrong unit; `50` would tie with
  every other saturated row instead of losing.
- Convert a percent-scale column by dividing by 100: the unit is not declared
  anywhere in the schema, and a real frequency of `5` is impossible, so the
  refusal names the defect instead of guessing a repair.
- Refuse `NA` as well: an optional column with absent rows is the documented
  shape (ADR 0086, `freq_fixture()`), and `arrange()` already reads `NA` as
  "unknown, last".

## Consequences

- A percent-scale or negative `pop_freq` stops `pick_target_snp()` with the row
  that carries it, instead of silently picking the least common locus.
- A table of proportions keeps the documented higher-MAF tie-break; the test
  pins the direction with two rows that differ only in frequency.
- Nothing else reads this column at a ranking seam; plotting still sizes points
  by the raw column (cosmetic, unchanged).

## Verification

`Rscript dev/test.R 'frequencies|target'` — the new refusals plus the
higher-MAF pick, and the existing target tests unchanged.
