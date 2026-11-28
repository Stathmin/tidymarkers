# ADR 0113 — A variant-row chromosome selector is one name

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0072 (a feature chromosome is one name),
  ADR 0018 (a raw identifier is admitted before normalisation)

## Context

ADR 0072 fixed the chromosome selector of `marker_features()` and named the
reason: a selector is one name, checked before it is compared, so that a
vector cannot be recycled against the table. `read_variants_vcf()` had carried
the same check since ADR 0018.

`as_variant_row()` filters the same way and did not carry it:

```r
x <- x[as.character(x$chrom) == ath_chrom(chrom), , drop = FALSE]
```

| input (`chroms = c("Chr2", "Chr1", "Chr1")`) | before the fix |
|---|---|
| `chrom = c("Chr1", "Chr2")` | one arbitrary row kept (pos 30), no message |
| `chrom = NA` | the mask is `NA`, zero rows, "0 matched" |
| `chrom = ""` | zero rows, "0 matched" |

The pair was recycled element-wise, so the row that survived depended on how
many rows a chromosome happened to have, not on the name the caller wrote.
R also warned "longer object length is not a multiple of shorter object
length" — a warning nobody reads in a pipeline, and the wrong row was
returned anyway.

## Decision

- A non-`NULL` `chrom` must be one non-empty, non-`NA` name, checked before
  the comparison, with the family message
  `` `chrom` must be one chromosome name. ``
- `NA` chromosome values are dropped from the mask
  (`!is.na(x$chrom) & as.character(x$chrom) == ath_chrom(chrom)`), so an
  absent name can never become an all-`NA` row through `x[NA_logical, ]`.
- The matched row's own chromosome and `pos` are still judged after the
  filter, before the cast; that part of ADR 0018 is unchanged.

## Alternatives rejected

- **Filter with `%in%`.** ADR 0072 already rejected it: the input family takes
  one name for `chrom`, and a set selector would answer a question the rest of
  the API refuses to answer.
- **Keep the recycling and raise the warning to an error.** The message would
  name the comparison, not the argument, and the count would already be wrong.
- **Validate after the one-row count.** A wrong selector that happens to keep
  one row would pass the count and surface as "one variant", not as a bad
  selector.

## Consequences

- `as_variant_row(chrom = )` reads one chromosome or refuses the selector.
- `chrom = NULL` (no filter) and a name absent from the table behave exactly
  as before: the former keeps every row, the latter reports "0 matched".
- The guard is one helper, `check_chrom_name()` (`R/marker_validate.R`), and
  the readers that compare a caller's `chrom` call it: `read_variants_vcf()`,
  `read_variants_vcf_va()`, `marker_features()` and `as_variant_row()`
  (ADR 0113 amendment, ZV158). `normalise_features()` only ever receives a
  variant row's own `chrom`, so it is not another entry point.

## Verification

- `tests/testthat/test-io.R`: "as_variant_row takes one chromosome name, not a
  recycled vector" — the pair, `NA`, `""` and `character()` are refused with
  "one chromosome name", and `chrom = "Chr2"` still returns pos 10.
- `Rscript dev/test.R io` — 31238 pass / 0 fail.
