# 0152. An empty dropout table keeps its documented columns

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV203
- Builds on: ADR 0140 (a scan with no hit still has its columns), ADR 0141 (a
  pool with no primer still has the columns of a pool), ZV186, ZV190, ZV191
  (empty input keeps the documented columns)

## Context

`design_sanger_marker()` documents two fields about primer-over-variant allele
dropout: `$allele_dropout`, a table of the population variants that fall under
a primer, and `$allele_dropout_risk`, the verdict.  `sanger_primer_variants()`
documents that table's columns — `primer`, `start`, `end`, `pos`, `haplotype`,
`freq`, `risk`.

Three paths answered `tibble::tibble()` (0 rows, 0 columns) instead:

- the no-`population` branch, where the check did not run and
  `$allele_dropout_risk` is `NA`;
- the filtered population that holds no variant off the target;
- the population where every variant is clear of every primer.

Measured on `e24e4ea0`, before the fix:

```r
m <- design_sanger_marker(genome, snp, flank = 500L)      # no population
names(m$allele_dropout)          #> NULL, but the docs promise seven columns
m2 <- design_sanger_marker(genome, snp, flank = 500L, population = clear)
m2$allele_dropout$risk           #> NULL — a reader of the column gets nothing
```

The 0x0 table is invisible to `nrow()` (the print method and the tests only
count rows), so the shipped behaviour did not fail loudly; a caller that reads
the documented column, or `purrr::map_dfr()`s over the table, gets `NULL` or a
missing-column error instead of "no variant is under a primer".

## Decision

One internal helper, `sanger_dropout_empty()`, names the documented seven
columns once and is used on all three empty paths.  The non-empty path keeps
building the same columns in the same order, so the shape no longer depends on
whether a variant was found.

The verdict stays `NA` when the check did not run and `FALSE` when it ran and
found nothing: an empty table means "none found", the `NA` verdict still means
"not checked".

## Consequences

- A caller can read `$allele_dropout$risk` and `purrr::map_dfr()` over the
  table without a special case for zero rows.
- The print method and the existing `nrow()` tests are unchanged; two tests now
  pin the column names on both the no-population and the clear-population path
  (ZV203).
