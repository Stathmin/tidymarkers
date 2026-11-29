# 0140. A scan with no hit still has its columns

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV190

## Context

`hit_tables_per_chrom()` (`R/marker_specificity_hits.R`) scans one primer
pattern against each chromosome and restates the hit table's schema when
nothing was found:

```r
res <- lapply(chroms, scan_one)
out <- purrr::list_rbind(res)
if (is.null(out)) {
  out <- tibble::tibble(chrom = character(), start = integer(), ...)
}
```

The `if (is.null(out))` branch never runs. `scan_one()` answers `NULL` for a
chromosome with no hit, and `purrr::list_rbind()` drops the `NULL`s and returns
a **0-column** `data.frame` rather than `NULL`. Measured before the fix:

```r
primer_hit_table("AAAAAAAAAAAAAAAAAAAA", g, 0L, "kasp")
#> data frame with 0 columns and 0 rows    # 21 hits: 11 documented columns
```

`exact_hit_table()` and `offtarget_profile()` did keep their schemas on an empty
scan, so the inconsistency was local to this function.

A table without columns answers `NULL` for every column: a caller that filters
`hits$seed_mismatch` or binds hit tables of several primers gets no rows and no
error, exactly the class ADR 0136 records for a 0-record VCF.

## Decision

The schema is restated whenever the bound result has no rows, not only when it
is `NULL`:

```r
if (is.null(out) || nrow(out) == 0L) {
```

`scan_one()` returns either `NULL` or a table with at least one row, so "no
rows" and "no columns" are the same event here. The restated schema is the one
the function already declared; no column type changes.

## Consequences

- A primer that hits nothing answers the documented eleven columns, each
  0-length, matching `exact_hit_table()`.
- Callers can bind hit tables of several primers without a schema mismatch and
  can read `$penalty` on an empty scan.
- Nothing that previously worked changes: a scan with a hit never enters the
  branch.
