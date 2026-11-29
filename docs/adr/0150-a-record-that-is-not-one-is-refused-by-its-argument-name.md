# 0150. A record that is not one is refused by its argument name

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV201
- Builds on: ADR 0149 (a parallel backend that is not one is refused by its
  argument name), ADR 0134 (an unnamed record is refused, not written as `NA`)

## Context

`write_marker_results()`, `export_primers()` and `marker_primer_table()` all take
`assay` and `gene`, documented as "assembled assay" and "gene record".  The file
base is built from `gene$symbol` and `assay$snp`; nothing checked that the two
arguments were records.  Measured on `b254b82b`, with a real assembled assay and
the gene's symbol instead of its record — the value a caller usually has in
hand:

```r
write_marker_results(assay, "AT4G05320", dir = dir)
#> Error in gene$symbol: $ operator is invalid for atomic vectors
```

The message comes from base R at the `$` access.  It names neither the function
nor the argument, and the same text appears whether the caller passed the symbol,
a gene id vector or a `marker_gene` object that this writer cannot read.  The
package already refuses an unnamed record by argument path
(`` `gene$symbol` must be a non-empty scalar ``) — the shape was judged, the
container was not.

## Decision

One internal `check_assay_gene(assay, gene)` judges both arguments before the
first `$` access, and is called by `marker_primer_table()` and
`assay_output_base()` (the latter serves `write_marker_results()` and
`export_primers()`, so all three entry points are covered once):

- `assay` must be a list (the `marker_assay` contract is list-shaped; a plain
  list fixture in the tests keeps working):
  `` `assay` is not an assembled assay: it is <character>.``
- `gene` must be a list:
  `` `gene` is not a gene record: it is <character>.`` with the one-line hint to
  pass `list(symbol = ...)`.

The existing field checks stay where they are: a record that is a list but has
no usable `symbol` still answers `` `gene$symbol` must be a non-empty scalar ``,
which names the field the caller must fix.

## Consequences

- A symbol passed where the record belongs fails at the argument, naming it and
  its class, instead of at a base `$` error.
- The refusal is written once for three public writers; a fourth reader of
  `assay$snp` calls the same check.
- No working call changes: a real `marker_assay` and a `list(symbol = ...)` pass
  through untouched.
