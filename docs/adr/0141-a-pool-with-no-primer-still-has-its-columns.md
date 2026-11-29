# 0141. A pool with no primer still has the columns of a pool

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV191

## Context

`primer_set_compatibility()` (`R/marker_pool.R`) is exported and documents its
answer as "a tidy tibble: `a`, `b`, `kind`, `run`, `dg`, `pass`". The pool is
`unlist()`ed first, because the argument may be a named vector or a list of
them:

```r
primers <- unlist(primers, use.names = TRUE)
if (is.null(names(primers)) || any(!nzchar(names(primers)))) {
  names(primers) <- paste0("p", seq_along(primers))
}
```

An empty pool reaches that line as one of two shapes. `character(0)` and
`list()` give `NULL` after `unlist()`, and `list(pool = character(0))` gives a
named `character(0)`. In both cases `seq_along()` is `integer(0)`, and
`paste0("p", integer(0))` is **not** `character(0)`: `paste0()` recycles to the
longest argument, so it answers `"p"` — one name for zero elements. Assigning
it fails:

```r
primer_set_compatibility(character(0))
#> Error: 'names' attribute [1] must be the same length as the vector [0]
primer_set_compatibility(list(character(0)))
#> same
```

A caller that builds the pool from an empty selection (no candidate passed the
previous filter) gets an internal base-R message that names neither the
function nor the argument, instead of "there are no pairs". `tube_compatibility()`
answers `NULL` for fewer than two oligos by contract, so the internal path is
guarded; the exported entry point is not.

## Decision

An empty pool answers the table with no rows:

```r
if (!length(primers)) {
  return(tibble::tibble(
    a = character(), b = character(), kind = character(),
    run = integer(), dg = numeric(), pass = logical()
  ))
}
```

`!length()` covers both shapes above, because the named `character(0)` is
length zero too. The types are the ones a populated call already returns:
`run` from `purrr::map2_int()`, `dg` numeric, `pass` logical. This is the rule
ADR 0136 gave a 0-record VCF and ADR 0140 gave an empty scan: a set with no
members is still a set with columns.

## Consequences

- `primer_set_compatibility(character(0))`, `(list())` and
  `(list(pool = character(0)))` answer a 0-row, 6-column tibble instead of an
  error; `primer_set_compatibility(c(A = "…"))` is unchanged.
- Binding a pool report with another one no longer needs a special case for
  the empty pool.
- An empty pool is not refused: it has no pair to reject, and the function's
  contract is a report, not a design. A non-character or `NA` primer is outside
  this decision and still reaches `complementary_run()`.
