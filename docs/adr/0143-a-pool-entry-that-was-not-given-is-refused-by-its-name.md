# 0143. A pool entry that was not given is refused by its name

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV193
- Builds on: ADR 0134 (a value that was not given is refused, not written as
  `NA`), ADR 0141 (the empty pool keeps its columns)

## Context

`primer_set_compatibility()` is the exported screen behind the multiplex gates:
one row per unordered pair of the pool, with a `run` count, a `dg` and a verdict.
It accepts a named character vector or a list, `unlist()`s it and labels the
entries `p1`, `p2`, … when the names are missing. Nothing between `unlist()` and
the pairwise loop judged what an entry *was*, so an entry that did not hold an
oligo failed late and unnamed, or did not fail at all. Measured before the fix:

```r
primer_set_compatibility(c(ok = "ACGTACGTACGT", gap = NA))
#> Error in `purrr::map2_int()`:
#> ℹ In index: 2.
#> Caused by error in `h()`:
#> ! ... in selecting a method for function 'reverseComplement':
#>   input must be a single non-NA string

primer_set_compatibility(c(ok = "ACGTACGTACGT", blank = ""))
#> # A tibble: 3 × 6
#>   a     b     kind    run    dg pass
#> 1 ok    ok    self     12    NA FALSE
#> 2 ok    blank cross     0    NA TRUE
#> 3 blank blank self      0    NA TRUE

primer_set_compatibility(list(ACGT = 1:3))
#> ... key 49 (char '1') not in lookup table
```

The blank row is the dangerous one: the row says `pass TRUE` while its `dg` is
missing, so a pool with a lost oligo — a join that produced `NA`, a blank from
a spreadsheet cell — reports a clean screen. The other two name neither the
argument (`primers`) nor the entry (`gap`, `ACGT`), so the caller cannot tell
which element of a twenty-primer pool was malformed. An entry that was not given
is not an oligo that happens to be compatible (ADR 0134).

## Decision

After the empty-pool early return and before the entries are labelled, the pool
is judged as a set of oligos:

- a pool that is not a character vector is refused with `typeof()` in the
  message, because that is the type the caller passed;
- an entry that is `NA` or blank is refused by its pool name (`gap`, `p2`), the
  same label the report would have printed.

The check runs after `unlist()` so every shape of input — vector, list, named or
unnamed — is judged once, and after the empty-pool return so an empty pool is
still a legal answer rather than an error (ADR 0141). The alphabet is not judged
here: `tube_compatibility()` maps modified probe marks to `N` before the screen
and the run comparison already treats an unmatched character as
non-complementary, so a probe mark is not a missing oligo.

## Consequences

- `NA` and `""` now abort with `` `primers` has no oligo for `gap` `` (or the
  `p2` label of an unnamed entry) instead of a purrr error or a `pass TRUE` row.
- A non-character pool aborts with `` `primers` must be a character vector of
  oligos, not integer. `` instead of a Biostrings lookup error.
- Every production caller already passes designed, upper-case oligos
  (`R/marker_lamp.R`, `R/marker_lax.R`, `R/marker_tubes.R`), so no measured
  design changes a row; a caller that relied on a blank entry being screened now
  gets an error naming the entry.
- The cost is one `is.na()`/`nzchar()` pass over the pool, before the quadratic
  pairwise screen.
