# ADR 0136 — A file with no records still has its columns

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0016 (one allele admission rule for every VCF reader),
  ADR 0018 (the two readers admit the same alleles), ADR 0038 (a read count
  outside the domain is not evidence)

## Context

`read_variant_depth()` (`R/marker_depth.R`) documents its answer as

> a tibble with columns `chrom`, `pos`, `ref`, `alt`, `depth` (DP),
> `alt_depth` (AD of that ALT) and `genotype` (GT string), one row per ALT
> allele.

Both of its paths (`depth_from_samples()` and `read_variant_depth_sites()`)
split `ALT` with `stringr::str_split()` and put the result into the tibble as
`alt = unlist(alts, use.names = FALSE)`. On a VCF with a header and no records
the split is `list()`, and `unlist(list())` is `NULL`.

A `NULL` column is not an empty column in `tibble::tibble()`: the column is
**omitted**. Measured on the tree at `7b74683d`, on a header-only VCF with one
sample column and on a header-only sites-only VCF:

| input | `names()` | warning |
| --- | --- | --- |
| header + `FORMAT S1`, 0 records | `chrom,pos,ref,depth,alt_depth,genotype,alt` | `Unknown or uninitialised column: 'alt'.` (twice) |
| header, sites-only, 0 records | `chrom,pos,ref,depth,alt_depth,genotype,alt` | same, twice |

So a 0-record file answers a table whose `alt` column is in the wrong place and
whose construction warns. The warnings come from `depth_admit_alleles()`, which
reads `x$alt` (absent) and then assigns `normalise_allele(NULL)` — a zero-length
vector — which re-adds the column **last**. The row count and the values are
right; the schema and the console are not. A caller that selects by position
(`x[[4]]`) gets `depth` on an empty file and `alt` on a populated one.

This is the read-side form of the family that ADR 0131 and ADR 0134 fixed on
the write side: a value that is not there was published as a table, and the
tell (`Unknown or uninitialised column`) was a warning rather than an error.
Here the missing thing is not a measurement but the set of rows; an empty set
is still a set of that column's type, not a missing column.

The other two readers were measured under the same inputs and are correct:
`read_variants_vcf()` and `read_variant_genotypes()` return their documented
columns on a 0-record file (the second refuses a file with no sample columns,
which is its documented contract).

## Decision

A reader returns the columns its contract names, whatever the row count.

- `depth_from_samples()` and `read_variant_depth_sites()` build `alt` as
  `as.character(unlist(alts, use.names = FALSE))`, so a 0-record file yields a
  0-length character column in its documented position and
  `depth_admit_alleles()` never reads an absent column.
- No admission rule changes: the allele filter, the normalisation and the
  counted message are the same for one row and for none.

## Consequences

- `read_variant_depth()` on an empty VCF returns
  `chrom, pos, ref, alt, depth, alt_depth, genotype` in that order, 0 rows, with
  no warning. Positional selection is the same on every input.
- The fix is in the constructor, not in `depth_admit_alleles()`: making the
  filter tolerate an absent `alt` would hide the next instance instead of
  preventing it.
- Test: `tests/testthat/test-depth.R`, "a VCF with no records still returns
  every documented column" — both paths, `expect_no_warning()`, exact `names()`
  and `nrow()`.
