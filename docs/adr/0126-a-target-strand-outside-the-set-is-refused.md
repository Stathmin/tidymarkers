# ADR 0126 — A target strand outside the two-value set is refused before the orientation is chosen

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0125 (a value outside the allowed set is refused, not mapped
  to one of it), ADR 0090 (a strand is a two-value set)

## Context

ADR 0125 routed the shared geometry helpers through `check_strands()`: a value
that is not `"+"` or `"-"` is an error, not the minus branch. The target table
was the next boundary of the same shape, and it was still open.

`marker_targets(strand = )` and a `data` table with a `strand` column store the
value as given (`check_target_loci()` judged the chromosome, the alleles and
`alt2`, never the strand). The orientation is chosen later, once per row, in
`normalise_locus_strand()`:

```r
if (!identical(as.character(snp$strand[[1L]]), "-")) return(snp)
```

Every value that is not `"-"` therefore means plus. Measured before the fix:

| call | stored strand | alleles designed |
|---|---|---|
| `marker_targets(..., strand = "-")` | `-` | reverse-complemented |
| `marker_targets(..., strand = "minus")` | `minus` | plus-strand alleles |
| `marker_targets(..., strand = "x")` | `x` | plus-strand alleles |
| `marker_targets(..., strand = "")` | `` | plus-strand alleles |
| `marker_targets(..., strand = NA)` | `NA` | plus-strand alleles |
| `marker_targets(data = tbl)` with `strand = "minus"` | `minus` | plus-strand alleles |

A variant written on the minus strand and labelled with any spelling other than
the exact `"-"` was designed on the complementary allele: a different physical
primer for that SNP, returned under a label that says the other orientation,
with no message. `NA` is the common case — a join that lost the column, or a
reader that left it unset, inherits "plus" silently. The `@param strand` of
`marker_targets()` names `"+"`/`"-"` as the set, so the caller has no reason to
expect another value to mean plus.

## Decision

- `check_target_loci()` validates `strand` as a two-value set and refuses the
  first row outside it, naming the row and the value:
  `` Target row 2 has `strand` = minus; a target strand is "+" or "-". ``
  Both plan routes (`marker_targets()` explicit columns and a `data` table) go
  through this check, so the error arrives when the layer is built.
- `normalise_locus_strand()` calls the existing `check_strands()` before the
  orientation branch, so a designer reached without a plan (the internal design
  path) also refuses instead of reading "not minus" as plus. The branch then
  reads a value it already judged.

## Consequences

- `"+"` and `"-"` keep their exact behaviour, so every existing plan, design,
  cache key and golden-set verdict is unchanged.
- A `strand` column that lost its value now stops the plan with the row and the
  value, instead of producing the plus-strand design under a minus label.
- `test-plan.R` pins four unreadable values on the explicit route, the same
  value in a `data` table, and the direct orientation call; the two read
  values keep their geometry (`"+"` unchanged, `"-"` complemented).
