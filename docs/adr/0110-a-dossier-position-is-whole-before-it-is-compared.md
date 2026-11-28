# 0110 — A dossier position is whole before the record compares it

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0068](0068-a-position-column-is-whole-in-its-spelling.md)
  (a position is judged by its spelling), [ADR 0045](0045-a-position-is-a-whole-number-before-the-cast.md)
  (a base is whole before any cast)

## Context

`locus_dossier_read()` (a Merovingen `gwas-locus-dossier-v1` document) checks
that `locus.bp` is present and not missing, then `locus_dossier_locus()` did:

```r
bp <- as.integer(locus$bp)
abd <- suppressWarnings(as.integer(assoc$bp %||% NA_integer_))
if (!is.na(abd) && abd != bp) {
  abort_msg("The dossier ... disagrees with itself about the locus position.")
}
```

`as.integer(25001.5)` is `25001` in R, without a warning. A dossier that names
`bp = 25001.5` therefore designed at base 25001, a base the record does not
name. The disagreement check could not see it either: `25001.5` in the locus
and `25001` in the association both become `25001`, so the two spellings
that disagree about the locus looked consistent. `0` and negative values
passed the same way, because the cast never asks whether the result is a
position.

This is ADR 0068's family in the one reader the ZV138 audit did not cover:
that audit walked the `formals()` of exported functions, and a dossier
position is a field of a parsed document, not an argument.

## Decision

The dossier reader judges each recorded position in its recorded form, before
any cast, with `bad_position()` — the package's one predicate for "a positive
whole base". Both `locus.bp` and `associations[[1]]$bp` are judged; the
association field stays optional (`NULL` means the record did not repeat the
position), but a value that is present must be a positive whole number.

The refusal names both recorded values, so a caller can see which side is
wrong instead of guessing:

```text
The dossier at 'x.json' has a locus position that is not a positive whole number.
locus.bp = 25001.5, associations[[1]]$bp = 25001
```

Only after both pass are they cast, and the existing disagreement check then
compares two whole numbers.

## Consequences

- A fractional, zero or negative dossier position is refused before the crate
  designs anything; it is not truncated into a plausible base.
- The self-disagreement check can no longer be satisfied by truncating both
  sides to the same integer.
- `25001.5` in a dossier and `25001` in its association is refused as a
  non-whole position, not reported as agreement.
- No shipped fixture changes: both soybean dossiers carry whole `bp` values.
- Limit: this closes the dossier reader, not every record reader. The next
  document field that names a base is a new member of the family until it is
  judged in its recorded form; the ZV138 method (walk the reader, not the
  argument) is the way to find it.
