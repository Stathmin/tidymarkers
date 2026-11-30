# ADR 0203 — A pattern is looked up in the case it was written in

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV272
- Builds on: ADR 0122 (a lower-case sequence is the same sequence),
  ADR 0142 (a lower-case oligo is the same oligo to the run screen),
  ADR 0158 (a lower-case primer is the same primer in the criterion table),
  ADR 0161 (the base predicates are a checked roster)

## Context

ADR 0161 folded case in the predicates that choose a scan path and in the
predicates that decide whether a primer is plain `ACGT`. It left one reader in
the same file unfolded: `mismatch_profile()` maps the pattern's bases to the
upper-case IUPAC table with

```r
pat_code <- match(strsplit(pattern, "", fixed = TRUE)[[1L]], rownames(cover))
```

A lower-case pattern therefore maps every base to `NA`, `cover[cbind(NA, sub)]`
is `NA`, and `mism <- matrix(!covered, ...)` holds only `NA`. The function's own
rule — "an `NA` in `mism` is never a mismatch" — turns that into **zero**
mismatches. The hit is still found (`matchPattern()` coerces the pattern to an
upper-case `DNAString`), so the caller gets a real hit with a perfect score.

Measured on `DNAStringSet(c(chr1 = "TTTTACGTAAAATTTTACGAATTTT"))`, radius 1:

| pattern | near hit at 17 (`+`) | `n_mismatch` | `penalty` |
| --- | --- | --- | --- |
| `ACGT` | one base differs | 1 | 12 |
| `acgt` | one base differs | 0 | 0 |

The minus strand was already correct, because `hit_profile()` reverse-
complements the pattern through `DNAString`, which upper-cases it — so the two
strands of one lower-case primer disagreed with each other. A direct call,
`mismatch_profile("acgt", "AAAA", "pcr")`, answered `n_mismatch = 0` /
`penalty = 0` against `3` / `36` for the upper spelling.

The failure is silent in the direction that matters: a primer that binds a second
site with one mismatch is reported as binding it perfectly, which raises the
off-target cost and can change the specificity verdict. `exact_hit_table()` is
exported, so this is a caller-supplied sequence, not an internal contract: ADR
0161's ledger rule says such a site is a defect, not an entry.

## Decision

Fold case in the lookup, not in the caller's value:

```r
pat_code <- match(toupper(strsplit(pattern, "", fixed = TRUE)[[1L]]), rownames(cover))
```

The pattern keeps the spelling the caller gave, so hit tables, positions and
messages still show `acgt` (ADR 0160: display spelling is the caller's). Both
strands now run the same fold, and the profiler stays the single point behind
`hit_profile()` and `offtarget_profile()`.

The adjacent doc sentence on `iupac_cover_table()` claimed a subject base outside
the alphabet "is never covered", while the profiler reads such a base as `N`
(wildcard, no mismatch). The sentence now states that behaviour, so the table's
contract and `mismatch_profile()`'s `NA` rule agree.

## Consequences

- `exact_hit_table("acgt", g, max_mismatch = 1)` answers the same profile as
  `"ACGT"`: one mismatch, penalty 12 on the plus strand and 8 on the minus.
- The regression lives in `tests/testthat/test-case-blindness.R`, next to the
  other boundaries of this family: it compares the profiles by row count, by
  sorted `n_mismatch` and `penalty`, and names the near hit at 17 as one
  mismatch with a positive penalty.
- An upper-case pattern is unchanged, so existing hit tables and verdicts keep
  their numbers; `dev/test.R "case-blindness|specificity|insilico|thermo|duplex"`
  is 742 pass / 0 fail / 2 pre-existing warnings / 2 pre-existing skips.
- The case ledger stays at its 14 functions: the profiler contains `toupper()`
  in the same body, so it folds rather than needing an entry.
