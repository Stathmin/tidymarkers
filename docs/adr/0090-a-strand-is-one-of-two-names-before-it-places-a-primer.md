# ADR 0090 — A strand is one of two names before it places a primer

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0057 (a call argument is judged where the caller names it),
  ADR 0089 (a ranking target is one number before it ranks)

## Context

The designers place a molecule by asking one question: `identical(strand, "+")`.
The minus branch is the `else`, so every other spelling is a minus-strand design
that keeps the caller's word in the `strand` column.  The screen does the same
through `tidyr::crossing(strand = strands, length = lengths)`.

Measured on the tree before this decision:

| call | result |
|---|---|
| `design_common_primers(w, 300L)` | 5 candidates on `"+"` |
| `design_common_primers(w, 300L, strand = "x")` | 5 candidates on the minus-strand geometry, no refusal |
| `design_as_primers(w, 300L, ref, alt, strands = "x")` | 56 rows, every one labelled `"x"` |
| `design_as_primers(..., strands = c("+", "x"))` | 112 rows, `"+"` and `"x"` |
| `design_as_primers(..., strands = character(0))` | an empty result, which reads as "no candidate" |

`design_crispr_marker()` was the exception: `crispr_guide_candidates()` already
ran `match.arg(strands, c("+", "-"), several.ok = TRUE)`.  The other public
entries did not, so the same word meant two different things across schemes: a
refusal in CRISPR, a mislabelled molecule everywhere else.

## Decision

1. `check_strands(x, arg, multi = FALSE)` in `R/marker_validate.R` accepts
   `"+"` or `"-"`, or for `multi = TRUE` a non-empty subset of them, and returns
   the selector unchanged.  `NA`, an empty vector, an unknown spelling and, for
   the scalar form, a two-element vector are refused with the argument named and
   the value shown.
2. The guard runs at the public entry, before any grid or interval exists:
   `design_common_primers()` judges `strand`; `design_as_primers()`,
   `design_as_primers_indel()` and `screen_snp_targets()` judge `strands`.
3. Internal helpers keep taking the selector their caller already judged
   (`make_as_primer()`, `primer_candidates()`, `screen_one_chrom()`), so the
   rule is not repeated per rung (ADR 0057).
4. CRISPR keeps its existing `match.arg()` call; it already refuses both a bad
   spelling and an empty selector and is not re-plumbed through the new helper.

## Rejected alternatives

- Treat any non-`"+"` string as `"-"`: that is exactly the defect, and it hides
  the typo while returning a design the caller did not ask for.
- `match.arg()` everywhere: it refuses the values, but its message names `arg`,
  not the caller's formal; the house rule is that a refusal names the argument
  the user wrote.  CRISPR keeps it because its message is already part of that
  scheme's tested surface.
- Coerce `"plus"`/`"forward"` to `"+"`: invented aliases nobody asked for.

## Consequences

- `strand = "x"` stops with `` `strand` must be one of "+" and "-"; got [x] ``.
- `strands = character(0)` stops instead of returning an empty design.
- `strands = "+"` stays legal for the multi-strand entries; every existing call
  and test passes it and is unchanged.
- The screen names the selector before it reads the genome, so a typo costs no
  scan.

## Verification

`Rscript dev/test.R '(design-common-primers|as-primer|indel|screen)'` — 230
pass / 0 fail.  Each new test asserts the argument name and the refused value.
