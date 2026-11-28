# ADR 0129 — A haplotype frequency is a proportion in its own spelling

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0086 (a frequency outside `[0, 1]` is refused, not scored),
  ADR 0068 (a value is judged by its spelling before the cast)

## Context

ADR 0086 gave the package one spelling-aware predicate for a share,
`bad_proportion()` (`R/marker_validate.R:314`): it flags a percentage in
`[0, 1]`'s clothing, a negative or above-one value, and a spelling the cast
cannot read. It also recorded the symptom it was aimed at: "the haplotype reader
turned an unparseable share into `0`, silently removing that haplotype from the
population".

The haplotype reader never calls it. `normalise_haplotypes()`
(`R/marker_haplotypes.R:24`) casts with `as.numeric()` and then treats `NA` as
the documented "unmeasured frequency" (the comment above the `dplyr::summarise()`
guard says so). Measured on the current tree, on a one-row table:

| `freq` | value kept | what the reader believes |
|---|---|---|
| `0.4` | `0.4` | a 40 % haplotype |
| `"0.4"` | `0.4` | a 40 % haplotype |
| `"60%"` | `NA` | not measured |
| `"0,6"` | `NA` | not measured |
| `factor("0.4")` | `1` | a 100 % haplotype |
| `5`, `"5"`, `-0.1`, `NaN`, `Inf` | refused | — |

Two of those rows are wrong and neither is loud. A share exported as a
percentage (`"60%"`, the spelling the package refuses everywhere else) arrives
as *unmeasured*, and `marker_attach_haplotypes()` sums the ALT frequencies with
`na.rm = TRUE`, so a population whose shares were all written that way reads as
`ALT freq 0%` — a monomorphic site. Worse, `factor()` is a plausible shape for a
column read out of a model matrix or a `read.csv()` with `stringsAsFactors`:
its *code* becomes the frequency, so the first level is always 100 % and no
other level survives the `[0, 1]` check. `bad_proportion()` already answers both
(`TRUE` for a factor, `TRUE` for a misspelled character) and was simply not
reached.

## Decision

`normalise_haplotypes()` judges `freq` in the cell the caller gave, through
`bad_proportion()`, and refuses a row it cannot read:

- `NA` in the input stays the documented "unmeasured" value — the spelling check
  runs as `bad_proportion(raw) & !is.na(raw)`, so an empty cell is not a
  misspelling.
- A factor, a logical, a list, a complex value, a percentage, a decimal comma
  and any other spelling `as.numeric()` cannot read abort with the row number,
  the class and the value: "Haplotype row 1 needs `freq` as NA or one proportion
  in [0, 1]; got factor 0.4."
- The existing `[0, 1]`/`NaN`/`Inf` message keeps its wording and its order, so
  a numeric value out of range is still refused by the check that names the
  range. The cast suppresses its own "NAs introduced by coercion" warning: the
  row is named by the refusal that replaces it.

## Consequences

- A numeric share, a character share and `NA` behave exactly as before; the
  `test-haplotypes.R` cases for `NA`, `NaN`, `Inf`, `-0.1` and `250.9` still
  pass with their original messages.
- A factor column, a `"60%"` column and a `"0,6"` column are now refused at the
  table edge, naming the row. A caller with such a table converts it once
  (`as.numeric(as.character(x))`) — the package does not guess which of the two
  readings the caller meant.
- The frequency that reaches `marker_attach_haplotypes()`, the KASP haplotype
  selection and `marker_population_checks()` is now either a proportion the
  caller wrote or `NA`; no code path turns a measured share into `NA` any more.
