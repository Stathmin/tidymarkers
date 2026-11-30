# ADR 0128 — A character outside the Tm alphabet is refused, not dropped

- Status: accepted (amended)
- Date: 2026-11-30
- Builds on: ADR 0124 (a lower-case oligo melts at the same temperature),
  ADR 0125 (a value outside the allowed set is refused, not mapped to one of it)

## Context

ADR 0124 brought `primer_tm()` inside the package's case-blind rule by
upper-casing its input before `TmCalculator::tm_calculate()`. Its Consequences
section stated that "no character outside `A`/`C`/`G`/`T`/`I` becomes
acceptable" and that "a sequence that is still unreadable after upper-casing
(an empty string, a digit) answers `NA` with the dependency's message".

That second sentence is not what the dependency does. `TmCalculator` *cleans*
the sequence for its own alphabet: it keeps `A`, `C`, `G`, `T` and `I`, drops
every other character, and scores what is left. Measured on the current tree:

```r
primer_tm("ACGTACGTAC")   # 22.0586
primer_tm("ACGT1ACGTAC")  # 22.0586  <- the digit is dropped
primer_tm("ACGTUACGTAC")  # 22.0586  <- RNA U is dropped
primer_tm("ACGTRACGTAC")  # 22.0586  <- IUPAC R is dropped
primer_tm("ACGT-ACGTAC")  # 22.0586  <- a stray character is dropped
primer_tm("ACGTXACGTAC")  # 22.0586  <- a typo is dropped
primer_tm(NA_character_)  # Error in .new_IRanges_from_start_end(...):
                          #   'start' or 'end' cannot contain NAs
```

So a typo, an RNA oligo, an IUPAC degenerate primer or an `NA` element did not
answer "cannot be judged"; it answered a finite Tm for a shorter molecule the
caller never named. Every downstream gate reads a finite Tm as a measurement, so
the wrong number propagated silently — the same failure class as ADR 0125, but
inside a dependency whose cleaning cannot be switched off.

The rest of the package already behaves as if this boundary were strict: the
design paths keep a concrete base on the internal oligos (`test-as-primer.R`,
"the internal (concrete) AS-alt keeps a real base, so the specificity/thermo
machinery never sees an IUPAC letter"), and `primer_nose_spec()`
(`R/marker_plot_methods.R`) filters `^[ACGT]+$` before it calls `primer_tm()`.
Only the exported boundary itself was lenient.

`N` already failed, but with the dependency's message ("No valid regions left
for tm_nn calculation after filtering sequences with 'N'"), which names neither
the argument nor the offending oligo.

## Decision

- `primer_tm()` checks its input after upper-casing, before the dependency sees
  it: an element that is `NA`, or that contains a character outside
  `A`/`C`/`G`/`T`/`I`, is refused with the package's own message naming the
  oligo's position and the offending character
  (`"Oligo 2 has `Y`; the Tm alphabet is A, C, G, T, I."`).
- `I` stays acceptable: it is in the dependency's alphabet and changes the
  answer, so it is a read base, not a dropped one.
- An empty string is not a character outside the alphabet; it keeps the
  documented `NA` with the dependency's warning (ADR 0124).
- The `@param seq` documentation states the alphabet. No other function, and no
  number for a DNA oligo, changes.

## Consequences

- `primer_tm("ACGT1ACGTAC")`, `primer_tm("ACGTUACGTAC")`,
  `primer_tm("ACGTYACGTAC")` and `primer_tm(NA_character_)` now abort with the
  package's message instead of scoring another molecule or reaching IRanges.
- `N` keeps failing, now with the same clear message as every other
  non-alphabet character.
- Every DNA oligo keeps its Tm bit for bit; the design, QC, plot and golden
  paths already avoid non-DNA input, and `Rscript dev/test.R` over
  `design|qc|priors|as-primer|thermo` is green (277 pass, 0 fail).
- A caller who wants a Tm for a degenerate primer must expand it to its concrete
  members first; the package never averaged over IUPAC codes before, it only
  silently ignored them.

## Amendment (2026-11-30): IUPAC codes are read, not refused

The refusal list this ADR set is correct for a character that is not a molecule:
a digit, `U`, punctuation, `NA`. It was wrong for IUPAC degeneracy: a degenerate
primer is a physical mixture, and its Tm is a property of that mixture. ADR 0220
expands the codes through `Biostrings::IUPAC_CODE_MAP` and averages the members'
Tm; `I` stays a base. Everything else in this ADR stands: an unreadable
character is refused by name, an empty oligo keeps its `NA`, and no concrete
DNA oligo changes its Tm.
