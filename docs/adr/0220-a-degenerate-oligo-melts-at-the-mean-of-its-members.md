# ADR 0220 — A degenerate oligo melts at the mean of its members

- Status: accepted
- Date: 2026-11-30
- Amends: ADR 0128 (a character outside the Tm alphabet is refused, not dropped)
- Builds on: ADR 0124 (a lower-case oligo melts at the same temperature),
  ADR 0008 (user scenarios are the executable contract)

## Context

ADR 0128 made `primer_tm()` refuse every character outside
`A`/`C`/`G`/`T`/`I`, because `TmCalculator` silently drops what it cannot read
and would score a shorter molecule than the caller named. That was right for a
typo, an RNA base or an `NA`. It was also applied to IUPAC degeneracy, on the
argument that "the design and plot paths already keep an IUPAC letter away from
this boundary".

The argument does not hold for multi-allelic KASP. A site whose ALT primer must
cover several alleles carries the IUPAC consensus of them at its 3' end
(`marker_site_class()` -> `"degenerate"`, ADR 0118), and the Makhoul 2020 table
the test-suite uses as a fixture contains three
common primers with one code each (`Y`, `W`, `R`). The physical oligo is a
mixture; its melting temperature is a property of that mixture. Refusing it
pushed the expansion into a test helper (`primer_tm_iupac()`), which is the
signal that the boundary, not the caller, owns this rule.

Measured on the current tree: `primer_tm("ACGTYACGTAC")` aborted, while the
mean of its two members answered a finite value; the R-CMD-check matrix failed
on `test-invariants.R` for exactly this reason.

## Decision

- `primer_tm()` accepts the IUPAC codes `R`, `Y`, `S`, `W`, `K`, `M`, `B`, `D`,
  `H`, `V` and `N` in addition to `A`, `C`, `G`, `T` and `I`.
- Each degenerate position is expanded through
  `Biostrings::IUPAC_CODE_MAP`, the package's one ambiguity table, and the
  oligo's Tm is the mean over the concrete molecules the codes stand for. `I`
  stays a base: it is in the dependency's alphabet and is not an ambiguity code.
- The result has one value per input oligo, in input order. A concrete oligo has
  one member and keeps its own Tm bit for bit.
- The expansion is capped at 4096 molecules per oligo (`TM_MAX_VARIANTS`); past
  the cap the mixture is refused by name rather than silently truncated.
- Every other character (digit, `U`, a stray punctuation mark, `NA`) is still
  refused with the package's own message; the message now names the IUPAC codes
  as part of the alphabet.

## Consequences

- `primer_tm("ACGTYACGTAC")`, `primer_tm("ACGTRACGTAC")` and
  `primer_tm("ACGTNACGTAC")` answer the mean over their 2/2/4 members;
  `test-thermo.R` pins those three, the vector order and the cap.
- `helper-invariants.R` calls `primer_tm()` directly again; the test-side copy of
  the expansion is gone.
- ADR 0128 stands for the characters that are not a mixture: its refusal list
  loses the IUPAC codes and keeps digits, RNA and `NA`.
- A primer with many `N`s costs `4^k` Tm calculations; 4096 is roughly 40 ms on
  the development machine, and the design paths never generate one.
