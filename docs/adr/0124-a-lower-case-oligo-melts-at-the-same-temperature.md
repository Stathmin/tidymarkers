# ADR 0124 — A lower-case oligo melts at the same temperature

- Status: accepted (amended)
- Date: 2026-11-30
- Builds on: ADR 0122 (a lower-case sequence is the same sequence), ADR 0117
  (an allele is compared case-insensitively)

## Context

ADR 0122 repaired the one case-sensitive pattern builder in the package and
stated the rule: an oligo or a genome fragment is compared without case, because
`read_genome_fasta()` returns upper case, `check_oligo_seq()` and
`normalise_allele()` upper-case their input, and Biostrings folds case-blind.

`primer_tm()` was outside that rule because the case sensitivity lived in the
dependency, not in package code:

```r
primer_tm("ACGTTGCAACGTTGCAACGT") # 58.48
primer_tm("acgttgcaacgttgcaacgt") # NA
# Warning: Tm is NA for 1 region(s): fewer than two A/C/G/T/I bases remained
# after cleaning, ...
primer_tm("acgtrykm")             # NA
primer_tm("ACGTRYKM")             # -58.32
```

`TmCalculator::tm_calculate()` cleans the sequence for its own alphabet. A
lower-case base is not in it, so the whole molecule was discarded and the answer
was "no Tm", which every downstream gate reads as "cannot be judged" — the same
value a template too short to score gets. A user pasting a primer from a
lower-case listing, or a design path that read an oligo from a soft-masked
region, therefore got an unusable Tm for a perfectly ordinary oligo.

The neighbouring thermodynamic paths were measured in the same probe and are
already case-blind: `hairpin_dg_thermo()`, `duplex_dg_thermo()` and their
`internal` engine return identical values for both spellings (0.944, -0.345),
because Biostrings normalises the string on construction.

## Decision

- `primer_tm()` upper-cases its input at the boundary to `TmCalculator`, the one
  call site of that package (`R/marker_thermo.R:553`). The rest of the function,
  the conditions handling and the returned vector are unchanged.
- Nothing else changes: the dependency is not forked or wrapped, and no
  character outside `A`/`C`/`G`/`T`/`I` becomes acceptable. A sequence that is
  still unreadable after upper-casing (an empty string, a digit) answers `NA`
  with the dependency's message, as before.

## Consequences

- `primer_tm("acgttgcaacgttgcaacgt")` and `primer_tm("ACGTTGCAACGTTGCAACGT")`
  both answer 58.48; mixed case and a vector mixing the two spellings agree.
- Upper-case input is unchanged, so every existing Tm, every gate that reads it
  and the golden set keep their numbers; the fix only turns `NA` into the value
  the same molecule always had.
- `test-thermo.R` pins both spellings, mixed case, a vector of both and a
  degenerate base.

## Amendment 2026-11-30 — a character outside the alphabet was dropped, not refused

The Consequences above said a sequence "still unreadable after upper-casing (an
empty string, a digit) answers `NA` with the dependency's message". Measured,
only the empty string does. `TmCalculator` keeps `A`/`C`/`G`/`T`/`I` and drops
every other character, so `primer_tm("ACGT1ACGTAC")` answered 22.06 — the Tm of
`ACGTACGTAC` — and this paragraph's own `primer_tm("ACGTRYKM") # -58.32` is the
same mechanism: the degeneracy was deleted and the remaining bases scored.
ADR 0128 now refuses a character outside the alphabet at the same boundary, so
the case rule of this decision stands and the leniency it claimed never
existed. Numbers for a DNA oligo are unchanged.
