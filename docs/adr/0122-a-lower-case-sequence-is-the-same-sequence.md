# ADR 0122 — A lower-case sequence is the same sequence

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0118 (an allele roster is compared without case), ADR 0117 (a
  site class judges the reference allele), ADR 0062 (validate before the grid)

## Context

Every other sequence reader and predicate in the package normalises case:
`gc_frac()` calls `toupper()` before counting, `check_oligo_seq()` returns the
upper-cased oligo, `normalise_allele()` upper-cases and maps IUPAC codes,
`read_genome_fasta()` hands back an upper-cased `DNAStringSet`, and the
haplotype, HRM, informativeness and duplex modules all `toupper()` their input.
Biostrings does the same for the structural screen:
`has_palindrome("acgtacgt")` answers `TRUE`, like its upper-case twin.

`repeat_regex()` was the exception. It is the one builder of the homopolymer and
SSR pattern, so its answer decides `has_run()`, `has_repeat()`,
`find_repeats()` and the span mask in `plot_ssr()`. Measured before the fix:

| call | answer |
|---|---|
| `has_repeat("ACACAC")` | `TRUE` |
| `has_repeat("acacac")` | `FALSE` |
| `has_run("AAAA")` | `TRUE` |
| `has_run("aaaa")` | `FALSE` |
| `find_repeats("acacac")` | `list(character(0))` |

The consequence is a screen that reports a repeat-free oligo as clean when the
caller typed or exported it in lower case — a soft-masked reference, a
hand-pasted primer from a paper, or an oligonucleotide ordered in lower case.
The package's own genome readers mask the difference, which is why no
end-to-end test noticed: `read_genome_fasta()` upper-cases, so
`screen_snp_targets()` on a soft-masked FASTA gives the same `n_ok` as on the
hard-masked one. The exported predicates take a plain `character` vector and
never see a reader, so they did not inherit that normalisation.

## Decision

- `repeat_regex()` builds a case-insensitive pattern (`(?i)`). One flag in the
  one builder repairs every caller: `has_run()`, `has_repeat()`,
  `find_repeats()`, `plot_ssr()` and the `screen_one_chrom()` mask agree on
  case, as the rest of the package already does.
- `find_repeats()` returns the units as they were matched; a genuinely
  mixed-case sequence can therefore report both spellings of the same unit. The
  question it answers is "which units repeat", and the spelling is the caller's.
- No input is refused for case alone. A lower-case sequence is valid DNA in
  every other entry point, so refusing it here would be a new rule the package
  does not hold.

## Consequences

- `has_repeat()`, `find_repeats()` and `plot_ssr()` answer the same for a
  sequence and its `toupper()` twin; `test-ssr.R` pins the four measured rows.
- The gate needs no genome fixture: the two sequences are the test.
- The cost is one inline flag in a compiled pattern, not a second pass over the
  sequence; the screening hot path is unchanged.
