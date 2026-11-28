# ADR 0125 — A value outside the allowed set is refused, not mapped to one of it

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0085 (a fractional coordinate is refused, not truncated),
  ADR 0123 (a target with no allele is refused, not dropped)

## Context

Two boundaries accepted a value they could not read and silently chose a
meaning for it.

**Strand.** `primer_interval()` builds a primer's genomic window from one SNP
position and one strand. Its branch is `if (identical(strand, "+")) plus else
minus`, so every other string took the minus branch:

```r
primer_interval(100L, "+", 20L) # 81-100
primer_interval(100L, "x", 20L) # 100-119, the minus-strand window
primer_interval(100L, "", 20L)  # 100-119
primer_interval(100L, NA_character_, 20L) # 100-119
```

A typed `"x"`, a blank, or an `NA` inherited from a join that lost the strand
column therefore built the other strand's amplicon from the same table — a
different physical primer, reported as the design for that SNP, with no message.
The function is exported and its `@param strand` names no default, so a caller
has no way to know a non-`"+"` value means minus.

**Sequence name.** `genome_length()` looked the name up with `genome[[chrom]]`.
For a bare `DNAStringSet` a missing name gives `NULL` and `length(NULL)` is `0`;
for a `marker_genome` the name indexes a named vector, where `[[` raises
"subscript out of bounds" before the function's own `is.null()` guard can run.
So `snp_template()` — which clips its window with `genome_length()` — refused an
unknown chromosome with "`end` must be one positive whole number; got 0", or
died with a base-R subscript error, instead of naming the sequence that was not
there. ADR 0123 repaired `genome_seq()`; its sibling lookup kept the defect.

## Decision

- `primer_interval()` refuses a strand that is neither `"+"` nor `"-"`, naming
  the value it got: `` `strand` must be "+" or "-"; got "x". ``
- `genome_length()` checks the name against the sequence names for both genome
  kinds and answers `abort_msg("Unknown sequence: {chrom}")`, the message
  `genome_seq()` already used.

## Consequences

- `"+"` and `"-"` keep their exact geometry, so every existing window, primer
  and golden-set verdict is unchanged.
- A bad strand or an unknown chromosome is now an error naming the value, not a
  plausible-looking window on the wrong strand or a refusal about a coordinate
  the caller passed correctly.
- `test-geometry.R` pins both strands plus four unreadable values;
  `test-genome.R` pins the unknown name for an in-memory set and for an indexed
  genome.
