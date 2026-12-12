# ADR 0232 — A range read answers the whole genome the same way at any chunk size

- Status: accepted
- Date: 2026-12-13
- Builds on: ADR 0005 (index-backed genome access), ADR 0230 (a system
  searches every declared range and every chromosome)
- Related: `genome_scan_ranges()`, `tidymarkers.genome_scan_chunk`,
  `pattern_hits_batch()`, `in_silico_pcr()`

## Context

ADR 0230 made the scanners read overlapping windows instead of a whole
chromosome, and `test-exact-pruning.R` compared a 50 bp chunk with one pass on
a single chromosome. That is a necessary check, not the claim the reader makes:
the scanners run over every chromosome, and a product table carries list-column
attributes whose byte representation can vary with the batching even when the
values agree.

The whole-genome differential found one such difference. A one-mismatch hit
profile is built in one vectorised pass, and `split()` names the
`mismatch_positions` list by hit column; an exact hit takes the single-hit path
and returns an unnamed list. Two chunk sizes that put a chromosome wholly in one
window therefore serialised the same products with different list names. Values
were equal; bytes were not.

## Decision

- The range reader is judged on the **whole genome**: the same final primers,
  every chromosome, at 1 Mb, 5 Mb and 50 Mb, with the off-target hit set and the
  in-silico PCR product table compared with `serialize(..., NULL)`.
  `expect_equal()` is not the gate; `expect_identical()` on the serialised bytes
  is.
- The fixture has three chromosomes (1.2 Mb, 0.7 Mb, 2.5 Mb), one planted
  product per chromosome, an off-target product on a second chromosome and a
  forward hit at 999 990 that crosses the 1 Mb window boundary.
- The hit profile's list column is unnamed at the source
  (`unname(split(...))` in `mismatch_profile_grid()`), so the batched and
  single-hit paths produce one representation.
- A configuration that disagrees is a reader bug and is fixed or withdrawn; it
  is not excused by "the values are the same".

## Consequences

- `test-genome-range-equivalence.R` replaces the single-chromosome equivalence
  claim with the whole-genome one.
- The fixture costs ~5 s: 4.4 Mb of sequence, two scans per chunk size, three
  chunk sizes.
- Empty or unknown chromosomes, and a hit exactly on a window boundary, are
  covered by the same comparison because the fixture names one.
