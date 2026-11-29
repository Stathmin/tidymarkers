# 0163 — A chunk variant is judged by the reference it names

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV221
- Builds on: ADR 0112 (a dossier is compared with its own association),
  ADR 0160 (a drawn base is read in the case it was written in)

## Context

`marker_chunk.data.frame()` calls a table of `pos`/`ref`/`alt` a "VCF-like
variants table" and takes the `reference` sequence those positions index as a
separate argument, so the same call carries two spellings of one locus. Nothing
compared them: `as_variant_table()` cast `pos`, `ref` and `alt` and returned, so
the chunk carried whatever the caller wrote.

Measured at `7414a5c0` on `reference = "ACGTTGCAACGTTGCA"`:

| row | returned chunk |
|---|---|
| `pos 3, ref "A", alt "T"` | accepted, `variants$ref` is `A`, position 3 is `G` |
| `pos 3, ref "g", alt "t"` | accepted, `variants$ref` is `g` |
| `pos 3, ref "G-T", alt "T"` | accepted, `ref` is `G-T` |

The third row is not an allele at all. The second one is the same allele in
another case, and it costs the row its weight: `chunk_weight()` overrides
`pop_freq` through `apply_maf()`, which joins a `maf` table on
`pos`/`ref`/`alt` with a literal `dplyr::left_join()`. Measured on a chunk whose
`ref` is `g` against a `maf` table that spells `G`: `pop_freq` stays `1` (the
override is silently lost). With the fix the same pair answers `0.02`.

The first row is the ADR 0112 defect one layer down: an entry that carries the
record twice compares only one of the two copies. A chunk whose `ref` the
reference does not spell at that position builds haplotypes no genome can
realise, and every downstream comparison treats the chunk's own string as
truth.

## Decision

The table boundary judges the allele against the reference it was given:

- `ref` and `alt` are folded to upper case (`toupper()`) once, so a chunk has one
  spelling of an allele for the joins and comparisons that follow — the display
  rule of ADR 0160 is about what a caller wrote, not about what a table carries;
- a row whose `ref` or `alt` is not `^[ACGTN]+$` is refused, naming the row and
  the pair (`G-T/T`);
- a row whose `ref` differs from
  `substring(reference, pos, pos + nchar(ref) - 1L)` is refused, naming the row,
  the claimed base, the position and the base the reference has there; a row that
  runs past the end of the reference has "no base" there and is refused the same
  way;
- a `maf` table's `ref`/`alt` are folded the same way before the join, because
  the join key is a base and `g` is `G`.

The check lives in `check_chunk_alleles()` (`R/marker_chunk.R`), called by
`as_variant_table()`; the fold in `apply_maf()` (`R/marker_alignment.R`).

## Why not at the caller

`marker_chunk()` is the trust boundary: it is exported, it is the only entry that
receives both the reference and the variant rows, and the chunk is the object
every later step trusts. A check in `chunk_weight()` would arrive after the
haplotypes were already built from the wrong base, and a check in the designers
would have to be repeated in each of them.

## Consequences

- `test-alignment.R`, «a chunk variant is judged by the reference it names
  (ZV221)» — contradictory `ref`, a `ref` past the end, `G-T`, and a lower-case
  pair that comes back as `G`/`T`. With the old bodies the `alignment` filter
  gives 6 failures, with the fix 0 (`FAIL 6 | PASS 62` vs `FAIL 0 | PASS 68`).
- `test-alignment.R`, «a separate-case allele still joins the MAF override
  (ZV221)» — `apply_maf()` with a lower-case `maf` row answers `pop_freq 0.02`
  where the old body answered `1`.
- No committed fixture moved: `Rscript dev/test.R "alignment|chunk|haplotype"`
  is `FAIL 0 | PASS 152` with the fix in place and only the two new tests fail
  on the old bodies; `…|scenario-j3` is `FAIL 0 | PASS 168` after.
- A chunk built from a table that agreed with its reference is byte-identical:
  the fold only rewrites a spelling that was not canonical, and the comparison
  passes.

## What this does not decide

- The haplotype-table branch (`haplotype`/`freq` columns) and
  `variants_from_haplotypes()`: their positions and alleles come from the
  alignment the reference row was taken from, so the two copies agree by
  construction; a user table that contradicts itself there is a separate
  question, and the branch has no `reference` argument to judge against.
- The VCF readers (`read_variants_vcf()`, `read_variant_depth()`,
  `read_variant_genotypes()`): they receive no reference sequence, so they
  cannot compare a `REF` with the genome. They do refuse a symbolic, absent or
  missing allele before normalisation (ADR 0018/0019).
- `alt` is never compared with the reference. A variant base is by definition
  not the reference base, and `ref == alt` is a different check (a target row
  refuses it, `R/marker_plan.R`).
