# 0112 — The record's chromosome is compared, not only its base

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0110](0110-a-dossier-position-is-whole-before-it-is-compared.md)
  (the same record is judged before its position is cast)

## Context

A `gwas-locus-dossier-v1` document states the locus twice: in `locus` and in
`associations[[1]]`. `locus_dossier_locus()` already refused a disagreement
about `bp`, because the two statements about the position were compared after
the whole-number check. It did not compare `chrom`.

Only `locus$chrom` reaches the genome lookup; `assoc$chrom` was never read.
A dossier whose locus names chromosome 6 and whose association names
chromosome 19 therefore designed at chromosome 6 with the association's
`ref`/`alt` alleles — a window on one chromosome validated against a variant
recorded on another, with no message.

The `bp` check exists because the record is allowed to repeat the locus; the
chromosome is the other half of the address and was left out of the same rule.

## Decision

The reader compares the two chromosomes after a spelling normalisation that
removes a leading `Chr` (case-insensitive) and surrounding whitespace: `6`,
`chr6` and `Chr6` are one name, everything else must match exactly. The
normalisation is the minimum that keeps a legitimate spelling difference
acceptable; it does not map aliases (`Gm06`, `19`), because the crate reads
sequence names from the genome it is given, and a name that does not resolve
there would fail at the lookup anyway.

A present association chromosome that disagrees is refused with both
recorded values; an absent one (`NULL`) stays legal, as with `bp`: the
record did not repeat the field.

## Consequences

- A dossier that points at two chromosomes is refused before any genome
  lookup; it can no longer design at one address with another's alleles.
- `Chr6`/`6` does not become a false refusal.
- No shipped fixture changes: both soybean dossiers name chromosome 6 and 19
  consistently in `locus` and `associations[[1]]`.
- Limit: `trait` and `index_snp` are also repeated by the contract and are not
  compared; neither reaches the genome lookup, so a disagreement there
  mislabels the record but cannot move the design. The next field that feeds
  the lookup is the one to compare.
