# ADR 0137 — A file that names no record is refused, not read as empty

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0016 (one allele admission rule for every VCF reader),
  ADR 0021 (one path and one header rule for three VCF readers), ADR 0022 (a
  base outside the alphabet is refused by every reader), ADR 0136 (a file with
  no records still has its columns)

## Context

Three readers answered a 0-byte file with a valid empty result:

| reader | 0-byte file today |
| --- | --- |
| `read_genbank()` | 0 rows, the nine documented columns |
| `read_transcripts()` | 0-length `DNAStringSet` |
| `read_genome_fasta()` | 0-length `DNAStringSet` |

Measured on the tree at `7b74683d`, `read_genbank()` on an empty `.gbk` returns a
0-row tibble and writes no cache; `read_transcripts()` and `read_genome_fasta()`
on an empty `.fa` return a 0-sequence set.

That answer is indistinguishable from "this genome has no features" or "this
transcript set is empty", which is what a caller sees several steps later: a
design run that finds no gene, a specificity scan with nothing to scan. The
cause upstream is usually a truncated download or a wrong path that happened to
name a real but empty file. The failure is silent at the only place that could
name it — the reader, which is holding the path.

The sibling readers already refuse the same shape of input by name: a VCF with
no `#CHROM` line is `"has no '#CHROM' header line"` (ADR 0021), and a base
outside the alphabet is refused rather than dropped (ADR 0022), because a
silently shorter answer is worse than an error. An empty file is that family's
last member: there is no record header, so nothing in it says what format it is.

The distinction that must survive: a GenBank **record** with no feature is a
record. `LOCUS ... / FEATURES / //` is a legal file that answers 0 rows, and
that stays.

## Decision

A file that names no record is refused by name, not read as an empty result.

- `parse_genbank_file()` aborts with `"{path} has no 'LOCUS' line; a file with
  no record is refused."` before it reads a feature block, so no `.gbidx` cache
  is written for a file that was never a GenBank file.
- `read_fasta_strict()` — the one function `read_transcripts()`,
  `read_genome_fasta()` and the cached-genome reader share — aborts with
  `"FASTA {path} names no sequence; a file with no record is refused."` when the
  parsed set has no record. The alphabet refusal it already made is unchanged.
- A `LOCUS`-bearing GenBank with no features and a FASTA with records that a
  `chrom_map`/`seqids` filter removes are **not** affected: the refusal is about
  the file naming nothing, not about the answer being narrow.

## Consequences

- A truncated or misdirected path fails at the reader, with the path in the
  message, instead of as an empty design later.
- Callers that read a legitimately empty file must now write a record header
  (a `LOCUS` line, a `>` header) or expect the error; none in the package or the
  test suite does.
- The feature index keeps its rule that a cache is written only after a
  successful parse: an empty file leaves no `.gbidx` behind.
- Test: `tests/testthat/test-io.R`, "a file that names no record is refused, not
  read as empty" — both 0-byte paths and the `LOCUS`-only record that still
  answers 0 rows.
