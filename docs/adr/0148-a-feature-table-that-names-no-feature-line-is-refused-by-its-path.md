# 0148. A feature table that names no feature line is refused by its path

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV199
- Builds on: ADR 0137 (a file that names no record is refused), ADR 0145 (a
  record reader judges the file before the parser does)

## Context

`marker_features()` reads an NCBI feature table or a GFF3.  It peeked at the
first 60 lines to choose the format, then handed the file to
`utils::read.delim()`; nothing judged whether the file held a feature line at
all.  Measured on `a8dc9961`:

| input | message |
| --- | --- |
| 0-byte `.gff3` | `Error in (function (file = "", n = NULL, ...) : no lines available in input` |
| `##gff-version 3` only | `no lines available in input` |
| whitespace only | `` `path` is neither an NCBI feature table nor a 9-column GFF3. `` |
| 3-column GFF line | `` `path` is neither an NCBI feature table nor a 9-column GFF3. `` |

The first two come from base R and name neither the file nor the reason.  The
last two name the argument `path` but not the file, so a caller reading a
directory of GFFs cannot tell which one failed.  ADR 0137 already settled the
rule for the FASTA, GenBank and VCF readers: a file that names no record is
refused by its path, while a file that names its format and holds no record
keeps its columns.  A GFF3 is the second shape once `##gff-version` is present:
the format is named, so a 0-row answer is a real answer.  Without that line, the
file names nothing and is refused.

## Decision

`marker_features()` judges the file before `read.delim()`:

- a file with no line that is neither blank nor a comment and no
  `##gff-version` line is refused by its path:
  `` `…/genes.gff3` names no feature line; a file with no record is refused.``
- a file that declares `##gff-version` and holds no feature line returns the
  documented six-column tibble with 0 rows, the same answer a `#CHROM`-bearing
  VCF with no variant line gives (ADR 0021) and a `LOCUS`-bearing GenBank with
  no feature gives (ADR 0137).
- a file that does have a feature line but not nine columns is refused by its
  path: `` `…/genes.gff3` is neither an NCBI feature table nor a 9-column GFF3.``

The record-line scan reads one line at a time and stops at the first record, so
a header block longer than the 60-line format peek is still found, and the file
is not loaded twice.

## Consequences

- An empty or comment-only GFF3 aborts with the path and the reason instead of a
  base-R message.
- A declared GFF3 with no feature no longer breaks a per-chromosome loop: it
  answers 0 rows with the columns, as its GenBank and VCF siblings do.
- Both refusals name the file, so a batch reader can tell which input failed.
- No file that read before changes meaning: the new branches only cover files
  that either produced a base-R error or were already refused.
