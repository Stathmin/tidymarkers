# 0170 — A writer with no records writes no record

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (eighth), ZV231
- Builds on: ADR 0018 (one admission rule for a VCF record), ADR 0028 (a written
  record reads back), ADR 0136, ADR 0140, ADR 0141, ADR 0152 and ADR 0153 (an
  empty answer keeps its documented columns)

## Context

The empty-schema family has so far been read on the reader side: a call with no
rows still answers the columns its populated call answers, and
`dev/check-empty-schema.R` refuses a bare `tibble::tibble()`. The writer side
had the same shape and no member.

`write_variants_vcf()` builds one tab-separated record per row with a single
`paste()` call over the row's columns. `paste()` treats a zero-length argument
as empty text rather than as empty output, so a table with no rows still
produced one record whose every field was the empty spacer:

```r
v <- tibble::tibble(chrom = "Chr1", pos = integer(), ref = character(), alt = character())
write_variants_vcf(v, f)          # ok, 139 bytes
readLines(f)
#> [1] "##fileformat=VCFv4.2"
#> [2] "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth\">"
#> [3] "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
#> [4] "\t\t.\t\t\t.\t.\t"
read_variants_vcf(f)
#> Error: VCF record 1 has no chromosome name.
```

The writer therefore produced a file its own reader refuses, and the refusal
reads as a broken record rather than an empty file. A caller that writes a
per-scope variant file before any variant is called — the ordinary "run the
pipeline on a sample with no hit" path — gets a file it cannot read back. The
writer's own contract, stated in `write_variants_vcf()`, is "a VCF written here
must read back with `read_variants_vcf()`".

## Decision

A zero-row table is written as a header and nothing else, and the file reads
back as the empty answer.

- `write_variants_vcf()` builds its records only when the table has rows:
  `records <- if (nrow(x)) paste(...) else character(0)`. A header-only VCF is
  then three lines, and `read_variants_vcf()` answers 0 × 4
  (`chrom`, `pos`, `ref`, `alt`) on it.
- The zero-row path is judged by the same admission rules as before; those
  reject rows, and there are none, so nothing else changes.
- The rule is the writer's version of ADR 0136/0140/0141/0152/0153: no records
  in, no record out. The reader already met it; the writer now does too.

## Consequences

- A per-scope or per-sample variant file written before any variant is called
  reads back as an empty table instead of aborting with "no chromosome name".
- The writer's stated round-trip contract holds on the empty input as well as
  on a populated one; `tests/testthat/test-io.R` asserts the three-line file,
  the absence of a blank record, and the 0 × 4 read-back (with and without a
  zero-length `depth` column). `read_variant_depth()` answers its documented
  0 × 7 on the same file; `read_variant_genotypes()` still refuses it, but for
  its own stated reason — a header with no sample columns has no genotype to
  read — not for a blank record.
- No other writer is covered by this decision. `write_marker_results()` and
  `export_primers()` write through `readr`, which writes a header for an empty
  table already; the `paste()`-built line writer was the one shape that
  failed.

## What this does not decide

- It does not make `dev/check-empty-schema.R` scan writers. That gate looks for
  a bare `tibble::tibble()` in a function body; a blank line built by
  `paste()` is a different mechanism and a textual scan for it would name every
  `paste()` call. The reader/writer round-trip test is the check for this
  member.
- It does not choose what an empty VCF should contain beyond the format line,
  the `INFO` line for `DP`, and the `#CHROM` header. Those are the three lines
  the populated writer already emits, so the empty file is a prefix of the
  populated one.
