# ADR 0134 — A value that was not given is refused, not written as `NA`

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0125 (a value outside the allowed set is refused),
  ADR 0123 (a target that names no allele is refused),
  ADR 0127 (a registered scheme is resolved in the registry)

## Context

`write_marker_results()`, `export_primers()` and `marker_primer_table()`
(`R/marker_plots_output.R`) build the output base name — and the `assay` label
in the primer table — by interpolating a record:

```r
base <- safe_name_part(glue::glue("marker_{gene$symbol}_{assay$snp$chrom}_{assay$snp$pos}"))
nm <- glue::glue("{gene$symbol}_{assay$snp$chrom}_{assay$snp$pos}_{assay$snp$ref}to{assay$snp$alt}")
```

`glue()` renders a missing value as the literal text `NA`, and a `NULL` or an
empty string as nothing at all. Measured on the current tree (probe in the
night-shift log):

| record field      | rendered name part |
| ----------------- | ------------------ |
| `symbol = NA`     | `marker_NA_Chr1_100` |
| `symbol = ""`     | `marker__Chr1_200` |
| `symbol = NULL`   | `marker__1_2` |
| `chrom = NA`      | `marker_G_NA_1` |

`safe_name_part()` sanitises path-like text, but it runs *after* the
interpolation: by then the field is a non-empty string, so the guard cannot see
that a name was never given.

The same interpolation carries the oligo sequence: `marker_primer_table()` builds
the order sheet rows with

```r
sequence = paste0(.data$tail, .data$seq_no_tail)
length   = nchar(.data$sequence)
```

so a missing `as_alt` (a design that had no alt-specific primer) is written as
the literal sequence `NA` and reported as two bases long. That row is what
`export_primers()` writes into the IDT and LGC order files: an oligo called `NA`
would be ordered.

The consequence is not cosmetic. Two designs whose symbol is unknown render the
same base name, so the second `export_primers()` call silently overwrites the
first one's `_idt.csv`, `_lgc.csv` and `_tidy.csv` — an order sheet for one
assay is replaced by another, and the only trace is a file that no longer
matches its design. The `assay` column of the primer table carries the same
`NA` text, so the two assays cannot be told apart even inside one table.

## Decision

A record field written into an output is checked before it is interpolated.

- `given_field(x, what)` (`R/marker_plots_output.R`) accepts exactly one
  non-missing, non-blank value and returns it as a string. Anything else aborts
  through `abort_msg()` with a message that names the field
  (`` `gene$symbol` must be a non-empty scalar ``), so the caller learns which
  argument is unnamed rather than which file was written.
- The two writers and the primer table build their name from `given_field()`
  parts instead of interpolating the record directly. `safe_name_part()` still
  sanitises the joined name, so a path-like symbol stays inside `dir`.
- The oligo sequences in the order table pass the same check, so a missing
  `as_ref`/`as_alt`/`com` aborts instead of becoming the sequence `NA`.
- The checked set is the identity of the output: `gene$symbol`,
  `assay$snp$chrom`, `assay$snp$pos` for a file base; `assay$snp$ref` and
  `assay$snp$alt` additionally for the assay label; `as_ref`, `as_alt` and `com`
  for the ordered oligos.

The rule is about *presence*, not spelling: a symbol is not judged for its
characters here (that is `safe_name_part()`'s job), only for whether it was
given at all.

## Consequences

- An unnamed gene or an unplaced variant aborts before any file is created;
  there is no `marker_NA_*.csv` and no silent overwrite between two unnamed
  designs.
- A fully named record produces the same base name and the same `assay` label
  as before, byte for byte, so existing outputs and tests are unchanged.
- `marker_primer_table()` now also refuses an unnamed record; it used to return
  rows whose `assay` column read `NA_...` (or `..._NAto...`), which made two
  different assays look like one.
- A design with a missing oligo now refuses to produce an order sheet; it used
  to write a row whose `sequence` was the text `NA` and whose `length` was 2.
- This is the same family as ADR 0123/0125/0127: a value that was not given is
  not substituted by a plausible-looking default; the caller is told.
