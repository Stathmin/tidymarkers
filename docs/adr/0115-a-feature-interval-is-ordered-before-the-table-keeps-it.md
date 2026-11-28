# ADR 0115 — A feature interval is ordered before the table keeps it

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0050 (a genomic interval is whole before the read),
  ADR 0071 (a region bound is a coordinate before the cast)

## Context

`read_variants_vcf()` and `normalise_region()` refuse `start > end`: an
inverted interval is a typo, not an empty answer (ADR 0050, 0070, 0071).
`marker_features()` — the third reader of a `start`/`end` pair — judged both
bounds with `bad_position()` and then kept the row:

```r
##gff-version 3
Chr4  tidymarkers  gene  2900  2801  .  +  .  ID=AT4G05320
```

returned `start = 2900L`, `end = 2801L`. Its width is `-99`, so a later
`end - start + 1L` window, a draw and a distance all read a negative interval
as a fact. The same branch serves the NCBI feature table, so both inputs
carried the defect.

## Decision

- After the whole/positive check, a row with `start > end` refuses the read
  and names the row and both coordinates.
- The check runs on the cast integers of values already judged whole, so it
  cannot be reached by a fractional or missing bound.
- `start == end` stays valid: a single-base feature is an interval of one, and
  the readers that accept a one-base region keep accepting it.

## Alternatives rejected

- **Drop the inverted rows.** A feature table is the caller's annotation; a
  dropped gene silently changes every count and distance downstream.
- **Swap the bounds.** The file disagrees with the GFF3 spec; guessing which
  number the author meant invents data.
- **Leave it to the plotting layer.** A negative width is already a wrong
  number before any plot: `marker_features()` returns it to callers that never
  draw.

## Consequences

- `marker_features()` reads an ordered interval or refuses the file by row.
- The reader's other rules (one chromosome name, whole positive bounds,
  empty-allele refusal) are unchanged.

## Verification

- `tests/testthat/test-annotate.R`: "marker_features() refuses an inverted
  feature interval" — `2900..2801` is refused with "start greater than its
  end"; the existing whole-bound and one-name tests still pass.
- `Rscript dev/test.R annotate` — 18 pass / 0 fail.
