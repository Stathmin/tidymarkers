# 0153. A screen that keeps no row still answers its columns

- Status: accepted (amended)
- Date: 2026-11-29
- Found by: night shift, ZV204 and ZV205
- Builds on: ADR 0136 (a file with no records still has its columns), ADR 0140
  (a scan with no hit still has its columns), ADR 0141 (a pool with no primer
  still has the columns of a pool), ADR 0152 (an empty dropout table keeps its
  documented columns)

## Context

Two exported scanners document a fixed set of columns and return a populated
table when they find something, but answer `tibble::tibble()` — 0 rows and
**0 columns** — when the scan keeps nothing.

`screen_snp_targets()` (`R/marker_screen.R`) documents `id`, `chrom`, `pos`,
`ref`, `alt`, `class`, `n_tried`, `n_ok`, `score`, `verdict`, `reasons`, "one
row per target SNP". It returns `tibble()` when the per-SNP loop bounds no
rows, which is a table with no single-base substitutions (or no rows at all):

```r
variants <- tibble::tibble(chrom = "Chr1", pos = 300L, ref = "A", alt = "AA")
screen_snp_targets(variants, genome)
#> # A tibble: 0 x 0
```

`find_dcaps_enzymes()` (`R/marker_caps.R`) documents the candidate columns and
has two empty paths: an allele that is not a single-base substitution (after
its "single-base substitutions only" message) and a scan where no enzyme is
one mismatch short of its site. Both return `tibble()`.

Measured on `b57d8428`:

| call | answer | documented columns |
| --- | --- | --- |
| `screen_snp_targets(indel_only, genome)` | 0 × 0 | 11 |
| `screen_snp_targets(variants[0, ], genome)` | 0 × 0 | 11 |
| `find_dcaps_enzymes(genome, indel_snp)` | 0 × 0, after a message | 10 (`isoforms` makes 11 on a hit) |
| `find_dcaps_enzymes(genome, no_candidate_snp)` | 0 × 0 | 10 (`isoforms` makes 11 on a hit) |

`nrow()` hides this, and so does `print()`. What does not hide it is any read
of a column: `screen$verdict` is `NULL` with a warning, and
`dplyr::filter(screen, .data$verdict == "promising")` fails with
`Column 'verdict' not found in '.data'`. Binding screens of several genes, or
binding a screen with its plot's data, then fails on the schema rather than on
the question. This is the same asymmetry ADR 0140 recorded for a hit table and
ADR 0152 recorded for `$allele_dropout`.

The "empty" answer is legitimate in all four rows: an indel is not a screen
target, a table can hold no target, and a scan can find no site. The defect is
only the shape.

## Decision

Each function restates the schema it already returns on a hit when its scan
keeps no row:

```r
# R/marker_screen.R
screen_targets_empty <- function() {
  tibble::tibble(
    id = character(), chrom = character(), pos = integer(), ref = character(),
    alt = character(), class = character(), n_tried = integer(),
    n_ok = integer(), score = character(), verdict = character(),
    reasons = character()
  )
}
```

```r
# R/marker_caps.R
dcaps_enzymes_empty <- function() {
  tibble::tibble(
    enzyme = character(), allele = character(), site_start = integer(),
    site_len = integer(), mm_offset = integer(), fix_base = character(),
    fragments_ref = list(), fragments_alt = list(), gap = integer(),
    resolvable = logical(), isoforms = character()
  )
}
```

The types are the ones a populated call returns, measured on the same build
(`vapply(x, class, ...)`); no column is added or reordered by this decision.
The `find_dcaps_enzymes()` documentation gains the `isoforms` column it already
returns on a hit, so the empty and populated tables have one schema.

## Consequences

- Both functions answer their documented columns with 0 rows on every empty
  path; `$verdict`, `$resolvable` and `dplyr::filter()` read `character(0)` /
  `logical(0)` / a 0-row table instead of `NULL` or a missing-column error.
- A populated scan is unchanged: the helpers are reached only where the
  result had no rows, so no verdict, gap or order changes.
- The refusal branches are untouched: `find_dcaps_enzymes()` still prints the
  "single-base substitutions only" message before the empty table, and
  `screen_snp_targets()` still refuses a bad `pos`/`chrom`/`strand` by name.
- This rule is gated as a class by `dev/check-empty-schema.R`: a top-level
  function in `R/` whose body answers a bare `tibble::tibble()` must be
  registered in `dev/empty-schema.yml` with a reason (the nested empties, the
  documented "or an empty tibble" and the accumulators a caller guards with
  `nrow()`). Each new instance now has to state why 0x0 is the right shape, or
  restate its schema.

## Amendment (2026-11-29)

After the fix landed, the same family had been named six times (0136, 0140,
0141, 0152, 0153 and ZV203) without a mechanism that notices a new member. The
night shift added `dev/check-empty-schema.R` and step 2b3e of `dev/check.R`:
the scan is textual over top-level function blocks, the roster is
`dev/empty-schema.yml`, and the check fails on an undeclared 0x0 answer, a
stale entry or a missing reason. The five sites that still answer 0x0 are
registered there; `screen_snp_targets()` and `find_dcaps_enzymes()` no longer
have one.
