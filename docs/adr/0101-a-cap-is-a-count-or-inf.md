# ADR 0101: A cap is a count or the explicit `Inf`, not a missing value

- Status: accepted
- Date: 2026-11-28
- Related: ADR 0044 (one rule for a count), ADR 0045 (a position is judged
  before the cast), ADR 0086 (a proportion is judged by its value), ZV131

## Context

`assemble_kasp_assay()` judges `pair_screen`, the GC/Tm windows and both Tm
targets at entry, but four knobs reached the design unjudged: `clean_3p` (the
AS 3' window in nt), `max_footprint_variants` (a hard cap on other variants
under the AS primer), `min_disc` (the discrimination floor) and
`specificity_candidates` (how many leading placements to genome-screen).
Measured on the `snp_fixture()` genome before the fix:

| input | result |
|---|---|
| defaults | assay returned |
| `max_footprint_variants = NA` | assay returned: `is.finite(NA)` is `FALSE`, so the hard cap silently disappeared |
| `max_footprint_variants = -1` | doomed, "No AS primer survived the footprint cap (max_footprint_variants = -1)" |
| `max_footprint_variants = 2.5` | doomed at the cap, but `n_var <= 2.5` is a cap of 2 |
| `max_footprint_variants = c(0L, 5L)` | base R: "the condition has length > 1" |
| `clean_3p = NA` | assay returned with `n_3p = 0` for every candidate: a missing window read as an empty one |
| `clean_3p = -1`, `clean_3p = 5.5` | assay returned; a fractional window is truncated inside `IRanges` |
| `min_disc = NA` | doomed, "No AS primer survived even the relaxed constraints" — names no argument |
| `min_disc = -1` | assay returned with the discrimination gate always passing |
| `min_disc = 2` | doomed at the gate, not refused as a proportion |
| `max_footprint_variants = "2"` | dplyr: "non-numeric argument to binary operator" |

Two rows are the defect this family keeps finding. `NA` is not `Inf`: the
default `Inf` means "only penalise", but `NA` means "unknown", and it disabled a
hard safety constraint without a message. A fractional `clean_3p` and a
fractional cap were also silently different numbers than the caller named.

`Inf` itself is the documented "no cap" and must stay legal, so this is the one
count in the package that is not required to be a whole number.

## Decision

`assemble_kasp_assay()` judges all four at entry, before the template read and
before the tool check:

- `clean_3p` and `specificity_candidates` — `check_scan_radius(x, arg, min = 0L)`,
  the same predicate `pick_target_snp()` already uses for its
  `specificity_candidates`;
- `min_disc` — `check_proportion(x, "min_disc")`, which accepts a castable
  spelling (ADR 0086) and refuses `NA`, an out-of-range value and a vector;
- `max_footprint_variants` — the new `check_count_cap()`: a non-negative whole
  number, or exactly `Inf`. `NA`, `-Inf`, a vector and a spelling are refused by
  name.

## Rejected alternatives

- **Treat `NA` as `Inf`.**  A missing cap would keep meaning "no cap", which is
  exactly the silent safety loss measured above.
- **Forbid `Inf` and change the default.**  The default is documented as "only
  penalise", and every existing call that relies on it would break.
- **Let `dplyr` judge the vector.**  It does, with "the condition has length >
  1", naming no argument, and only after the template has been read.
- **Judge only `max_footprint_variants`.**  The other three produced the same
  class of silent wrong answer on the same entry, and they share the guard
  helpers, so the fix is one block.

## Consequences

- `max_footprint_variants = NA` no longer disables the cap; it fails with
  "`max_footprint_variants` must be one non-negative whole number or `Inf`".
- `clean_3p = NA`, a negative or fractional window, and a non-count
  `specificity_candidates` fail by name before any design work.
- `min_disc` outside `[0, 1]`, `NA`, a logical or a vector fails by name.
- Default calls are unchanged: `clean_3p = 5L`, `max_footprint_variants = Inf`,
  `min_disc = 0.5`, `specificity_candidates = 10L` still design the same assay.

## Verification

`Rscript dev/test.R '^selection$'` — 291 pass / 0 fail.  The new block refuses
each bad value with its argument named, and `max_footprint_variants = Inf`
still returns the assay.
