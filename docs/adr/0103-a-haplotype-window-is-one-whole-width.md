# ADR 0103 — A haplotype window is a positive whole width before the signature

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0088 (a window is judged before the filter), ADR 0092 (a scan
  radius is a whole number), ZV136

## Context

`haplotype_groups()` is the exported way to ask which haplotypes are the same
primer template: it signs each haplotype by its own variants within `window` bp
on either side of the target.  `haplotype_cover()` uses the same grouping to
decide how many ALT primers cover the population.  The half-width was used raw
in `snp$pos - window` / `snp$pos + window`, so anything but one positive whole
number produced a plausible table.

Measured on the tree before this decision, on a table with H1 carrying a
variant 10 bp before the target and H2/H3 carrying one 10 bp after it:

| call | result |
|---|---|
| `haplotype_groups(h, snp, window = NA)` | every group is `NA:NA:NA`, so H1 and H2/H3 share one template |
| `window = c(5L, 10L)` | the vector is recycled per table row; both groups came out `""` |
| `window = "5"` | base R `non-numeric argument to binary operator`, naming no argument |
| `window = 0L`, `-5L` | `""` for every haplotype: no flanking base can be signed |
| `window = 5.5` | accepted; the bounds are fractional and the 10 bp variant falls outside |

The `NA` row is the dangerous one: `h$pos >= NA` selects `NA` rows, and
`paste()` turns them into the string `"NA:NA:NA"`, which is a *shared* signature
rather than a missing one.  `haplotype_cover()` then reports that one design
covers templates that differ.

## Decision

1. `window` is one positive whole number.  `NULL` keeps its documented meaning
   — the longest KASP AS primer (`max(KASP_AS_LENGTHS)`) — and is resolved
   before the check, so the default and an explicit equal value stay identical.
2. The predicate is the existing `check_scan_radius(window, "window", min = 1L)`;
   no new helper.  A fractional half-width would move the footprint silently,
   and `NA`/`Inf`/a vector have no footprint at all.
3. The check lives in `haplotype_groups()`.  `haplotype_cover()` calls it before
   any `design()` callback, so the public cover path refuses too; a second guard
   there would judge the same value twice.
4. Zero is refused.  A half-width of 0 leaves only the target base, which the
   signature already excludes (every ALT haplotype carries it), so every
   haplotype would share one signature and the cover would claim full coverage
   from one design.  That is a wrong answer, not a degenerate request.

## Rejected alternatives

- Read `0` as "no flank": it is indistinguishable from "these templates are
  identical", which is the one claim the function exists to make.
- Judge only in `haplotype_cover()`: `haplotype_groups()` is exported and was
  wrong on its own; the cover path would keep a second entrance.
- Coerce with `as.integer()`: `5.5` would become a 5 bp footprint without a word
  (ADR 0045, the same rule the rest of the package follows).

## Consequences

A malformed half-width stops the grouping before the signature, with the
argument's name; the default and every legal width return the same groups as
before.  `haplotype_cover()`, `design_lax_marker()` and the panel paths that
reach the grouping inherit the refusal without their own copy of the check.

## Verification

`Rscript dev/test.R '^haplotypes$'` — the new block refuses `NA`, a pair, `"5"`,
`-5`, `0`, `5.5` and `Inf` in both `haplotype_groups()` and `haplotype_cover()`
with `` `window` `` in the message, and keeps H2/H3 grouped apart from H1 at a
12 bp half-width and at the default; the file is 67 pass / 0 fail.
`dev/check.R --quick --no-render` is the narrow gate.
