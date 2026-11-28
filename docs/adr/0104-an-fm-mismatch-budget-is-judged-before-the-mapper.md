# 0104 — An FM mismatch budget is judged before the mapper

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0047](0047-a-search-radius-is-a-whole-number-before-the-cast.md)
  (a search radius is a whole number before the cast), [ADR 0042](0042-a-threshold-is-a-count-not-a-number-to-truncate.md)
  (a threshold is a count, not a number to truncate)

## Context

`specificity_fm()` is the FM-index sibling of `specificity_bowtie()`: both take
a named primer set, an index and a `max_mismatches` budget and count genome
hits. The bowtie path judges the budget at entry (ADR 0047, `check_scan_radius()`,
cap `3`). The FM path passed the caller's value straight into
`Rsubread::align(maxMismatches = ...)`, a C call that names no R argument:

```r
specificity_fm(primers, idx, max_mismatches = c(0L, 2L))
#> recycled per primer inside C
specificity_fm(primers, idx, max_mismatches = NA)
#> Rsubread error with no argument name
specificity_fm(primers, idx, max_mismatches = "3")
#> accepted through coercion
```

`c(0L, 2L)` is the silent case: the first primer is scanned with no mismatch
budget and the second with two, so the per-primer `hits` column is not one
comparison. A vector or `NULL` in the other specificity paths already refuses
with the argument name (ADR 0047); this path was the last one that did not.

The `genome_index_scan()` dispatcher compares the caller's value against the
engine caps with `>` before dispatch and then reaches one of the three leaf
paths, each of which now judges the budget itself. The comparison on the raw
value is therefore not the trust boundary; the leaf is.

## Decision

`specificity_fm()` judges `max_mismatches` with
`check_scan_radius(max_mismatches, "max_mismatches")` immediately after
`nthreads` and before `check_installed()`, so the refusal does not need
Rsubread or an index. The budget is one non-negative whole number, expressed in
the engine's own units.

No upper cap is imposed in the R layer. The bowtie path caps at `3` because
`bowtie` itself declares that limit; `Rsubread::align()` states its own limit
in terms of the read length, and duplicating it here would refuse a budget the
mapper accepts (and would drift if the engine changes). The mapper's error is
the authority for values that are whole but too large.

## Rejected alternatives

- **Cap at `3` to mirror bowtie.** The two engines have different limits; a
  whole number they disagree about should be decided by the engine actually
  used, not by the other one's constant.
- **Judge inside the dispatcher only.** The dispatcher is internal and a
  leaf's contract must hold when the leaf is called directly, which the
  package's own tests and examples do.
- **`as.integer()` at the boundary.** That is exactly the defect ADR 0042 and
  ADR 0047 removed: `2.5` becomes a 2-mismatch scan the caller did not ask for.

## Consequences

- `NA`, a vector, `"3"`, `-1`, `2.5` and `Inf` refuse before any index is
  read or any alignment is launched; the message names `max_mismatches`.
- The guard costs one call per scan, negligible against a mapper that takes
  tens of seconds.
- `max_mismatches = 3` and any other non-negative whole number behave as
  before.

## Verification

`Rscript dev/test.R '^fm$'` — `pass 11 / fail 0 / error 0 / warn 0 / skip 4`
(log `dev/logs/test-filter-fm-20261128-202252.log`). The new test drives the
refusals without Rsubread installed, which proves the guard runs before
`check_installed()`.
