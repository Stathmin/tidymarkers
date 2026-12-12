# ADR 0230 — A system searches every declared range and every chromosome it names

- Status: accepted
- Date: 2026-12-12
- Builds on: ADR 0225 (the public API is the plan grammar), ADR 0228
  (discrimination is a contrast over an avoid set), ADR 0229 (a marker system
  is one entry over alleles, chemistries, context and traps)
- Related: `design_system()`, `marker_plan(region =)`, `region_targets()`,
  `marker_solve()`, `marker_context()`, `normalise_region()`

## Context

ADR 0229's first implementation read one locus as one `chrom` and one `pos`:

- `normalise_system_alleles()` refused a table whose rows did not all share one
  chromosome and one position;
- `design_system()` built every target from the reference row's `ref` base;
- `normalise_region()` accepted one interval only;
- `region_targets()` took every row of the variant table and could therefore
  hand `check_target_loci()` a `ref == alt` row, which is the reference allele
  and not a variant;
- the region was dropped when the system built its solve plan.

The wheat case makes each defect concrete. Rht-B1a/B1b/B1e/B1p are four sites in
one gene body on chr4B, and a homoeolog set is one decision over 4A/4B/4D. A
system that refuses a second chromosome cannot answer the question it exists
for, and a region that expands to a reference-allele row aborts before any
design.

## Decision

### 1. One row, one site

`normalise_system_alleles()` requires `allele`, `chrom`, `pos`, `ref` and `alt`
on every row and permits several chromosomes and several positions. There is
no shared locus coordinate: a row's own `chrom/pos/ref/alt` is its target.
Exactly one row has `role = "ref"`; `role` is `ref`, `alt` or `avoid`, and
`alt == ref` is the default spelling of `ref`. An `avoid` row joins the off
set and is not a target; `alt` rows are the targets.

`design_system()` builds one biallelic target per `alt` row, using that row's
`ref` and `alt`, and passes the whole multi-chromosome table to
`marker_solve()`. Two allele names that resolve to the same
`chrom/pos/ref/alt` are refused by name: one of them has no site of its own.

### 2. A region is a set of intervals

`normalise_region()` accepts a `GRanges` of any length and a data frame with
any number of `chrom/start/end` rows. `region_targets()` keeps the variants
inside any interval, skips every `ref == alt` row (the reference allele), and
refuses an empty result with class `marker_region_empty` and the ranges in the
message. `marker_solve()` binds the region targets to the explicit targets and
deduplicates by target key, so an allele at a region site keeps its allele
label.

`design_system()` carries `context$region` into every solve plan. The allele
sites are then a subset of the region's candidates, not the only targets: the
extra candidates are designed and reported in `region_results`, so the search
cannot silently stop at the four rows the caller happened to name.

### 3. The context is the plan chain

`design_system()` refuses a context that already carries `targets` (it sets
that layer) and inherits every other layer the caller wrote: `region`,
`variants`, `haplotypes`, `depth`, `avoid`, `schemes`, `task`, `traps` and
`trap_policy`. Explicit arguments still win. This lets a caller write one plan
with the `+` grammar and hand it to the system, instead of restating the
genome, the region and the traps in a second call.

### 4. The avoid set is per target and per chromosome

The objective applies a variant to the target's own template, so only rows on
the target's chromosome have an offset there. `design_system()` passes those
rows (minus the target itself) and records rows on another chromosome in
`avoid_skipped`: they were not screened by the objective, and the allele matrix
and the traps are what speak about them. A requested chemistry whose objective
cannot read the avoid set is recorded in `avoid_unread` and skipped (its cause
is `avoid_unread_cause()`), instead of aborting a multi-chemistry system or
dropping the set silently.

### 5. The allele matrix uses the template-matched arm

The shipped KASP AS primers carry a deliberate stabilising mismatch, so an
exact virtual PCR of the shipped primer finds no product at all. The matrix
rebuilds the template-matched AS primer with `make_as_primer()` on each
allele's own window, writes the shared arm's one allele base (the reference
base for REF, that arm's alt for each ALT), and scans each arm against each
allele. The result is the diagonal the ADR 0229 reconciliation describes: the
REF arm products on the reference allele, each ALT arm on its own.

## Consequences

- A homoeolog table (4A/4B/4D) and a multi-site allele table are one call, not
  a loop the caller writes. The allele matrix and `uncovered` no longer assume
  that every allele shares the anchor's window.
- A region may name many chromosomes. An empty region is a named refusal, not
  a zero-row sweep.
- `design_system()` still returns one row per allele and one marker per
  non-reference allele; `system` gains `chrom`, `pos`, `ref` and `alt`, and the
  system gains `region_results`, `avoid_unread` and `avoid_skipped`.
- Existing single-chromosome, single-range plans are unchanged: the same
  targets, the same labels and the same verdicts.
- The cost is one genome window per distinct locus (cached per call) and one
  virtual-PCR pass per (arm, allele) pair in the matrix; the region candidates
  share the solve cache, so an allele's solve does not redesign a candidate
  another allele already solved.
