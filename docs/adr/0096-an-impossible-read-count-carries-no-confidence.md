# ADR 0096 — A read count that cannot be true carries no confidence

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0039 (a negative depth carries no confidence, not negative
  confidence), ADR 0018 (one allele and position rule for the three VCF readers)

## Context

`variant_confidence()` documents `alt_fraction` as `alt_depth / depth` and
`weight` as a number in `[0, 1]` that grows with depth.  ADR 0039 closed one
edge: a negative `DP` is floored at weight `0`.  It left the *pair* unjudged.
Three inputs still divided into a "fraction" and kept the depth weight:

| table | result before this decision |
|---|---|
| `depth = 10, alt_depth = 20, GT = "0/0"` | `alt_fraction = 2`, `weight = 0.964`, `confident = TRUE` |
| `depth = 10, alt_depth = -5, GT = "0/0"` | `alt_fraction = -0.5`, `weight = 0.964`, `confident = TRUE` |
| `depth = Inf, alt_depth = 0, GT = "0/0"` | `alt_fraction = 0`, `weight = 1`, `confident = TRUE` |
| `depth = 10, alt_depth = 20` (no GT) | `alt_fraction = 2`, `weight = 0.964`, `confident = TRUE` |

A homozygous call is never balance-penalised ("their fraction is legitimately 0
or 1"), so an impossible ALT count costs nothing: the row reads as a confident
homozygote, and `filter_targets_by_depth()` keeps the target.  An infinite
depth also satisfies `depth > 0`, so the gate passes a row with no finite
coverage.  These are not malformed *columns* (the column is numeric); they are
pairs that cannot describe a sequencing experiment.

## Decision

1. A row carries evidence only when both counts are finite and non-negative and
   `alt_depth <= depth`.  Otherwise `alt_fraction` and `weight` are `NA` and
   `confident` is `FALSE`.
2. `NA` in either count keeps its existing meaning: unknown.  `depth = 0` stays
   `NA` fraction with the weight at 0, as documented.
3. A negative `DP` keeps ADR 0039's behaviour exactly: floored depth weight `0`,
   `confident = FALSE`, no abort.  This decision does not re-open it.
4. `read_variant_depth()` keeps reporting the raw `DP`/`AD` it read; the
   judgement is in the derived weight, matching ADR 0039's split between the
   reader and the weighting.

## Rejected alternatives

- **Aborting by row number.**  ADR 0039 rejected the validator role for this
  function, and a single impossible row must not stop a whole panel: an
  unconfident row is the truthful answer and the gate already understands it.
  The family's row-numbered refusals (ZV116) judge a *ranking input* that would
  silently reorder a result; here the wrong answer is a confidence flag, which
  the same table can express.
- **Refusing a fractional `DP` (e.g. `10.5`).**  It still divides into a usable
  proportion and the depth term is a scale, not a count of wells.  Refusing it
  would be a new contract beyond this defect.
- **Clamping `alt_fraction` into `[0, 1]`.**  A clamp would invent a fraction
  from an impossible pair; `NA` records that the table said something that
  cannot be true.

## Consequences

An impossible pair no longer reads as a confident call, and the derived columns
stay inside their documented domains (`alt_fraction` in `[0, 1]` when present,
`weight` in `[0, 1]` or `NA`).  Legal rows are unchanged, including the
documented `NA`-ALT case: an absent `alt_depth` keeps the full depth weight.
A negative `DP` still weighs `0`, never `NA`.

## Verification

`Rscript dev/test.R '^depth$'` — 69 pass / 0 fail.  The new test feeds
`alt_depth = 20` of `depth = 10`, `alt_depth = -5` and `depth = Inf` (with and
without a GT) and requires `NA` fraction, `NA` weight and `confident = FALSE`;
the legal pairs `10/10`, `0/10` and an absent AD keep their weights.  The
pre-fix table above is reproduced by `/tmp/opencode/repro-depth.R`; every row
now returns `confident = FALSE` with `NA` weight.
