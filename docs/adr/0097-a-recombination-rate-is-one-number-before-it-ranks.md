# ADR 0097 — A recombination rate is one number before it ranks

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0094 (a recipe amount is judged before the arithmetic),
  ADR 0087 (a frequency is a proportion before it ranks)

## Context

`marker_pareto()` converts a physical distance to a linkage risk through
Haldane's map function, `(1 - exp(-2d)) / 2` with `d = bp * recombination`.
`recombination` (Morgans per bp) reached that product unjudged.  Only the
derived column was guarded: `pareto_validate()` refuses a `linkage_risk`
outside `[0, 1]`, but by then the caller sees an internal column name.

Measured on the tree before this decision, on a solved object with two
candidates at 1000 and 101000 bp, `anchor = 1000L`:

| `recombination` | result |
|---|---|
| `1e-8` (default) | risks `0` and `0.000999` |
| `NA` | abort `` `linkage_risk` must be a finite number on every candidate. `` |
| `Inf` | the anchor row is `NaN` (`0 * Inf`), same misleading abort |
| `-1e-8` | abort `` `linkage_risk` must lie in [0, 1]. `` |
| `c(1e-8, 1e-7)` | risks `0` and `0.009901`: the pair is multiplied row-wise, so one candidate is ranked under a rate ten times the other |
| `"1e-8"` | base R `non-numeric argument to binary operator` |
| `0` | risks `0` and `0`: a legal no-recombination model |

A rate that a row silently changes is the same failure ZV116 found on a
frequency column: the front and its recommended point are computed from a
number the caller never named.

## Decision

1. `recombination` is judged at the public entry with
   `check_amount(recombination, "recombination", allow_zero = TRUE)`: one
   finite, non-negative number.  The judged value is the one used.
2. Zero stays legal: "no recombination" is a model a caller can ask for, and
   the risk then collapses to 0 for every candidate.
3. The existing `pareto_validate()` guard stays: it still protects an explicit
   `linkage_risk` column and a bad `cost`/`quality`.

## Rejected alternatives

- Checking the derived `linkage_risk` only: it names a column the caller did
  not pass and cannot explain which rate was wrong.
- Treating a vector rate as one rate per candidate: the distance already
  supplies the per-candidate axis; two rates would make the ranking
  incomparable, and no documented call asks for it.
- Requiring a positive rate: zero is the no-linkage model, not a malformed
  number.

## Consequences

A malformed, vector or non-finite rate stops `marker_pareto()` before Haldane's
conversion, and the refusal names `recombination`.  The default and a legal
zero keep the risks they had; `linkage_risk` overrides are unchanged.

## Verification

`Rscript dev/test.R '^pareto$'` — 36 pass / 0 fail.  The new test refuses `NA`,
`Inf`, `-1e-8`, a pair, `"1e-8"` and `TRUE` by argument name, keeps
`recombination = 0` at risks `c(0, 0)`, and checks the far candidate against
`(1 - exp(-2 * 1e5 * 1e-8)) / 2`.  The pre-fix table above is reproduced by
`/tmp/opencode/repro-pareto.R`; every row now returns `recombination` or the
same risk as before.
