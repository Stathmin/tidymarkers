# ADR 0135 — An unknown base in the anchor window is not a match

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0133 (a Tm gap needs every measurement),
  ADR 0128 (a character outside the Tm alphabet is refused)

## Context

`rpa_anchor_score()` (`R/marker_rpa.R`) sums the measured Firth logit weights
(`inst/extdata/rpa_mismatch_terminal.csv`, `rpa_mismatch_position.csv`) over the
mismatches inside the 4-nt 3' anchor. It built the mismatch set as

```r
mm <- idx[p[idx] != t[idx] & t[idx] %in% c("A", "C", "G", "T")]
```

The second conjunct exists to keep a template base outside the alphabet out of
`rpa_anchor_weight()`, which has no cell for a pair such as `A-N`. Its effect is
wider: a base the template does not name is **dropped from the mismatch set**,
so it is counted as a match. Measured on the tree at `a0271934`:

| primer | template | `penalty` | `mismatches` | `basis` |
| --- | --- | --- | --- | --- |
| `ACGTACGTAC` | `ACGTACGTNN` | `0` | `0` | `exact` |
| `ACGTACGTAC` | `ACGTACGTAN` | `0` | `0` | `exact` |
| `""` | `""` | `0` | `0` | `exact` |

An anchor whose template bases are not named is therefore reported as a perfect
anchor, with the word `exact` that a truly complementary site earns. This is the
family of ZV178–ZV181 and ADR 0133: a reduction drops the unknown member and the
remainder is published as the whole set.

The scope must be stated honestly: `rpa_anchor_score()` has **no production
caller** on this tree. A grep over `R/`, `inst/` and `dev/` finds only
`tests/testthat/test-rpa-anchor.R` and `test-rpa-evidence.R`; the measured scheme
ranks placements but is not yet wired into an RPA gate. That gap is ZV185 in
`ROADMAP.md`. This decision changes no verdict today; it removes a false `exact`
from the helper the gate will call.

## Decision

A base outside A/C/G/T anywhere in the anchor window makes the penalty
**unknown**, not a match.

- `rpa_anchor_score()` tests both the primer's and the template's anchor window
  with `anyNA(match(..., c("A", "C", "G", "T")))`. It uses `match()`, not
  `%in%`: on this build `%in%` against a multi-element code is element-wise
  (see `AGENTS.md`).
- On an unknown base it returns `penalty = NA_real_`,
  `mismatches = NA_integer_`, `positions = integer()` and
  `basis = "unknown base in the anchor window"`. An empty primer or template is
  the same answer: it names no base.
- A measured anchor computes exactly what it computed before: the same cells,
  in the same order, with the same `basis`.

## Consequences

- The helper can no longer certify an unnamed template as a perfect anchor. A
  caller that wants a penalty for a degenerate site must name the bases; the
  package does not invent them.
- No production verdict changes, because the helper has no production consumer
  yet (ZV185).
- `rpa_anchor_weight()` is unchanged: it still returns `NA` for a pair the
  extract does not carry. This decision belongs to the caller — an unknown base
  is never a match, whatever the pair tables hold.
- When the anchor score is reported beside `rpa_variant_gate()` (ZV185), this
  rule decides which candidate is `unknown` instead of `pass`, and the gate must
  read `NA` as unknown, as ZV178–ZV181 already do. The score **ranks**; it does
  not reject, per `data-raw/proposed/rpa_anchor_rule.decision.md`.
