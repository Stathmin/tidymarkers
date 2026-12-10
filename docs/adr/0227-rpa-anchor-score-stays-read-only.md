# ADR 0227 — The RPA anchor score stays a separate read-only output, never a gate

- Status: accepted
- Date: 2026-12-10
- Builds on: ADR 0135 (an unknown base in the anchor window is not a match),
  ADR 0154 (a gate reads the shared registry), ADR 0214 (a gate that judges a
  unit reads the shared registry)
- Related: `rpa_anchor_score()`, `rpa_variant_gate()`, `marker_criteria()`,
  `data-raw/proposed/rpa_anchor_rule.decision.md` (2026-10-21)
- Task: `T-ZV185-READONLY`

## Context

`rpa_anchor_score()` sums the measured Firth logit weights over the mismatches
in the 4-nt 3' anchor. ADR 0135 made an unnamed template base `unknown` instead
of a free match. The score has never had a production caller: a grep over `R/`,
`inst/` and `dev/` finds only the tests. `ROADMAP.md` recorded that gap as
`ZV185` and proposed reporting the `penalty`/`mismatches`/`basis` row beside
`rpa_variant_gate()`, with `NA` read as `unknown`.

The decision to keep the score separate was already made in the rule itself:
`data-raw/proposed/rpa_anchor_rule.decision.md` (2026-10-21) says the weights
**rank** placements and do not predict a call rate, so they must not become a
rejection threshold. The 2026-12-01 operator note deferred the placement of the
row because `design_rpa_marker()` does not store the template on `marker_rpa`,
so the checks layer cannot recompute the anchor, and because a new
`marker_criteria()` row changes a published number.

The operator decision of 2026-12-10 closes the question the other way: the
score stays a separate read-only output. It is not reported as a criterion, it
does not enter `marker_criteria()`, and it never changes a gate verdict.

## Decision

1. `rpa_anchor_score()` remains an internal helper. It is not called by
   `rpa_variant_gate()`, `marker_checks()`, `panel_design_primers()` or any
   other production path, and it adds no criterion row.
2. `rpa_variant_gate()` keeps its signature
   (`under`, `pos`, `fwd_end`, `rev_start`, `probe`, `window`) and its logical
   answer. No `penalty`, `mismatches` or `basis` column is attached to a gate
   verdict.
3. The criteria surface is unchanged: `marker_criteria()` keeps its ten columns
   (`stage`, `role`, `id`, `label`, `level`, `hard`, `limit`, `target`, `order`,
   `schemes`) and its row count. At `0bd993e9` that count was 213; three
   later committed criteria made it 216 (`dd154835`), and 216 is the count this
   decision sees. This task changes neither the count nor the columns.
4. The decision is locked by a test: the count, the column names, the absence
   of an anchor criterion, and the gate's formal arguments.

## Consequences

- The unknown-anchor rule of ADR 0135 still removes a false `exact`, but its
  output stays a library answer, not a reported gate row. That is honest: the
  weights are measured on a paper's cells, not calibrated to this package's
  call rate.
- A reader who wants the anchor penalty must call `rpa_anchor_score()` and
  print it; no report gains a row and no published criteria number moves.
- The cost is that the score still has no production consumer. That is
  accepted because a consumer would either be a gate (forbidden by the rule) or
  an uncalibrated report row (a report-surface decision the operator has not
  made).

## Revisit when

Reopen `ZV185` if any of these holds:

- a measured calibration shows the anchor weights predict this package's RPA
  call rate (not just rank the paper's placements), so a threshold could be
  justified;
- an operator asks for the anchor row on a named report surface, together with
  a decision on which report and which column it occupies;
- `design_rpa_marker()` starts storing the primer/template pair on the marker,
  which would let the checks layer recompute the anchor instead of trusting a
  value computed elsewhere.

Until then the score stays read-only.
