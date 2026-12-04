# ADR 0223 — The AS stage gates its own primer's self-complementarity

- Status: accepted
- Date: 2026-12-05
- Builds on: ADR 0217 (a gate that cannot read its subject fails),
  ADR 0204 (an empty registry satisfies every rule it does not read)
- Closed by: ROADMAP D13

## Context

The KASP pair stage has a `gate_structure` that screens the common (COM)
primer only: `grade_pair_candidates()` reads `com_homodimer` and `com_hairpin`
and never looks at the allele-specific (AS) primer. The AS ladder
(`KASP_GATES_AS`) screened discrimination, wobble, footprint and the 3' window,
so nothing at the AS stage measured whether the chosen primer folds on itself.

The joint-tube check already declared the rule: `primer_set_compatibility()`
gates every pool primer at `max_selfcomp = 5` consecutive self-complementary
bases, and `duplex_selfcomp()` implements it with `DUPLEX_MAX_SELFCOMP` as the
published bar (Wang 2025, BMC Plant Biol 25:963, rule 1). The designer
therefore returned an AS primer its own downstream acceptance check rejects.
Measured on the SAT2 `test-lax.R` fixture: the selected `AS_ref` was an
AT-rich 30-mer with a self-complementary run of 10 bp, `design_lax_marker()`
answered `warn`, and the joint pool passed 4 of 10 pairs. The test's
`all(compatibility$pass)` failed on that one assertion (D13).

Loosening the pool gate or rewriting the expectation under `warn` would have
accepted a primer that cannot anneal to its target; both were refused.

## Decision

- The AS stage gains a hard gate `gate_as_selfcomp`, judged per candidate on
  `max(run(ref_primer), run(alt_primer))`, both read through
  `duplex_selfcomp()`.
- The bar is `DUPLEX_MAX_SELFCOMP` (5 bp), the same constant the duplex gate
  and the pool default use, so the AS gate, the duplex stage and the joint
  pool cannot state three different numbers for one published rule. No new
  `KASP_LIMITS` field is added.
- The gate is hard: it is absent from `KASP_RELAX_AS` and from
  `KASP_GATE_CHECK`. An unknown run (a missing sequence) scores margin 0 and
  fails by ADR 0217, never by a silent pass.
- Evidence: `wang2025_multikasp`, `primary_literature`; the criterion row,
  its provenance row and its falsifiability fixture are registered with the
  gate.

## Consequences

- `Rscript dev/test.R lax`: 116 pass / 1 fail -> 117 pass / 0 fail; the one
  remaining D13 assertion is fixed at the root, not in the expectation.
- `dev/bench-kasp-success.R`, 60-locus cohort, `BENCH_LOCAL=1`:
  `default` 21 -> 20 usable designs (panel rate 0.913 -> 0.870);
  `plant_m` 23 -> 23 (panel rate 1.0); the oracle (which loci are designable
  at all) is unchanged at 23 pass / 37 fail. One default-profile locus now
  refuses because no AS primer in its window clears 5 bp, which is the
  honest answer under the published rule; one `plant_m` locus is rescued
  because the gate moves the AS pick off a pair-stage failure.
- The decision graph gains one AS-stage node, so the rendered decision trees
  and the criterion registry grow by one row each.
