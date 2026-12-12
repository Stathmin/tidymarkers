# ADR 0232 — A primer is a value, a gate is the plan's, and BLAST runs once

- Status: accepted
- Date: 2026-12-13
- Builds on: ADR 0209 (plan is a list of layers), ADR 0225 (the grammar is the
  API; per-scheme builders are seams), ADR 0229 (a system is one entry)
- Supersedes: the per-designer gate order in `assemble_kasp_assay()`,
  `design_as_primers()`, `marker_caps.R`, `marker_hrm.R`, `marker_arms.R`,
  `marker_asq.R`, `marker_dpcr.R`, `marker_taqman.R`

## Context

Every chemistry recomputes the same primer properties (GC, Tm, hairpin,
homodimer, run, palindrome, genome hits) in its own order and with its own
thresholds. Fail-fast had to be re-implemented per seam; the caps hid the
duplication; removing the caps exposed it.

## Decision

1. A primer is a value: `primer_record(sequence, conditions)` computes or reads
   from a content-keyed cache its GC, Tm, structural penalties and hit table.
   Designers do not call `primer_thermo()`, `dimer_thermo()`, `has_palindrome()`
   or `primer_hit_table()` directly.
2. A gate is a plan-level record: `marker_gate(name, cost, predicate)` returns
   pass / fail / unknown. `marker_solve()` sorts gates by cost and
   short-circuits; `unknown` is never `pass`.
3. Chemistry owns only its predicates (`caps`: site and fragment lengths;
   `hrm`: amplicon dTm; `arms`: inner sizes; `kasp`: terminal base and
   stabiliser; presence/size/melt modes for the rest).
4. The genome screen is one stage of the pipeline: after the cheap gates, the
   surviving primers are de-duplicated across every allele and chemistry of the
   system and screened in ONE pass; products and off-targets are derived from
   that single hit table.

## Consequences

- One BLAST call per system; the number of primers reaching it equals the
  number that passed the cheap gates, minus duplicates (reported).
- A new chemistry cannot bypass the shared gates or recompute them: the
  invariant test is parameterised over `marker_schemes()`.
- The frozen cohort (Omsk 51, KASP 60, rht-system, TAIR10) must stay
  byte-identical; a difference is a regression, not a speedup.
