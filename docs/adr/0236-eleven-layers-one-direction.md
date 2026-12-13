# ADR 0236 — Eleven layers, one direction, and every input provably consumed

- Status: proposed
- Date: 2026-12-14
- Builds on: ADR 0209 (a plan is a list of layers), ADR 0225 (the grammar is the
  public API), ADR 0229 (a marker system is one entry), ADR 0231 (literature
  cases are a validation contour), ADR 0232 (a primer is a value, gates belong
  to the plan, one screen), ADR 0233 (delete, do not deprecate), ADR 0234
  (every chemistry reads the layer), ADR 0235 (a range read answers the whole
  genome)
- Related: `marker_plan()`, `marker_context()`, `marker_tech()`, `marker_traps()`,
  `marker_solve()`, `design_system()`, `system_suite_choose()`,
  `marker_scheme_gates()`, `screen_system()`, `marker_design_checks()`,
  `docs/user-api-surface.csv`, `docs/user-api-graph.dot`

## Context

The layers exist, the words exist, but nobody wrote down which layer consumes
which, and the answer was not derivable from prose. A grep of the tree on
2026-12-14 shows four inputs that are declared and then never reach the decision:

```
VERIFIED priors: 0 reads in R/marker_assemble*.R and R/marker_select.R
VERIFIED allow_linked_targets / ld_min / maf_min: 0 reads in R/marker_assemble*.R
VERIFIED traps: 0 reads in R/marker_select.R (the suite reads C and costs only)
VERIFIED informativeness, population freq: 0 reads in R/marker_select.R
VERIFIED exclude: read in marker_tech() (R/marker_plan.R:751), so it works via schemes
VERIFIED system_suite_choose(): called from R/marker_system.R:275
```

Consequences already observed on the wheat Rht-B1 system:

- traps reject or penalise a *marker* but never enter the *selection*: a
  candidate that hits a homoeolog can still win a suite;
- the CAPS matrix shows a pair product on every allele, because a chemistry's
  allele specificity is not a predicate of the chemistry's signal;
- `informativeness` and population frequency order the Pareto front but not the
  suite;
- linkage policy lives in the crate layer, so a design never sees it.

Prose cannot be checked. What follows is a contract per layer plus the tests
that make each contract falsifiable.

## Decision

### 1. One direction, eleven layers

```mermaid
flowchart TD
  G[genome + evidence<br/>variants, haplotypes+freq, depth, annotations, mask, region]
  T[targets<br/>alleles, kind, linkage groups, region candidates, informativeness]
  C[tech<br/>scheme, windows, preset, exclude, costs, task]
  K[candidates<br/>AS_ref × AS_alt × COM, primer metrics only]
  GA[gates<br/>H / P / S, tri-state, costed]
  S[screens<br/>one BLAST batch per wave, cached by content]
  A[adverse<br/>A = traps + other alleles + off-target + footprint variants + dimers]
  SE[selection<br/>suite per allele: coverage, separation, cost, linkage risk, informativeness]
  CH[checks<br/>limits, unknown ≠ pass, engine stamp]
  P[product<br/>crate, artefact, trace, figures, panel, tubes]
  W[wire<br/>MCP tools and schema, i18n]
  G --> T --> C --> K --> GA --> S --> A --> SE --> CH --> P --> W
```

The arrow is one-way. A layer that calls backwards is a defect, not a shortcut.

### 2. Contract per layer

| layer | reads | writes | must not do |
|---|---|---|---|
| ingest | paths, tables | genome (indexed), variants, haplotypes+freq, depth, annotations, mask, region — each with id and version | decide anything |
| targets | evidence | allele rows with `role` (target/ref/avoid), `kind`, linkage groups, region candidates, site class, informativeness | read the genome |
| tech | evidence, policy | scheme ids, windows (GC/Tm/length), preset, exclude, costs, task | order gates, launch engines |
| candidates | targets, tech | every trio `AS_ref × AS_alt × COM` with `primer_record()` metrics; deterministic order | screen anything |
| gates | candidate + declared fields | `status ∈ {pass, fail, unknown}`, `class ∈ {H, P, S}`, `cost`, `reason` | call screens, call selection |
| screens | H survivors only | one hit table (`primer × chrom × params × engine stamp`), saturation flag | know about selection |
| adverse | traps, avoid, other alleles, screens, evidence | set `A` and matrix `C[candidate, a] ∈ {pass, fail, unknown}` | be a post-hoc verdict |
| selection | `C`, chemistry `signal()`, costs, linkage risk, informativeness | suite (candidate per allele) + the reason for every suboptimal choice | re-run gates or screens |
| checks | chosen assay, limits | check rows, verdict, evaluation stamp | drop an unknown as a pass |
| product | assay/system | crate, artefact, trace, RO-Crate, figures, panel, tubes | silently omit an input |
| wire | objects | MCP tools, schema, message catalogues | drift from the registry |

### 3. Failure semantics are part of the contract

- `H` (physics): a fail means the readout cannot work — the candidate leaves
  before any screen. A trap exact hit is `H` unless the policy explicitly
  downgrades it.
- `P` (policy): a fail is a recorded penalty and a visible cost in `C`; it never
  deletes a candidate silently.
- `S` (soft): ranking only.
- `unknown` never counts as `pass`.

### 4. Traps and avoid are builders of the adverse set

`traps` and `avoid` do not rule on a finished marker. Each becomes a row of `A`
for every candidate, with the per-arm mismatch class and the expected product.
`trap_policy` chooses the severity inside selection (`fail` or `penalty`), not a
verdict after it.

### 5. Linkage is a real layer, with an honest empty case

Linkage lives in `targets` (lead + linked targets, linkage groups) and in
selection (a risk axis and a constraint: a candidate that depends on a
co-segregating variant is more expensive). Without a recombination map the axis
is a declared rate and the value is `unknown`, never `0`.

### 6. Priors, informativeness and frequency are inputs or they are not claimed

`priors` enters the candidate score as a prior on the target, or the layer is
removed from the plan. `informativeness` and population frequency enter
selection as an axis (site class and PIC affect how much a call tells us), or
they stay in the report and are removed from the architecture claim.

### 7. Execution settings are not a layer

`cores`, `BPPARAM`, `engines`, `run_blast`, temporary index paths are
configuration. A budget that cuts a search short (`max_seconds_per_locus`) is
not silent: it sets the same `bounded`/`saturated` flag in the chain that a BLAST
hit cap sets, because it can change the answer.

### 8. Chemistry contributes three things, never order

A chemistry provides: its `H` predicates, its `signal(template)` function (what
the readout observes: product width, fragment pattern, melt shift, presence,
peak), and its cost. It never orders gates, never runs screens, never selects.

## Enforcement

- `dev/layers.yml` lists the eleven layers and, for every field, its readers.
  The file is generated from the code (`R/` reads, `docs/user-api-surface.csv`,
  `docs/user-api-graph.dot`), not hand-written.
- `dev/check-layers.R` fails when: a layer has no row; a field has no reader
  outside its writer (dead input); a reader is not declared; a layer reads an
  undeclared field.
- Every "affects the decision" claim has a falsifiable test: remove or mutate
  the input and the verdict, the matrix or the suite must change. A test that
  passes with the input stubbed out proves nothing and is rejected.
- Direction tests with spies: gates do not call screens, selection does not call
  gates, screens do not read selection.
- Traps in selection: a candidate with an exact hit on 4D must not win a suite;
  flipping its policy changes the suite.
- CAPS: a pair whose fragment vector is identical for two alleles is refused
  with that reason.
- Determinism: same input, same suite, same candidate order.

## Consequences

- Four dead inputs become visible and must be either wired or deleted; the
  architecture claim shrinks instead of lying.
- The wheat system's CAPS layer is refused or fixed by the signal contract, not
  by a note.
- Suite selection inherits traps, linkage and informativeness as data, so the
  "one BLAST per wave" and "no re-gating per combination" rules still hold.
- Cost: one more generated document and one more gate; the gain is that "does
  this input matter?" is answered by a command.

## Migration order

1. `dev/layers.yml` + generator + `check-layers.R` (the map is derived, not
   typed).
2. Wire `traps` and `avoid` into `A` and selection; add the exact-hit test.
3. Decide each of `priors`, `linkage policy`, `informativeness`, `freq`:
   wire into selection or delete from the plan and the docs.
4. Chemistry `signal()` for CAPS (fragment vector) and the refusal rule.
5. `max_seconds_per_locus` → `bounded` flag in the chain.
6. Regenerate the wheat system and re-check the four invariants
   (`check-wheat.R`).

## What this ADR explicitly does NOT do

Non-goals, so the work stays a wiring pass and not a rewrite:

- **No new engines.** BLAST, DECIPHER, the thermodynamic engines and the layout
  engine stay as they are. The layer contracts decide who calls them, not what
  they compute.
- **No caps.** No candidate budget, no "top-N" cut, no silent truncation. A real
  tool limit sets `bounded`/`saturated` in the chain and stays visible.
- **No rewriting the designers.** A chemistry keeps its code; it gains a
  `signal()` view and its `H` predicates, nothing more.
- **No real recombination map.** `linkage risk` stays a declared rate and is
  `unknown` without a map; the ADR does not ask for a map to be sourced.
- **No wet-lab validation.** The case archive and the unit invariants are the
  scope; a bench protocol is out of scope.
- **No panel redesign.** `panel_design()`, tubes and multiplexing are not
  re-planned here; they only consume the same objects.
- **No stochastic search.** Selection stays deterministic (beam/ILP/dominance),
  no Monte Carlo in the product path.
- **No threshold auto-tuning.** Limits stay as declared policy; the ADR does not
  fit them to data.
- **No per-combination screening.** One screen per wave; a combination never
  triggers a new genome pass.
- **No silent fallbacks anywhere.** Missing engine, missing map, missing field:
  error or an explicit `unknown`, never a degraded default.
- **No new public API.** The layers are internal contracts; the public surface
  stays the plan grammar (ADR 0225).
