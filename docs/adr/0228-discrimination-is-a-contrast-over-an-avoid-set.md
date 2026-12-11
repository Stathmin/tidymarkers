# ADR 0228 — Discrimination is measured against an avoid set, not one ref/alt pair

- Status: accepted
- Date: 2026-12-11
- Builds on: ADR 0005 (index-backed genome access), ADR 0224 (traps are plan
  layers), ADR 0225 (the public API is the plan grammar), ADR 0226 (traps are
  target-scoped)
- Related: `marker_context()`, `marker_traps()`, `competitive_homologs()`,
  `haplotypes_from_alignment()`, `in_silico_pcr()`, `trap_layers()`

## Context

`discrimination` is the only number the designer optimises:

```
discrimination = ((ref_on - ref_off) + (alt_on - alt_off)) / 2
```

It is computed on **two** templates: the target's ALT and the target's REF.
Nothing else enters the objective.

- Other alleles of the locus are not in the objective at all. They appear only
  if the caller passes a `haplotypes` table, and that table is read as *variants
  the ALT primer must cover*, not as templates it must avoid.
- Homoeologs and paralogs are read only after the design, by
  `homolog_trap_hits()`, and `trap_policy` turns the hits into a verdict
  (`reject`/`penalise`/`report`) or a note. A `penalise` verdict can return an
  assay whose own checks are red.

The wheat `Rht-B1e` run shows the consequence. The designer returned
`discrimination = 0.999`, `ok = TRUE`, and this allele panel:

```
REF arm  ATGGCGGACGTGGCGCAGA + COM:  99 bp on Rht-B1a, Rht-B1b, Rht-B1e, Rht-B1p
ALT arm  ATGGCGGACGTGGCGCAGT + COM:  no product on any allele
```

A model score of 1.0 coexisted with a pair that amplifies every allele and
discriminates none. The number measured the wrong thing, and the traps —
screened after the fact — could only report the damage.

## Decision

### 1. `avoid` is a context layer, in the shape the caller already has

`marker_context()` gains one argument:

```r
marker_context(haplotypes = ..., avoid = <table or homolog_set>)
```

`avoid` accepts the two shapes the package already normalises:

- a variant table (`haplotype`, `freq`, `chrom`, `pos`, `ref`, `alt`), the
  shape `marker_context(haplotypes =)` uses and `normalise_haplotypes()` validates;
- a `homolog_set` / data frame with `sequence`, the shape `marker_traps()`
  accepts and `normalise_traps()` validates.

No new table format, no new class. The layer is stored on the plan as
`plan$avoid`, beside `plan$haplotypes` and `plan$traps`.

### 2. The objective becomes a contrast, not a pair

The designer scores a candidate against a template set:

```
on    the target ALT
off   the target REF
off   every allele in `avoid` (variants applied to the locus window)
off   every homolog/paralog in `avoid` or in the plan's traps
```

`discrimination` becomes the smallest margin over the off set:

```
discrimination = min_over_off( eff_on - eff_off )
```

computed by the existing efficiency model; no new thermodynamic term is
introduced. A candidate that amplifies an off template with the same efficiency
as the on template has `discrimination <= 0` by construction, whatever its
3'-mismatch looks like.

### 3. The screen reuses the trap machinery

`in_silico_pcr()` already runs over every primer pair on a template set, and
`pattern_hits_batch()` already dispatches to BLAST when the genome carries
`blast_db`. The `avoid` sequences are appended to the same screen the traps
use; the engine, the window and the product rules do not change.

`homolog_trap_hits()` stays for the trap verdict; `avoid` templates are a
superset, and a hit on one is reported with the same note vocabulary.

### 4. The plot reuses the trap layer

`trap_layers()` already aligns sequences to the target window and colours a row
by the product it expects. The `avoid` rows are the same rows with the same
colours; the layer is renamed `negative_layers()` internally, or `trap_layers()`
learns to draw both sets. `haplotype_layers()` is untouched.

## Consequences

- `discrimination` can no longer reach 1.0 against an off set it was never
  measured on. Where `avoid` is not supplied, both the number and the result are
  byte-identical to today: the argument defaults to `NULL`, and ADR 0225's
  eight-argument rule holds because `marker_context()` gains a fourth.
- The wheat B1 case becomes a reported failure ("no AS primer survives") rather
  than a `pass` with a 1.0 score.
- A `penalise` verdict can no longer mask a red check set: the screen runs
  inside the objective, so the returned assay carries the margin it achieved.
- The cost is one more template set per candidate in the screen. On the BLAST
  path that is one query per pattern, already batched.

## Integration plan (reuse first)

1. `R/marker_plan.R` — `marker_context(avoid =)` sets `plan$avoid`; validation
   delegates to `normalise_haplotypes()` / `normalise_traps()`, exactly as the
   `haplotypes` and `traps` layers do. `plan_avoid()` reads it back the way
   `plan_traps()` reads `plan$traps`.
2. `R/marker_assemble_kasp.R` — build the off-template set once per target
   (REF window, `avoid` variants applied to the same window, `avoid` sequences),
   pass it to the efficiency call that produces `ref_on/ref_off/alt_on/alt_off`,
   and append the sequences to the `in_silico_pcr_pool()` call that already
   screens traps. The pool already threads `BPPARAM`.
3. `R/marker_assemble_fixed.R` — `discrimination` takes the minimum margin over
   the off set; the four existing efficiencies stay the inputs, so the formula
   is extended, not replaced.
4. `R/marker_object.R` — `design_kasp_markers(avoid =)` forwards to the plan
   layer, the same compatibility wrapper `traps` uses.
5. `R/marker_solve.R` — the plan path reads `plan$avoid` beside `plan$traps`,
   attaches it to the marker (`attr(marker, "avoid")`) so the plot and the
   report see the same set the verdict screened.
6. `R/marker_plots_map.R` — `trap_layers()` draws `avoid` rows in the same
   stack with the scheme colours; the label rule stays short.
7. Tests: one fixture where today's `discrimination` is 1.0 and the `avoid`
   allele makes it <= 0; one that a clean `avoid` set leaves the number
   unchanged; one that a `penalise` verdict cannot return an assay whose
   `avoid` screen is red.
8. Docs: `?marker_context` gains the argument; `docs/user-api-surface.csv` and
   the api-counts do not change (no export is added).
