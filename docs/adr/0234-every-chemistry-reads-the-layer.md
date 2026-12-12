# ADR 0231 — Every chemistry reads the avoid set, the traps and the haplotypes

- Status: accepted
- Date: 2026-12-13
- Builds on: ADR 0225 (the public API is the plan grammar), ADR 0228
  (discrimination is a contrast over an avoid set), ADR 0229 (a marker system is
  one entry over alleles, chemistries, context and traps), ADR 0230 (a system
  searches every declared range)
- Closes: ADR 0229 named gap 2 (`avoid` reaches only four schemes)

## Context

ADR 0228 made the avoid set part of the objective, but only for the four
schemes whose designer reaches `assemble_kasp_assay()` / `design_as_primers()`.
Every other chemistry recorded the layer as unrepresented, and a caller who
named one scheme with an avoid set was refused by `solve_one()` with
`marker_avoid_unsupported`:

```
Scheme caps cannot use the plan's avoid set; only kasp, asq, duplex read it.
```

The refusal was honest but wrong: a CAPS pair *does* avoid a template when the
digest differs, an HRM assay when the curve shifts, a TaqMan/dPCR assay when no
signal appears, and a Sanger/SNaPshot read when the peak moves.

## Decision

### 1. `scheme_avoid_mode()` names the readout

```
efficiency  kasp, asq, duplex
fragment    caps, arms, ssr, indel_size
presence    primer, taqman, dpcr, lamp, rpa, crispr, castpcr
melt        hrm
size        sanger, snapshot
```

The mode is a property of the chemistry, not of a plan. `scheme_avoid_mode()`
resolves a composed technology to its base chemistry and refuses an id with no
declared mode, so a new chemistry must state how it reads the layer.

### 2. `solve_one()` screens instead of refusing

The `marker_avoid_unsupported` refusal is removed, not moved. After the design,
`apply_layer_screen()` measures the marker on the target REF, the target ALT and
each avoid row, using the chemistry's own readout. It starts from the reference
window and applies the variant, so the avoid template is "REF at the target plus
this variant", the same template ADR 0228's objective scores. An avoid row is
successful when its readout is **not** the ALT readout.

| mode | one template's readout | avoided when |
| --- | --- | --- |
| `efficiency` | `discrimination` margin of the AS arm | the designer's objective already scored it; a second copy carrying the target ALT is still indistinguishable and is rejected |
| `fragment` | amplicon width and, for CAPS, the enzyme's digest | absent, a different width, or a different digest |
| `presence` | amplicon plus the ALT probe/guide match | no signal |
| `melt` | amplicon sequence | absent or a different molecule (the curve shifts) |
| `size` | product width and sequence (Sanger) or width and extended base (SNaPshot) | absent, a moved band, or a changed read |

A dCAPS primer carries an introduced base that is absent from the genome, so the
amplicon is copied from the marker's recorded coordinates and its primer ends are
written from the designed oligos, protected at the variant positions. An exact
virtual PCR would report no product for the molecule the design actually reads.

A failed row moves the marker's `verdict` to `"fail"`, so `solve_one()` walks on
to the next scheme and `attempt_cause()` names the screen. An `NA` readout (an
absent engine) is `unknown`, not a pass.

### 3. Traps screen every amplification oligo

`homolog_trap_hits()` no longer reads only the KASP trio. `trap_screen_primers()`
collects the three KASP arms, a plain F/R pair, the two ARMS inner primers and
the castPCR ASP. A marker with no amplification oligo (a duplex pairing, not a
locus design) still records the layer as `marker_unrepresented_input`.

### 4. Haplotypes reach every chemistry

The designers that declare `haplotypes` (`kasp`, `asq`, `caps`, `crispr`) use
the table in selection; `attach_plan_haplotypes()` gives the rest the table for
the population track and the layer screen. A haplotype's co-segregating variants
are applied to the target window and its readout is compared with the **other**
allele: a carrier that reads as the wrong allele is a defect the screen rejects,
not an accepted design. A chemistry whose readout cannot express a haplotype is
therefore a hole to close, never a layer to register as unrepresented.

### 5. The screen is a field, not a side effect

The marker carries `avoid_mode`, `avoid_used`, `avoid`, `avoid_hits`,
`layer_screen` and `layer_haplotype_hits`. `haplotype_hits` keeps its original
meaning (the designer's per-haplotype AS binding table, which drives the panel's
`footprint_dropout`); the screen's findings use the `layer_` prefix.

## Consequences

- A plan with `caps`, `hrm`, `taqman` or any other chemistry and an avoid set
  now solves. A CAPS pair whose avoid template gives the same digest is
  rejected; a pair whose avoid template gives a different fragment is accepted.
- The `avoid_unread` system field stays in the schema and is now always empty;
  no chemistry is declared unable to read the layer.
- The layer screen adds one amplicon (or one digest) per avoid row to a solve.
  It runs once per (target, scheme) after the design, on the same window the
  design used.
- A non-KASP marker screens a trap on its own primer pair; a marker with no
  primer pair still records the layer as unrepresented.
- Tests: `test-layer-semantics.R` has one case per mode where ignoring the layer
  keeps `marker_ok()` `TRUE` and the screen rejects it, a CAPS integration case
  through `solve_one()`, a non-assay trap case and a haplotype that reads as the
  wrong allele. `test-silent-drops.R` and `test-avoid-contrast.R` are updated to
  the new contract.
