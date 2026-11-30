# 0186 — A legend colour that means failure is the failure colour

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (eighteenth), ZV246
- Builds on: ADR 0035 (a guard refuses a name; a hit test only reports one),
  ADR 0170 (a figure committed to the tree is rendered from the engine)

## Context

`decision_palette()` (`R/marker_decision_render.R`) is the one palette of a
decision figure: `kind` is a node's fill, `status` its border, `edge` an edge's
stroke (`@return` says so, and `decision_style()` takes it as its default). Its
own documentation sentence is `fill by kind, border by status, line by edge`.

Two entries disagreed with that sentence, measured on this tree:

```r
decision_palette()$edge[["fail"]]      # "#B45409"
decision_palette()$edge[["relax"]]     # "#B45309"
decision_palette()$status[["violated"]] # "#B91C1C"
```

| property | measured |
|---|---|
| `fail` edge RGB | `180, 84, 9` |
| `relax` edge RGB | `180, 83, 9` |
| distance, summed over R/G/B | **1** (of 765) |
| `#B45409` elsewhere in the palette | nowhere: it is the only colour used once and not shared with another meaning |
| `#B45309` elsewhere | twice — the `relax` stroke and the `relaxed` border |
| legend entries drawn from `edge` (`decision_svg_legend()`) | `pass`, `fail`, `relax`, `rank`, `doomed` — as adjacent swatches |

So a failing edge and a relaxed edge were the same colour to the eye: the legend
placed two entries that mean opposite things side by side, and only the dash
pattern (`"3 2"` against `"5 2.5"`) told them apart. A failing edge was also the
only failure-shaped ink in the figure that was not the failure colour: the
`violated` border and the `doomed` edge are red.

Nothing in the suite read the palette: of 215 exports, `decision_palette()` was
the one name no test file mentioned, so no test could have caught either the
collision or the missing failure colour.

## Decision

1. **A failing edge is drawn in the failure colour**: `edge[["fail"]]` is
   `#B91C1C`, the value `status[["violated"]]` already carries. One meaning, one
   colour, in the fill/border/stroke family the palette documents.
2. **The palette is tested, not remembered.** `test-decision.R` asserts three
   things a reader of the legend relies on: every colour value is a six-digit
   hex colour (a typo cannot become an invisible black), `edge[["fail"]]` is
   identical to `status[["violated"]]`, and no two of the four edge swatches a
   reader distinguishes by meaning (`pass`, `fail`, `relax`, `doomed`) share a
   value.
3. **The committed figures are re-rendered** by the gate's own step, so the
   SVGs a reader opens carry the new stroke and no figure is left claiming the
   old one (ADR 0170).

## Consequences

- A reader can tell a failing edge from a relaxed one by colour; the dash stays
  as a second cue, which is what a black-and-white print needs.
- The figures under `vignettes/figures/` and `man/figures/` change once, in the
  commit that makes the change, because the gate rewrites and then demands the
  committed copy — the drift is deliberate, as ADR 0170 requires.
- Out of scope, named: the `kind` fills stay as they are (they are a fill
  family, not a status family, and no two of them collide); `rank` and `flow`
  share `#57534E` with the `neutral` border and that is a declared reuse of one
  grey for "no verdict", not a collision of meanings; and no contrast ratio
  against the white page is asserted here, because the palette is a stroke
  palette on a light band and the check would need the band colour as an input.
