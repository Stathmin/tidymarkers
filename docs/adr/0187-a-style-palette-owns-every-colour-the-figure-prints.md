# 0187 — A style palette owns every colour the figure prints

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (eighteenth), ZV247
- Builds on: ADR 0186 (a legend colour that means failure is the failure colour),
  ADR 0170 (a figure committed to the tree is rendered from the engine)

## Context

`decision_style(palette = )` is documented as the figure's ink: `@param palette`
names `kind`, `status`, `edge`, `edge_lty` and `band`, and the file header says
"Style is ink and page". `R/marker_decision_render.R` nevertheless printed seven
colour literals that no palette key owns — a band's border, a subtitle, a
caption, the legend's swatch strokes, the "hard gate" stroke, the fallback fill
of an unknown kind, and the fallback of `pal_colour()`:

| site | literal | palette value it kept |
|---|---|---|
| group band stroke | `#E7E5E4` | none — the value is not a palette entry at all |
| subtitle | `#57534E` | `status[["neutral"]]` |
| caption | `#78716C` | not a key (the same grey as the `flow` edge) |
| legend swatch stroke | `#78716C` | not a key |
| "hard gate" legend stroke | `#1C1917` | `text` |
| unknown-kind fill fallback | `#F5F5F4` | `band` |
| `pal_colour()` fallback | `#57534E` | `status[["neutral"]]` |

Measured with a sentinel palette — every palette value replaced by `#FF00FF`,
then `decision_render(marker_decision_graph("snp"), out = ...)`:

```
default colours still printed with a sentinel palette: 3
[1] "#78716C" "#1C1917" "#44403C"
sentinel #FF00FF occurrences: 297
```

297 inks followed the palette and 3 did not, on a figure that uses none of the
`#E7E5E4`/`#F5F5F4` sites. So the palette is not the ink it claims to be: a
reader who supplies a dark palette for a slide gets dark box fills under the
default dark caption, title-block rules and legend swatches — the figure is
unreadable and the only way to fix it is to edit the source.

Nothing gates this class: no test rendered with a palette other than the
default, so the leak could not be seen from the suite (and `decision_palette()`
had no test at all until ADR 0186).

## Decision

1. **Every colour the renderer prints comes from the palette.** Two keys are
   added, both named for the ink they own rather than for a place in the
   drawing: `rule` (`#E7E5E4`, the band border) and `muted` (`#78716C`, the
   caption and the legend's structural strokes). Everything else reuses a key
   that already exists and already holds that exact value: `band` for an unknown
   kind's fill, `text` for the hard-gate stroke, `status[["neutral"]]` for the
   subtitle and for `pal_colour()`'s fallback.
2. **The default palette keeps every value it had**, so the shipped figures are
   byte-identical; the change moves ownership, not ink. The figure step of the
   gate is what proves that.
3. **The test is a sentinel render, not a source scan.** `test-decision.R`
   renders one graph with a palette whose every value is `#FF00FF` and asserts
   that no value of `decision_palette()` appears in the SVG. A source scan would
   pass on a literal that a new code path stopped printing; the render is the
   claim a reader makes.

## Consequences

- `decision_style(palette = my_palette)` now re-inks the whole figure, so a dark
  or brand palette is a supported input instead of a partial one.
- `decision_palette()` returns two more keys, and `decision_style()`'s
  `@param palette` lists the full set. A caller who builds a palette by hand
  must supply them; `pal_colour()`'s fallback keeps a missing key from printing
  `NA`.
- Out of scope, named: the palettes of the other plot families (`R/marker_plots*.R`)
  are a separate seam and are not routed through this palette; and `#FF00FF` is
  only a sentinel, so the test says "no default value leaks", not "the palette
  is pretty".
