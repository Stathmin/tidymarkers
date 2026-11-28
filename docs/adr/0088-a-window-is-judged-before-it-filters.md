# ADR 0088 — A window is judged before it filters

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0057 (a call argument is judged where the caller names it),
  ADR 0081 (a threshold is judged by its spelling), ADR 0087 (a frequency ranks
  nothing until it is a proportion)

## Context

`design_lamp_marker()`, `design_sanger_marker()`, `design_ssr_marker()` and
`design_indel_size_marker()` each take an accepted window — `inner_tm`,
`outer_tm`, `tm_range`, `gc_range` — and use it twice: `mean(inner_tm)` sets the
target Tm every candidate is scored against, and `tm >= tm_range[1] &
tm <= tm_range[2]` decides who survives.  A window that is not a window reached
both as a fact.

Measured on the tree before this decision (`design_lamp_marker()` on the
`example_region` locus, every other argument default):

| `inner_tm` / `gc_range` | result |
|---|---|
| default `c(55, 65)` | a set, with the known geometry warning |
| `inner_tm = c(55, NA)` | `NULL`, "No LAMP primer set passed the variant-placement / inner-Tm / structure / cross-dimer / amplicon filters." |
| `inner_tm = c(65, 55)` (reversed) | same `NULL`, same message |
| `gc_range = c(40, 60)` (percent) | same `NULL`, same message |
| `outer_tm = c(55, NA)` | same `NULL`, same message |

`mean(c(55, NA))` is `NA`, so the target Tm is unknown and every
`abs(tm - target)` gap is `NA`; a reversed pair accepts nothing because no
number is both `>= 65` and `<= 55`; a percent `gc_range` compares a fraction
against `40`.  In all three cases the caller learns only that *no set passed* —
the one message that cannot say which argument was malformed.  This is the
ADR 0057 defect (a caller's value surfacing as "no candidates") one layer over:
there it was a fractional length, here it is a window that is not a window.

## Decision

1. `check_window(x, arg, unit = NULL)` in `R/marker_validate.R` accepts one
   finite number or an increasing pair of finite numbers, optionally bounded by
   `unit` (`c(0, 1)` for a proportion window), and returns the value unchanged.
   A reversed pair, an `NA`/`NaN`/`Inf` bound, an empty vector, a non-numeric
   spelling or a percent GC window is refused with the argument named and the
   window shown.
2. The guard runs at the public entry, before `snp_template()` and before
   `mean()`: `design_lamp_marker()` judges `inner_tm`, `outer_tm` and
   `gc_range`; `design_sanger_marker()`, `design_ssr_marker()` and
   `design_indel_size_marker()` judge `tm_range` and `gc_range`.
3. A degenerate but well-formed window stays legal.  `tm_range = c(0, 1)`
   accepts nothing, which is how an existing test forces the empty branch; the
   rule is "a window, or a refusal", not "a window that finds something".

## Rejected alternatives

- Sort a reversed pair: `c(65, 55)` is a typo, and reordering it guesses which
  bound the caller meant while hiding the typo from them.
- Divide a percent `gc_range` by 100: the unit is not declared in the argument,
  so the guess would be silent — the same reason ADR 0087 refused to rescale a
  percent `pop_freq`.
- Read `NA` as "unbounded on this side": a one-sided window is a feature nobody
  asked for, and `mean()` of it poisons the target Tm for *every* candidate
  instead of the one side the caller left open.
- Guard inside `lamp_arm_sites()` and the other internal readers instead: those
  helpers are called once per ladder rung and per arm class, and their argument
  names are not the caller's.  The refusal belongs where the name is the
  caller's (ADR 0057).

## Consequences

- A malformed LAMP / Sanger / SSR / InDel-size window stops with
  `` `inner_tm` must be one or two increasing numbers; got [55, NA] `` instead
  of "no primer set passed".
- A percent `gc_range` is refused by name rather than filtering every candidate
  out; the package's GC unit stays the fraction it is everywhere else.
- The remaining window-shaped arguments are separate formals of a different
  shape (`min_gc`/`max_gc` scalars, `gc_range = NULL` resolved inside, a Tm-free
  RPA sentinel) and are tracked as ZV118 rather than folded into this guard
  silently.

## Verification

`Rscript dev/test.R 'validate'` — the helper's refusals and its accepted shapes;
`Rscript dev/test.R '(lamp|sanger|ssr|indel-size)$'` — the four entry points
refuse the malformed window by name, every existing design test unchanged.

## Amendment — 2026-11-28 (ZV118): the window's shape is the argument's shape

The first decision named the four entries whose window was one formal of two
bounds and tracked the rest as ZV118.  That remainder is now closed by the same
rule, applied to three shapes:

1. **An optional window.**  `gc_range`/`tm_range` in `design_as_primers()`,
   `design_as_primers_indel()` and `design_crispr_marker()`, and
   `com_tm_range` in `assemble_kasp_assay()`, keep `NULL` as "no window";
   `check_optional_window()` returns `NULL` unchanged and sends every other
   value through `check_window()`.  The `NULL` branch is resolved **before**
   the guard, so "no window" never becomes a refusal.
2. **A window written as two scalars.**  `min_gc`/`max_gc` are one window, so
   `check_window_pair(lo, hi, lo_arg, hi_arg, unit)` judges each bound under its
   own name and then requires `lo <= hi`; a two-element bound is refused
   instead of silently being read as one of the pair.  Applied in
   `design_common_primers()` and `assemble_kasp_assay()`.
3. **The primitive, not only the entry.**  `design_flanking_pair()` and
   `design_site_pair()` hand their window to `primer_candidates()`, so the
   guard lives there.  arms, CAPS, dPCR, TaqMan, HRM, CRISPR and snapshot
   inherit it without repeating the rule, and a new scheme cannot bypass it.

`RPA_NO_TM = c(0, 200)` is a well-formed open window, not an exemption: it
passes `check_window()` unchanged, so the RPA entry can guard `tm_range` too.

The remaining window-shaped arguments in these entries (`amp_tm`/`amp_gc`/
`ext_tm`/`ext_gc` in `design_snapshot_marker()`, `primer_tm`/`probe_tm` in
`design_taqman_marker()`, `probe_gc` in `design_dpcr_marker()`) are the same
rule with their own names; ADR 0088 now covers every exported entry that takes
a Tm or GC window.

### Verification of the amendment

`Rscript dev/test.R '(design-common-primers|^selection$)'` — the scalar pair and
the Tm windows refuse by name; `'(castpcr|^hrm$|^taqman$|^dpcr$|^rpa$)'` — 431
pass / 0 fail; `'(snapshot|arms|caps|dpcr|taqman|hrm|crispr|selection)'` — 1770
pass / 0 fail / 4 skip; `'(as-primer|^indel$|^crispr$|validate)'` — 303 pass /
0 fail.  Each new test asserts the argument name in the message, so a guard
that fires on the wrong argument fails.
