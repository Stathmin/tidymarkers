# ADR 0091 — An amplicon window is a window before it filters

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0088 (a window is judged before it filters),
  ADR 0089 (a ranking target is one number before it ranks)

## Context

Every PCR-based designer gates or ranks candidates by the product length:
`dplyr::between(product, min_product, max_product)` in Sanger, SSR, HRM,
InDel-size and LAMP; `pick_primer_pair(...)` in the shared flanking primitives;
its own `prod_win` in castPCR.  The window was taken as given, while the Tm and
GC windows beside it were already judged (ADR 0088) and the ranking target after
it (ADR 0089).

Measured on the tree before this decision (`design_sanger_marker()` on a
1200 bp fixture, all other arguments default):

| call | result |
|---|---|
| `min_product = 80, max_product = 800` (defaults) | design, product 469 |
| `min_product = NA` | error inside `.PDict()`: "'x' must contain at least one pattern" |
| `min_product = 800, max_product = 400` (reversed) | design, product 600 — the two 200 bp pads turn the reversed pair into the degenerate window `[600, 600]` |
| `min_product = c(60, 150)` | error inside `dplyr::between()`: "Can't recycle `left` (size 2) to size 99534" |
| `min_product = "60"` | error in `min_product - amp_pad`: "non-numeric argument to binary operator" |

The same filter and the same arithmetic exist in the other designers and in
`design_flanking_pair()` / `design_site_pair()`, which CAPS/dCAPS, ARMS, dPCR,
TaqMan, SNaPshot and the CRISPR pre-amplification all call.

## Decision

1. The amplicon window is judged by the existing `check_window_pair(lo, hi,
   lo_arg, hi_arg)` in `R/marker_validate.R`: each bound is one finite number
   under its own name, and the lower bound must not exceed the upper.  No new
   helper and no cast: the bounds are compared with the product, never truncated.
2. The guard runs where the caller names the window and before the template is
   read: `design_sanger_marker()`, `design_ssr_marker()`, `design_hrm_marker()`,
   `design_indel_size_marker()`, `design_lamp_marker()`, `design_rpa_marker()`,
   `design_crispr_marker()`, `design_castpcr_marker()`, and
   `design_snapshot_marker()` (which spells it `min_amplicon`/`max_amplicon`).
3. The two shared primitives, `design_flanking_pair()` and `design_site_pair()`,
   judge `min_product`/`max_product` themselves, so dPCR, TaqMan, CAPS/dCAPS,
   ARMS and the CRISPR pre-amplification inherit the rule without a second copy
   at each entry (ADR 0057, ADR 0088).
4. The relaxed rungs (`min_product - floor`, `max_product + floor`) are computed
   after the guard, so they inherit a valid pair and stay unchanged.

## Rejected alternatives

- `check_base_pairs()` on each bound: it casts to integer, which is right for a
  count that is later cast (ADR 0081), but these bounds are only compared.  A
  fractional bound is harmless and exact; refusing it would be a new restriction
  nobody asked for.
- Checking only inside `pick_primer_pair()`: it is the lowest primitive, but it
  runs after the template read and the candidate grid, and Sanger/SSR/HRM/LAMP
  do not call it.  The refusal belongs where the argument has the caller's name.
- Sorting or clamping a reversed pair: that invents a window the caller did not
  ask for and would hide the typo, exactly the defect this decision closes.

## Consequences

- `min_product = NA` stops with `` `min_product` must be one or two increasing
  numbers; got [NA] `` instead of an error from `.PDict()`.
- A reversed pair stops with `` `min_product` must not exceed `max_product` ``
  instead of returning the single product at the degenerate centre.
- A pair of bounds stops with "`min_product` and `max_product` must each be one
  number" instead of recycling across the candidate column.
- A character bound stops with the named argument instead of a binary-operator
  error inside the ladder arithmetic.
- Valid windows, including the defaults, are returned unchanged; no design or
  verdict on the golden set changes.

## Verification

`Rscript dev/test.R '^validate$'` — 68 pass / 0 fail, including one table-driven
test that calls all eleven public entries with `NA`, a reversed pair and a
two-element bound and asserts the argument name in each message.
`Rscript dev/test.R 'sanger|lamp|rpa|ssr|hrm|indel|crispr|snapshot|castpcr|dpcr|taqman|caps|arms|primer-pair'`
— see the repair log; styler and lintr are clean on every changed file.
