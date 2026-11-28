# ADR 0094 — A recipe amount is judged before the arithmetic

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0086 (a frequency is a proportion before it weighs),
  ADR 0093 (a fold window is judged before the amplicon is folded)

## Context

`kasp_mix_recipe()` turns concentrations and volumes into a pipetting plan:
the primer-mix rows come from `ratios / stock_uM`, the reaction rows from
`reaction_uL / master_mix_conc` and `ceiling(n_reactions * (1 + overfill))`.
Every argument reached that arithmetic unjudged.  Only two conditions were
guarded: a working mix stronger than the stock, and a reaction whose water
share would be negative.

Measured on the tree before this decision (`LANGUAGE=en`):

| call | result |
|---|---|
| defaults | 8 rows, primer mix 12/12/30/46 uL, reaction totals for 106 wells |
| `n_reactions = 96.5` | 107 wells; the fraction is silently rounded up |
| `overfill = -1` | every reaction total `0`, a plan that pipettes nothing |
| `overfill = NA` | every reaction total `NA` |
| `overfill = "0.1"` | base R `non-numeric argument to binary operator` |
| `mix_uL = -100` | primer mix `-12/-12/-30/-46` uL |
| `stock_uM = -100` | primer volumes negative, water `154` uL |
| `as_uM = -12` | `AS1_FAM`/`AS2_HEX` at `-12` uL |
| `master_mix_conc = -2` | a row named `-2x KASP master mix` at `-5` uL/rxn |
| `master_mix_conc = 0` | abort "Reaction volumes exceed 10 uL", naming neither `reaction_uL` nor the real cause |
| `dna_uL = -1` | a template row of `-1` uL |

A negative or missing total is not a cosmetic difference: the table is an
instruction to a person holding a pipette, and it still looks like an answer.

## Decision

1. `n_reactions` is judged by `check_scan_radius(n_reactions, "n_reactions",
   min = 1L)`: one positive whole number of wells.
2. A volume or a concentration is a physical amount, so one new predicate,
   `check_amount(x, arg, allow_zero = FALSE)`, requires one finite positive
   number and returns it unchanged.  It judges `mix_uL`, `stock_uM`, `as_uM`,
   `com_uM`, `reaction_uL` and `master_mix_conc`.
3. `dna_uL` allows zero (`allow_zero = TRUE`): a template-free control is a
   real reaction.  A nonzero `dna_uL` that leaves no water is still accepted,
   as the existing zero-water test requires.
4. `overfill` is a fraction of extra volume, so the existing
   `check_proportion()` judges it as one number in `[0, 1]`; zero (no overfill)
   stays legal.
5. Every guard runs at the public entry, before the ratios are formed, the
   water share is computed and the well count is rounded up.  The judged values
   are the ones used.
6. The existing "exceeds the stock" abort stays: it answers a reachable
   request (`as_uM`/`com_uM` above the stock), not a malformed one.

## Rejected alternatives

- Clamping a negative volume to zero or an `overfill` into `[0, 1]`: the recipe
  would then describe a mix the caller did not name.
- Checking the totals after the arithmetic: the negative row would already be
  in the table and the refusal could only name a component.
- Accepting a percentage (`as_uM = 1200` for a 12 uM target) by dividing by
  100: two spellings of one concentration is the ambiguity ADR 0087 refused for
  frequencies.
- Requiring `master_mix_conc >= 1`: a diluted master mix is chemically unusual
  but the arithmetic and the water guard already refuse a mix that cannot be
  made; the unit is "positive fold", not "at least 1x".

## Consequences

A malformed amount stops the recipe before any row exists, and the refusal
names the argument.  `overfill = NA` no longer prints a table of `NA`, a
fractional well count no longer becomes a different number of wells, and a
negative concentration can no longer appear as a negative pipetting volume.
The legal boundaries stay legal: one well, `overfill = 0`, `dna_uL = 0` and a
mix that needs no water.

## Verification

`Rscript dev/test.R 'mix-recipe'` — 65 pass / 0 fail, including by-name refusals
for `NA`, `0`, `-1`, `Inf`, `"10"` and a pair in each positive amount, for
`NA`/`-1`/`Inf`/`"1"`/pair in `dna_uL`, for `NA`/`-1`/`2`/`"10%"`/pair in
`overfill`, and for `0L`/`96.5`/`-1L`/`NA`/`Inf`/pair/`"96"` in `n_reactions`.
The pre-fix repro table above is reproduced by the same calls, each now refused
by argument name.  `dev/check.R --quick --no-render` is the narrow gate.
