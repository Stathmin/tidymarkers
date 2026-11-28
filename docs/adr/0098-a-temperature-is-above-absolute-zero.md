# ADR 0098 — A temperature is above absolute zero before either dG engine runs

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0095 (both dG adapters judge the salt and temperature the
  same way), ADR 0081 (a threshold is whole before the cast)

## Context

ADR 0095 made `oligo_dg()`, `internal_duplex_dg()` and
`internal_hairpin_dg()` judge `temp` as one finite number, and left the
physical domain open on purpose: "A temperature below absolute zero is still
accepted by both adapters [...] so a future decision can set one physical
domain for the whole seam."

Both engines take Celsius.  The nearest-neighbour sum computes
`dG = dH - (temp + 273.15) * dS / 1000`, so at `temp < -273.15` the Kelvin
term is negative and the sign of the entropy contribution flips; UNAFold takes
the same Celsius value on the command line.

Measured on the tree before this decision
(`internal_duplex_dg("GAAGGTGACCAAGTTCATGCT", "AGCATGAACTTGGTCACCTTC")`):

| call | result |
|---|---|
| `temp = 37` | `-18.8774` kcal/mol |
| `temp = -300` | `-172.869` kcal/mol — a far more stable duplex at an impossible temperature |
| `internal_hairpin_dg("GGGGGAAAACCCCC", temp = -300)` | `-30.3637` kcal/mol |
| `oligo_dg(..., temp = -300)` | `-177.45` kcal/mol from UNAFold |

The value is finite, so ADR 0095's "one finite number" cannot catch it.  A
caller who writes `temp = -300` (a unit mix-up: Fahrenheit, Kelvin, or a sign
error) gets a confident free energy that any dG gate reads as an unusually
stable oligo.

## Decision

1. One physical domain for the whole seam: a temperature must be strictly
   above absolute zero, `temp > -273.15` C.  `check_temperature()` is the
   single predicate; it first applies `check_oligo_number()` (one finite
   number, ADR 0095) and then the floor.
2. The floor runs at the public entry of all three engines — `oligo_dg()`,
   `internal_duplex_dg()` and `internal_hairpin_dg()` — before `rep_len()`,
   the missing-`seq2` branch, the binary lookup and the nearest-neighbour sum.
3. At the boundary itself (`-273.15` C, 0 K) the model has no thermal
   ensemble, so the floor is strict; the refusal names `temp` and the limit.
4. No upper bound is added: a dG above the boiling point of water is a
   legitimate input for denaturation work, and no gate assumes otherwise.
5. `na` is untouched; its domain is a separate decision.

## Rejected alternatives

- Returning `NA` for an impossible temperature: `NA` already means "not
  modelled" (no engine, non-duplex, ambiguous base), so a sign error would
  disappear into the same slot.
- Clamping to 0 C or 37 C: the caller asked for a different model than the
  one that would run.
- Checking only the `thermo_duplex_dg()` seam: the three engines are
  exported, and `oligo_dg()` is called directly by tests and users.
- A Kelvin-only API: it would break every documented call and every stored
  fixture for a validation problem that a floor already solves.

## Consequences

A temperature at or below absolute zero is refused by argument name in both
adapters and in the external engine, before any number is computed, so the
answer can no longer change with `options(tidymarkers.thermo_engine)`.  Legal
temperatures, including below-zero Celsius, keep their previous dG bit for
bit (the arithmetic is untouched).  The documented `temp` parameter now states
the floor in all three man pages.

## Verification

`Rscript dev/test.R 'dg-internal'` — the new block refuses `-300` and
`-273.15` in all three engines with "absolute zero", keeps `-40` C finite and
re-checks the 37 C value; the existing 98-test block is unchanged.
`dev/check.R --quick --no-render` is the narrow gate.

## Amendment 2026-11-28 — the constructor judges the same floor

`reaction_conditions()` is the public constructor of this seam, and it judged
`temperature` only as one finite number.  Measured before the amendment:
`reaction_conditions(temperature = -300)` returned a well-formed conditions
list, and the refusal arrived later, inside whichever dG engine consumed it,
naming `temp` rather than the field the caller set.  `as_reaction_conditions()`
and the per-scheme builder both pass through the constructor, so they inherited
the same delay.

Decision: the constructor applies `check_temperature()` to its `temperature`
field after the finite/non-negative field loop and before returning.  Every
route into the seam then refuses an impossible temperature at the boundary,
by the name `temperature`; legal below-zero Celsius values (for example
`-40`) keep their previous meaning bit for bit.

Verification: `test-oligo-dg.R`'s conditions block refuses `-300` and
`-273.15`, refuses the same value through `as_reaction_conditions()`, and
keeps `-40` C finite.  The file is 110 pass / 0 fail.

