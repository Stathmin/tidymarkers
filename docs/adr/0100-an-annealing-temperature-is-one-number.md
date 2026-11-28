# ADR 0100: An annealing temperature is one number before the efficiency is computed

- Status: accepted
- Date: 2026-11-28
- Related: ADR 0095 (one finite number per dG call), ADR 0098 (temperature
  domain), ZV130

## Context

`pcr_efficiency()` is the exported calculator behind the PCR-efficiency gate:
it hands `primers`, `targets`, `temp`, `P` and `ions` to
`DECIPHER::CalculateEfficiencyPCR()` and returns one efficiency per
primer/target pair.  `cores` was judged at entry; the other numeric inputs were
passed through.  Measured before the fix (OligoArrayAux present, default
`P`/`ions`):

| input | result |
|---|---|
| defaults | `0.9672243` |
| `temp = c(37, 60)` | two values, `1` and `NA`: the pair is recycled across the primer/target rows |
| `temp = -300` | `0` |
| `temp = "37"` | DECIPHER: `temp must be a numeric.` |
| `temp = NA` | DECIPHER: `temp must be a numeric.` |
| `P = -1`, `P = NA` | DECIPHER: `P must be greater than zero.` / `P must be a numeric.` |
| `ions = -1`, `ions = "x"` | DECIPHER: `Sodium equivilant concentration must be at least 0.01M.` / `ions must be a numeric.` |

Two rows are this family's defect.  A vector `temp` is silently recycled: the
call returns a result whose length is the length of `temp`, not the number of
pairs, and one entry is `NA` with no argument name.  `temp = -300` returns `0`,
which a caller reads as "this primer does not amplify", i.e. a data-like
verdict computed from an impossible temperature.  The string and `NA` rows do
fail, but only inside DECIPHER, after the tool check and the package call.

`P` and `ions` already fail by name inside DECIPHER with no silent answer, and
their domain is DECIPHER's (`ions` has a 0.01 M floor, unlike the dG engines'
`na`), so this decision leaves them there.

## Decision

`pcr_efficiency()` judges `temp` with `check_temperature(temp, "temp")` at
entry, before `cores` and before `has_oligoarrayaux()`:

- one finite number, above absolute zero (the same predicate both dG engines
  use, ADR 0098);
- a vector is refused rather than recycled across rows;
- the refusal names `temp` and does not depend on OligoArrayAux being
  installed.

The default `PCR_EFF$temp` and every legal scalar temperature are unchanged.

## Rejected alternatives

- **Let DECIPHER judge the string and `NA`.**  It does, but only after the
  tool check, and it cannot catch the recycled vector or the negative
  temperature: both produce numbers.
- **Judge `P` and `ions` here too.**  Their domains live in DECIPHER (`ions`
  is sodium-equivalent salt with a 0.01 M floor, not the dG `na`), and
  DECIPHER already names them on failure; duplicating the rule here would
  drift from the engine it wraps.
- **Return `NA` for an impossible temperature.**  That hides a caller bug as
  "not computed", the class ADR 0095 removed for `na`/`temp` in the dG
  engines.
- **Judge only at the `pcr_efficiency()` call sites in `tests/` and `dev/`.**
  It is exported and documented; the public entry is the one place that
  cannot be bypassed.

## Consequences

- `pcr_efficiency(..., temp = c(37, 60))`, `temp = "37"`, `temp = NA` and
  `temp = -300` fail with "`temp` must be one finite number" or "above
  absolute zero" before the tool check.
- The default call still returns `0.9672243` for the documented example pair,
  and a legal scalar temperature is passed through unchanged.
- `P` and `ions` behaviour is unchanged: DECIPHER refuses an impossible value
  by name.

## Verification

`Rscript dev/test.R '^thermo$'` — 60 pass / 0 fail.  The new block refuses
`NA`, a pair, `"37"` and `-300` with `temp` named, and the default example pair
still returns `0.9672243` within `1e-4`.
