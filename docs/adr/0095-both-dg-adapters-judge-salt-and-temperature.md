# ADR 0095 — Both dG adapters judge the salt and temperature the same way

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0086 (a frequency is a proportion before it weighs),
  ADR 0049 (a worker count is a whole number before the engine)

## Context

The `dg` seam has two adapters.  `oligo_dg()` runs `hybrid-min`/`hybrid-ss-min`
and judges its numeric inputs with `check_oligo_number(na, "na")` and
`check_oligo_number(temp, "temp")`: one finite number each.  The opt-out
adapter, `internal_duplex_dg()` / `internal_hairpin_dg()`, sums the
SantaLucia 2004 nearest-neighbour table in R and handed both values to the
model raw: `rep_len()` recycled a pair, `NA` flowed into `dG`, `"37"` reached
base R arithmetic, and a temperature of `Inf` printed `Inf` as a free energy.

Measured on the tree before this decision (`LANGUAGE=en`,
`internal_duplex_dg("GAAGGTGACCAAGTTCATGCT", "AGCATGAACTTGGTCACCTTC")`):

| call | result |
|---|---|
| defaults (`na = 0.05`, `temp = 37`) | `-18.8774` kcal/mol |
| `temp = NA` | `NA` — a missing temperature reads as a free energy |
| `temp = c(37, 60)` | `-18.8774`: the pair is silently `37` |
| `temp = Inf` | `Inf` — a positive dG, and no refusal |
| `temp = "37"` | base R `non-numeric argument to binary operator` |
| `na = NA` | `NA` |
| `na = c(0.05, 0.2)` | `-18.8774`: the pair is silently `0.05` |
| `na = Inf` | `NA`, indistinguishable from "not modelled" |
| `na = "0.05"` | `NA`: the character became a missing salt |

`internal_hairpin_dg()` behaved the same way (`temp = c(37, 60)` gave
`-1.95134`, the 37 C fold).  Both are exported, and `oligo_dg_vec()` routes to
them whenever `options(tidymarkers.thermo_engine = "internal")` is set, so the
same call answered differently depending on an option that is not about
argument checking.

## Decision

1. Both internal adapters judge `na` and `temp` at entry with the sibling's
   existing `check_oligo_number()`: one finite number, refused by argument
   name.  The values are judged before `rep_len()` and before the missing-`seq2`
   branch.
2. The returned value is the judged scalar.  `rep_len()` stays as the
   per-sequence broadcast; with a scalar it can no longer hide a vector.
3. `na <= 0` keeps its documented `NA`: zero salt is a call the model cannot
   answer, and the documentation already says so.  It is not a malformed
   number.
4. The temperature domain stays "one finite number", the same as `oligo_dg()`
   and UNAFold.  A temperature below absolute zero is still accepted by both
   adapters; adding a Kelvin floor to one adapter only would reintroduce the
   asymmetry this decision removes (see Consequences).

## Rejected alternatives

- Clamping a pair to its first value or `NA` to 37 C: the caller asked for a
  different model than the one that would run.
- Treating a vector `na`/`temp` as per-sequence like `seq1`: neither the
  documentation nor `oligo_dg()` promises that, and the vectorised path through
  `oligo_dg_vec()` already passes one value per batch.
- Checking only at the `oligo_dg_vec()` seam: `internal_*_dg()` are exported,
  so the public entry is the adapter itself.
- Rejecting `temp <= -273.15` here: the sibling adapter accepts it, UNAFold
  takes whatever it is given, and changing the chemistry domain is a separate
  decision with its own calibration.

## Consequences

A malformed salt or temperature stops both adapters before the nearest-neighbour
sum, and the refusal names `na` or `temp`.  `options(tidymarkers.thermo_engine =
"internal")` no longer changes what is accepted, only which model computes the
number.  A pair, `NA`, `Inf`, a logical or a numeric string is refused instead
of becoming a silent first element or a silent `NA`.  `na = 0` still returns
`NA`, and a real duplex/hairpin at a legal temperature still returns the same
number as before.

The below-absolute-zero temperature is a known limit shared by both adapters:
`internal_duplex_dg(s, r, temp = -300)` still returns `-172.869` kcal/mol and
`oligo_dg(temp = -300)` still asks UNAFold.  It is left open deliberately so a
future decision can set one physical domain for the whole seam.

## Verification

`Rscript dev/test.R 'dg-internal'` — 98 pass / 0 fail.  The new test refuses
`NA`, `Inf`, `-Inf`, `"37"`, a pair and `TRUE` for `temp`, and `NA`, `Inf`,
`"0.05"`, a pair and `TRUE` for `na`, in both adapters, and keeps
`na = 0.2`/`temp = 60` finite and `na = 0` an `NA`.  `Rscript dev/test.R
'^thermo$'` — 55 pass / 0 fail.  `dev/check.R --quick --no-render` is the
narrow gate.
