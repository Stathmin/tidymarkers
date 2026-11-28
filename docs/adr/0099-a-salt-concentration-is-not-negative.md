# ADR 0099: A salt concentration is non-negative before either dG engine runs

- Status: accepted
- Date: 2026-11-28
- Supersedes: the `na <= 0` sentence of ADR 0095 (the internal `NA` stays for
  zero; a negative value is now refused)
- Related: ADR 0095 (both numeric inputs are judged), ADR 0098 (temperature
  domain), ZV129

## Context

ADR 0095 judged `na` with `check_oligo_number(na, "na")` on both sides of the
seam: one finite number, named on failure.  It deliberately kept `na <= 0` as
the internal engines' documented `NA` ("no salt is a call the model cannot
make") and left the external adapter alone.  That left a hole the same wave
found in `temp`: a value can be one finite number and still not be a salt
concentration.

Measured before the fix (`s = "GAAGGTGACCAAGTTCATGCT"`, `r` its reverse
complement, defaults otherwise):

| input | `oligo_dg()` | `internal_duplex_dg()` | `internal_hairpin_dg()` |
|---|---|---|---|
| `na = 0` | `1.96` kcal/mol | `NA` | `NA` |
| `na = -1` | `-2147480` | `NA` | `NA` |
| `na = -1e-9` | `-2147480` | `NA` | `NA` |
| `na = 0.05` | `-18.81` | `-18.877` | finite |

Three defects in one table:

1. `oligo_dg(na = -1)` returns UNAFold's integer sentinel as a free energy:
   `-2147480` kcal/mol is not a number any caller can act on, and it is more
   negative than any real duplex, so a stability filter reads it as maximally
   stable.
2. `na = 0` gives two different answers for the same call depending on
   `options(tidymarkers.thermo_engine)`: `+1.96` from UNAFold against `NA` from
   the internal adapter.  The option is supposed to change the model, not what
   is accepted or whether an answer exists (ADR 0095's consequence).
3. A negative salt is physically impossible, not merely dilute: a negative
   concentration is outside every model here, and neither engine has a
   meaningful answer for it.  Returning `NA` (internal) hides the caller's bug
   as "not modelled"; returning a sentinel (external) hides it as data.

## Decision

1. One predicate, `check_salt()`, at the public entry of all three engines —
   `oligo_dg()`, `internal_duplex_dg()`, `internal_hairpin_dg()` — after
   `check_oligo_number()` and before `rep_len()`, the missing-`seq2` branch,
   the binary lookup and the nearest-neighbour sum:

   ```r
   check_salt <- function(x, arg = "na") {
     x <- check_oligo_number(x, arg)
     if (x < 0) abort_msg("`{arg}` must be non-negative (M).")
     x
   }
   ```

   A negative `na` is refused by name (`na`), never computed.
2. Zero stays the model's documented "no salt, no answer": `NA` from the
   internal engines (unchanged, ADR 0095) and now also from `oligo_dg()`, which
   returns `NA_real_` before it looks for the binary.  The seam therefore has
   one answer for `na = 0` regardless of the engine option.
3. `na` remains one finite number per call: a vector is still refused
   (`check_oligo_number`), because neither engine documents per-sequence salt.

## Rejected alternatives

- **Refuse `na <= 0` in all three engines.**  Cleaner-looking, but it changes
  the documented `NA` that ADR 0095 chose on purpose for zero and that three
  tests assert; zero salt is a model limit, not a caller error.  The negative
  value is the caller error, and that is the part that gets a name.
- **Keep the external sentinel and document it.**  `-2147480` is
  indistinguishable from a very stable duplex to any numeric consumer; a
  documented sentinel is still a silent wrong answer.
- **Map the sentinel to `NA` in `oligo_dg()`.**  That would hide a negative
  concentration as "not modelled", the same failure ADR 0095 removed for `NA`,
  `Inf`, a pair and a string.
- **Judge `na` only when the binary exists.**  The refusal must not depend on
  OligoArrayAux being installed or on the engine option; the internal adapter
  is exported and must reject the same input.

## Consequences

- `oligo_dg(na = -1)`, `internal_duplex_dg(..., na = -1)` and
  `internal_hairpin_dg(..., na = -1)` fail with "`na` must be non-negative (M)"
  before any arithmetic.
- `oligo_dg(na = 0)` returns `NA_real_` like the internal engines; the
  UNAFold `+1.96` positive number is gone.
- Legal salts are unchanged bit for bit: the 37 C default is still `-18.81`
  kcal/mol, and `na = 0.2` still stabilises more than `na = 0.02`.
- Only a negative salt changes class (silent answer to named error); zero keeps
  its documented class.

## Verification

`Rscript dev/test.R 'dg-internal'` — 113 pass / 0 fail.  The new block refuses
`-1` and `-1e-9` by name in all three engines and requires `oligo_dg(na = 0)`
to be `NA`; the existing tests keep `na = 0` an `NA` in both internal adapters
and `na = 0.2` finite.
