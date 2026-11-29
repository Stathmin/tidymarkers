# ADR 0127 — A registered scheme is resolved in the registry, not a static table

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0051 (reaction conditions are one object), ADR 0125 (a value
  outside the allowed set is refused, not mapped to one of it)

## Context

Two families of lookup answer "what is this scheme?" without reading the
registry that `marker_technology()` writes:

- `scheme_conditions()` reads `SCHEME_TEMPERATURE` (four temperature families
  `pcr`, `lamp`, `rpa`, `ambient`) and `SCHEME_TEMP_FAMILY` (built-in id →
  family). An id in neither table falls through to the PCR window, which the
  documentation declares: "An unregistered id is treated as PCR-style."
- `specificity_policy()` reads `SPECIFICITY_POLICIES` and
  `SPECIFICITY_SCHEME_ALIASES`. An id in neither aborts with "Unknown
  specificity scheme".

`marker_technology()` composes a base chemistry and stores the row in the
registry `marker_scheme()` reads, including the base's `family`. Neither lookup
consulted it, so the answers disagreed. Measured before the fix, with
`marker_technology("myrpa", base = "rpa")`:

| query | registry says | lookup gave |
|---|---|---|
| `marker_scheme("myrpa")$family` | `rpa` | — |
| `attr(scheme_conditions("myrpa"), "temperature_range")` | `rpa` → `37 42` | `60 60` |
| `attr(scheme_conditions("myrpa"), "tm_informational")` | `TRUE` (family `rpa`) | `FALSE` |
| `attr(scheme_conditions("myrpa"), "unmodelled")` | `"crowding"` | `character(0)` |
| `specificity_policy("myrpa")$mode` | `rpa` | error, "Unknown" |
| `marker_specificity("myrpa")` | `"multicopy"` | — |

So every dG and dimer screen for that scheme ran at 60 °C, a temperature the
registered chemistry never uses, dropped its "crowding" term and claimed a
complete PCR-style model; and its own specificity policy could not be fetched
by its own id, although `marker_specificity()` already reported one. `mycas`
(base `crispr`) lost the informational-Tm flag, the crowding term and the Cas
policy the same way. `test-technology.R` states the contract these break: a
composed technology is "first-class wherever a scheme is".

## Decision

Both lookups resolve an id they cannot answer statically through the registry:
`marker_scheme(scheme)$family` is mapped by the same rule the static tables use,
and the registry lookup runs only on that branch, so every built-in id keeps the
current path and cost.

- `scheme_conditions()`: the registry family is mapped through
  `SCHEME_TEMPERATURE` / `SCHEME_TEMP_FAMILY`, defaulting to PCR-style.
  `tm_informational` is `TRUE` when the scheme id **or its registry family** is
  in `TM_INFORMATIONAL` (`rpa`, `crispr`), so a custom RPA/Cas scheme inherits
  the rule that its Tm must never gate. `unmodelled` looks the scheme id up
  first (unchanged), then the registry family, then the temperature family, so a
  custom RPA scheme names `"crowding"` and a custom LAMP scheme `"betaine"`.
- `specificity_policy()`: the registry family goes through the same
  alias/policy lookup (`kasp` → `pcr`, `lamp` → `rpa`, `crispr` → `crispr`).
  The returned policy still carries the caller's id in `$scheme`, so a verdict
  names the scheme it was asked about.
- An id in neither the tables nor the registry keeps its documented behaviour:
  `scheme_conditions()` stays PCR-style and `specificity_policy()` still
  refuses, because a policy is a screening budget, not a default. (The first
  half was reversed on 2026-11-29: see the amendment below.)

## Consequences

- Every built-in id resolves exactly as before: temperatures, `tm_informational`,
  `unmodelled` and policy modes are unchanged (the static tables are consulted
  first, and the added branch is false for them).
- A scheme registered with `marker_technology()` now gets its base family's
  window, informational flag, unmodelled term and specificity policy — the same
  answers `marker_scheme()` and `marker_specificity()` already reported.
- `test-technology.R` pins the RPA, CRISPR and KASP-based condition cases plus
  the unregistered fallback; `test-specificity.R` pins the policy resolution and
  the refusal of an id in neither table nor registry.
- The silent PCR fallback for a typo stays by contract. If that is judged a
  defect, the fix belongs to a separate item: refusing an id in no table and no
  registry breaks `marker_technology()` bases that declare a family of their own.

## Amendment (2026-11-29): an id in no table and no registry is refused

The fallback was kept here "for a typo stays by contract"; the closing
consequences named the case to watch — "a base that declares a family of its
own". Measured on `eeab62ec`, that case is the registry family `kasp`
(`lax`), and it never needs the silent branch:

| `scheme` | answer before | answer after |
|---|---|---|
| `"lax"` (family `kasp`) | 60 C, no `unmodelled` term | unchanged |
| a technology registered on `base = "lax"` | 60 C | unchanged |
| `"lampp"` | 60 C, as if it were PCR | error, `Unknown marker scheme lampp` |
| `"kasp"` (a family name, not an id) | 60 C | error |

`marker_technology()` composes a registered base whose family is already in the
temperature tables, so a scheme that exists always resolves; the only caller
reaching the fallback was an id that names nothing. A LAMP typo therefore got
the anneal/extension window of PCR, 5 C below the chemistry it was meant to be,
and every dG and dimer screen for it ran at that temperature silently — the
class ZV245 and ZV249 closed for name filters.

The branch now reads `marker_scheme(scheme)` without a `tryCatch`: an
unregistered id is refused by name, and a registered family outside the tables
(`kasp`) keeps the PCR-style window as the decision above requires.
`specificity_policy()` is unchanged. ZV254.
