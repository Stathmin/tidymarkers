# ADR 0204 — A gate that read none of its subject is not green

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV273
- Builds on: ADR 0167 (an index of records is checked in both directions),
  ADR 0181 (a bind of nothing is another spelling of a 0x0 answer),
  ADR 0199 (a green gate names the artifact it read)

## Context

`dev/check-criteria.R` is the pull-request gate for ZW1: every criterion whose
role is `gate` or `check` must be exempt with a reason, or backed by a fixture
that names a real test. The ids it judges are not a table in the gate — they are
read from the package at run time:

```r
ledger <- zw1_ledger()            # registered = zw1_registered_ids(KASP_LIMITS)
problems <- zw1_ledger_violations(ledger)
```

Every rule inside `zw1_ledger_violations()` is a statement *about the ids in
`registered`*: a stale exemption names an id the registry no longer has, a
fixture row backs a registered id, an uncovered id is reported. With no ids, all
three are vacuously true. Measured on the helper with an empty registry:

```r
zw1_ledger_violations(list(
  registered = character(0),
  fixtures = zw1_fail_fixtures()[0, , drop = FALSE],
  exempt = character(0)
))
# character(0)
```

`dev/check-criteria.R` then printed

```
criterion fixtures (ZW1): 0 registered (gate + check) = 0 fixture-backed + 0 exempt; every citation resolves to a real test
```

and exited 0. The closing line names the count, so a reader who looks sees `0`,
but the status says green and `dev/check.R` reports a passed step.

The hole is not the scanner: the other rosters (`dev/check-casts.R`,
`dev/check-writers.R`, `dev/check-dead.R`) pass a built-in self-test that proves
their scanner still matches a synthetic hit, and their subject is the tree
itself, which is not empty. This gate's subject is a registry the package
computes, so a refactor of `criterion_spec()` that dropped its rows would empty
the gate *and* `test-falsifiable.R`, which calls the same function and therefore
agrees with it. Nothing in the tree carried an independent count of the ids.

The same rule already exists one level up: `dev/check.R` refuses a test surface
with no `tests/testthat/test-*.R` files — "a gate with no tests to run is not a
green gate" (`docs/decisions/0002`). It was not applied to a gate's own subject.

## Decision

An empty registered set is a problem, named in the same vector the gate prints:

```r
if (!length(registered)) {
  "the criterion registry named no id: the gate read none of its subject (ZW1)"
}
```

The rule lives in `zw1_ledger_violations()`, not in the script, so the PR gate
and `test-falsifiable.R` cannot disagree about it. The gate gains a built-in
self-test that builds synthetic ledgers from the real fixture table and asserts
three rules still fire: the empty registry is named, a stale exemption is named,
and a citation to a renamed test is named.

## Consequences

- An empty registry fails `dev/check-criteria.R` with one line; the closing line
  of a real run is unchanged (`140 registered (gate + check) = 138
  fixture-backed + 2 exempt`).
- `tests/testthat/test-falsifiable.R` carries the same case, so `R CMD check`
  sees the rule even when the gate scripts do not run.
- The gate now costs a self-test on every run: three calls on synthetic ledgers
  built from `zw1_fail_fixtures()`, no file reads beyond the citations they
  already resolve.
- A registry that shrinks but does not empty is still green. This decision
  closes the collapse, not the drift: a count floor belongs to the criterion
  table's own review, not to a number copied into a gate.
