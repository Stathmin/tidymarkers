# ADR 0200 — A gate that judges a unit uses the shared registry, not its own copy

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0194, ADR 0197, ZV258, ZV264, ZV269

## Context

`dev/template-code.R` holds the one definition of a unit: every function
definition in `R/`, named by its assignment path, with a nested definition kept
as its own `parent/child` entry. Its header says so — "It lives here so the
gates cannot drift apart on what a unit is" — and ZV264 fixed the quoted
spelling there: `"+.marker_plan" <- function(e1, e2)` is the binding `+`, not
`<anonymous>`.

`dev/check-formals.R` did not use it. The gate kept a private `collect_units()`
that read a name only from a bare symbol, so on the live tree it filed the same
definition as `<anonymous>`:

```text
$ Rscript /tmp/opencode/measure-formals.R
shared units: 1668  top-level: 1066
quoted names: +.marker_plan
old units: 1066
old anonymous: <anonymous>
only in shared top: +.marker_plan
only in old: <anonymous>
```

The unit count agrees (1 066 top-level either way) and exactly one name differs.
That is the defect: the numbers being equal is what keeps a private copy alive
until the day they are not. The gate reports a formal as `unit|formal`, so an
unread formal in that method would print `<anonymous>|e1` — a key no `symbol:`
entry in `dev/formals.yml` can cover, because the symbol it names is
`+.marker_plan`. The ledger would answer "unread formal" and the reader would
have no name to register. Today both formals are read, so no key exists and the
gate is green for the right answer on the wrong name.

The drift has a direction: ZV264's fix reached the shared registry, the four
gates that read it (`check-casts`, `check-missing`, `check-case`,
`check-writers`, `check-rng`, `check-dead`, `check-empty-schema`,
`check-handrolled`), and `read_formals()` in `dev/check-user-api.R`. It could
not reach the private copy. A private reader is not a second opinion; it is a
copy of an older rule.

## Decision

1. `dev/check-formals.R` sources `dev/template-code.R` and deletes its private
   `collect_units()` and the `call_name()` helper only that copy used.
2. It keeps its own scope — top-level units only, because a closure inside a
   body is the parent's business (ZV142) — by filtering the shared registry on
   the `parent/child` separator it already uses, not by keeping a second walk.
3. The gate's self-test plants a quoted binding and asserts the unit keeps its
   name, so the registry line is re-measured on every run:
   `"quoted" <- function(a) a` must answer `quoted`, not `<anonymous>`.
4. The rule for the next gate: a script that needs "each function definition"
   sources `dev/template-code.R`. A private `collect_units()` is a defect even
   when the answer agrees today, because the next shared fix lands in one place.

## Consequences

- The live answer does not move:

  ```text
  $ Rscript dev/check-formals.R
    ok   22 registered unread formal(s), 5 ledger entries; `...` read by 215 exported function(s); self-test passed
  ```

  `+.marker_plan` is an S3 method, so `exported_plain()` excluded it before and
  after.
- A quoted binding now reaches the ledger under its real name. Before, the gate
  would refuse a correct entry (`symbol: "+.marker_plan"`) and print a key that
  names no function; the failure was loud but unfixable by name.
- `grep -rn "collect_units <-" dev/` answers one definition after this change,
  so there is no second copy left to drift.
- Cost: one parse per file through `r_definitions()` plus one `grepl` filter,
  the same parse the private reader did. The gate's step time is unchanged in
  practice.
- A gate that needs a *different* unit question (formals of an exported name,
  `dev/check-user-api.R`) may keep its own reader, but it must carry its own
  probe for every spelling it accepts. ZV264 gave `read_formals()` that probe;
  this ADR does not merge the two questions.
