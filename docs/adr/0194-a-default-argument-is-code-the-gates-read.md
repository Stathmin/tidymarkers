# ADR 0194 — A default argument is code the gates read

- Status: accepted
- Date: 2026-11-29
- Related: [0188](0188-an-unknown-scheme-id-is-a-typo-not-a-design-failure.md),
  [0190](0190-a-template-carries-code-the-gates-cannot-see.md),
  [0193](0193-a-default-argument-is-a-draw-site.md), ZV256–ZV258

## Context

ADR 0193 taught `dev/check-rng.R` that a default argument draws on every call.
The same shape hides a rule from the three gates that judge *what a function
does* with a value, because each read the unit's body and nothing else:

```r
scan_casts <- function(bodies) { ... scan_calls(bodies[[symbol]]) ... }
```

`r_functions()` in `dev/template-code.R` handed them `expr[[3L]]`, the body, and
`collect_units()` kept only that. A default is `[[2L]]`, evaluated in the
function's frame before the body runs, so a cast, an NA drop or a base predicate
written there is code the package executes — and none of the three gates saw it.

Measured on `main` at `29699bec` with three planted probes in `R/`:

```r
probe_cast <- function(pos = as.integer(x$pos)) pos
probe_missing <- function(x, drop = is.null(x$col)) drop
probe_case <- function(kind = if (toupper(x) == "SNP") 1L else 2L) kind
```

All three gates answered their unchanged counts and exited 0:

```
ok   59 position/threshold cast(s)
ok   11 function(s) drop a missing value in 13 reduction(s)
ok   18 function(s) test a base case-sensitively in 19 predicate(s)
```

The `is.null()` probe was a poor choice of shape — the missing-value gate reads a
reduction's `na.rm`, not a null test — so the drop side was measured again with
`function(x, total = sum(x, na.rm = TRUE)) total`, which the gate reported once
the fix was in.

## Decision

A unit is the whole definition, not its body. `collect_units()` stores the
`function` call; `unit_code(definition)` answers what the unit runs — each formal
that has a default, in declaration order, then the body — and
`unit_bodies(definition)` answers the body alone. `r_functions()` keeps its old
contract by deriving the bodies from the definitions, so a gate that judges the
body (`check-writers`, `check-unused`) needed only `unit_bodies()` at its one
call site.

`scan_casts()`, `scan_missing()` and `scan_case()` walk `unit_code()`, so a
default is read in the order R evaluates it. That order is the point: a body
guard cannot cover a default cast, because the default ran first, and the casts
gate reports it.

The self-tests carry both sides of each shape: a default cast (reported), a
default cast with an earlier default's guard (covered), a body guard after a
default cast (still reported), a default `sum(x, na.rm = TRUE)` (reported) and a
folding default predicate (not reported).

## Consequences

- The tree's counts do not move: 59 casts (27 guarded, 32 registered), 11
  functions dropping an NA in 13 reductions, 18 functions testing a base in 19
  predicates. No live rule in `R/` sits in a default today, so the gates answer
  the same for the package and differently for a future one.
- Reading the definition again runs into ZV256: a `function() NULL` unit answers
  a NULL body, and `out[[k]] <- NULL` deletes the entry. `unit_code()` uses the
  list-wrapped single bracket, and the case gate crashed on exactly that before
  the wrap was added (`attempt to select less than one element`).
- The RNG gate already reads the definition (ADR 0193), so the family now agrees
  on what a unit is. `dev/check-formals.R` and `dev/check-handrolled.R` still
  carry their own walkers; unifying them is not part of this change.
- `check-writers` was the fourth gate of the same family and was repaired in the
  same shift: `scan_writers()` walks `unit_code()` too, so a write in a default
  is counted and a body guard cannot cover it (ZV259).
