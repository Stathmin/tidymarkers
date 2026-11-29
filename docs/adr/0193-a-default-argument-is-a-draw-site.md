# ADR 0193 — A default argument is a draw site

- Status: accepted
- Date: 2026-11-29
- Related: [0108](0108-a-drawn-nonce-leaves-the-callers-stream-alone.md),
  [0109](0109-a-cast-gate-names-the-cast-it-judges.md), ZV147, ZV255–ZV257

## Context

ADR 0108 says a package function that draws must not move the caller's
`.Random.seed`: it draws under `withr::with_seed()` or
`withr::with_preserve_seed()`, or it is registered in `dev/rng.yml` with a
reason. `dev/check-rng.R` makes that a checked roster, and ZV256 already
repaired its unit roster once.

The scanner read the unit's **body**:

```r
draws <- bare_draws(units[[unit]][[3L]])   # [[3L]] is the body
```

but a default argument is evaluated in the function's frame at call time, so it
draws on every call and advances the caller's stream exactly like a draw written
in the body:

```r
f <- function(n = sample.int(100L, 1L)) n
set.seed(1L); invisible(f()); runif(1L)   # 0.5728534
set.seed(1L);                 runif(1L)   # 0.2655087
```

Measured on `main` at `c95cdeec` with a planted probe
`probe_default <- function(n = sample.int(10L, 1L)) n` in `R/`: the gate
answered

```
ok   1 declared RNG draw(s), 1 ledger entry; self-test passed
```

and exited 0. The same run planted a nested helper drawing in its body, and that
one was reported as `probe_outer|runif` — the body walk already reached nested
definitions, so the blind spot was not "nested units". It was the definition
node itself: `[[3L]]` is the body, and formals are `[[2L]]`.

## Decision

`scan_keys()` hands `bare_draws()` the whole definition node, and the pairlist
branch of the walker skips a formal that has no default (the empty symbol; forcing
it errors). A draw in a default argument is therefore a draw of that unit, and the
same rule applies: wrap it or register it. A default that draws under
`with_seed()` stays outside the roster, because the wrapper covers its arguments.

The self-test names both sides: `function(n = runif(1L)) n` is reported and
`function(n = withr::with_seed(1L, runif(1L))) n` is not.

## Consequences

- The roster now reads the unit as R evaluates it: formals and body, not body
  only. A future `function(seed = sample.int(.Machine$integer.max, 1L))` is red
  before it runs.
- The current tree keeps its one registered draw (`reprex_synthetic|sample`):
  no live default draws, so the gate's answer for `R/` is unchanged.
- The rule stays the same as ADR 0108; only the set of draw sites the gate can
  see grew. A draw reached by name (`do.call("runif", ...)`) remains invisible
  to a static reader, and that limit is unchanged.
