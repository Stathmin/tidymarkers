# 0109 — The RNG roster names every primitive, not a sample of them

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0108](0108-a-drawn-nonce-leaves-the-callers-stream-alone.md)
  (a draw is declared), [ADR 0035](0035-a-guard-refuses-a-name-a-hit-test-only-reports-one.md)
  (a roster is a checked ledger, not a memory)

## Context

ADR 0108 made a draw in `R/` a declared act and put the rule in `dev/check-rng.R`.
The gate kept the rule's roster as eight names:

```r
rng_primitive <- c(
  "sample", "sample.int", "runif", "rnorm", "rbinom", "rmultinom", "rpois", "rexp"
)
```

`stats` exports about two dozen more random-variate functions (`?Distributions`
names the families): `rbeta()`, `rgamma()`,
`rchisq()`, `rgeom()`, `rhyper()`, `rlnorm()`, `rnbinom()`, `rweibull()`,
`rlogis()`, `rcauchy()`, `rt()`, `rf()`, `r2dtable()`, `rsignrank()`,
`rsmirnov()`, `rwilcox()`, `rWishart()`. A probe showed the hole directly:

```r
probe_draw <- function() stats::rgamma(1L, 1)
probe_seed <- function() set.seed(1L)
Rscript dev/check-rng.R   # before: ok, 1 declared draw; both probes passed
```

The same file's header claimed "`set.seed()` alone is not a wrapper: it resets the
caller's stream just as surely as a bare draw advances it", but the scanner reported
only draws. A function whose whole body was `set.seed(1L)` reset the caller's stream
and passed the gate that exists to protect that stream.

The roster was the memory ADR 0035 warned about: it described the two draws that
existed on the day it was written, not the class of call it claimed to cover.

`?Random` documents the mechanism (`.Random.seed`, `set.seed()`, `RNGkind()`),
not the distributions: the `r*` names live in `?Distributions` and each
distribution's own page. A roster checked against `?Random` alone therefore
contained none of them. The gate is stated against the namespace, which is the
list that can be enumerated.

Deriving the roster from the namespace is not the fix. `stats` exports `relevel()`,
`reorder()`, `residuals()`, `rstandard()`, `runmed()` and more, so `^r` matches
non-random functions; an explicit, documented list is the honest form.

## Decision

The gate names the class, and every name in the roster is exercised.

1. `rng_primitive` is every random-variate function `stats` exports (the `r*`
   families), plus base's `sample`/`sample.int` and the stream setters
   `set.seed`, `RNGkind`, `RNGversion`, plus `r2dtable`, `rWishart` and the
   undocumented export `rfree1way`.
2. A bare `set.seed()`, `RNGkind()` or `RNGversion()` is reported like a draw:
   each resets or changes the stream the rule protects. Inside
   `withr::with_seed()` or `withr::with_preserve_seed()` they remain invisible,
   because the wrapper restores what they touched.
3. The self-test asserts each roster row names a function in `base` or `stats`,
   parses `function() <primitive>()` for it and asserts the scanner reports it.
   A row that names nothing, or one the AST walker cannot see, fails the gate
   instead of shrinking it silently.
4. The roster stays a declared list in the gate; a primitive R core adds later
   needs a row there. That is the declared limit, checked by rule 3 for every row
   that does exist.

The failed run above now prints both holes and nothing else:

```text
RNG gate failed:
  - undeclared RNG draw (wrap it, or register it in dev/rng.yml): probe_draw|rgamma
  - undeclared RNG draw (wrap it, or register it in dev/rng.yml): probe_seed|set.seed
```

## Consequences

- A new bare draw of any documented primitive fails the gate with its
  `unit|primitive` key; the failure names the wrapper to add.
- `set.seed()` outside a wrapper is no longer a way to pass the gate while
  resetting the caller's stream.
- Widening the roster changed no existing result: the package has no bare
  `rgamma()`-class draw, and the only `set.seed()` in `R/` sits inside
  `withr::with_preserve_seed()`. The defect was in the gate, not in a shipped
  function.
- Limit: the roster is a snapshot of the namespace on the day it is edited. A new
  R-core primitive, or a package that draws through an unlisted helper, is not
  covered until a row is added. The roster row is the place to add it, and the
  self-test makes a broken row loud.
- Limit: the walker sees calls in a function body, not through `do.call()`,
  `match.fun()` or an RNG helper imported under another name. That is the same
  syntax-level limit ADR 0108 accepted.
