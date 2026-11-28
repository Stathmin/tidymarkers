# 0108 — A drawn nonce leaves the caller's stream where it found it

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0013](0013-metrics-gate-is-not-a-green-delta.md) (a rerun is
  compared byte for byte), [ADR 0035](0035-a-guard-refuses-a-name-a-hit-test-only-reports-one.md)
  (a roster is a checked ledger, not a memory)

## Context

The programme's reproducibility contract compares the output of two runs with a
fixed `SOURCE_DATE_EPOCH` byte for byte. A function that advances the global
`.Random.seed` breaks that contract from the side: a script that seeds once, calls
the function and then draws anything else produces different results than the same
script without the call. Nothing about the design changed; only the position in
the random stream did.

`marker_export_outcomes()` with `trustee = NULL` has exactly this shape. It salts
a pseudonym with `sample(0:255, 8, replace = TRUE)`
(`R/marker_export_outcomes.R`), and the documented promise is that two exports are
not linkable. The randomness is therefore required, not incidental: dropping it or
pinning a seed would make two exports linkable. A probe confirms the stream moves:

```r
set.seed(20261128); before <- .Random.seed
marker_export_outcomes(corpus, dir)      # trustee = NULL
identical(.Random.seed, before)          # FALSE
```

The same question applies to any future draw in `R/`. Today there are two: the
salt above and `reprex_from_seq()`, which already runs under `withr::with_seed(1L)`.
A rule that lives only in this ADR would be a memory, and the next draw would look
like the salt's first version.

## Decision

Randomness in package code is a declared act.

1. A top-level function in `R/` that calls an RNG primitive (`sample`,
   `sample.int`, `runif`, `rnorm`, `rbinom`, `rmultinom`, `rpois`, `rexp`) must
   either draw under a seed it names (`withr::with_seed()`, `withr::with_seed(NULL)`)
   or leave the caller's stream unchanged (`withr::with_preserve_seed()`).
2. Such a function is registered in `dev/rng.yml` with a reason: a draw that is
   deliberately random, or one whose seed is an argument. An entry that no longer
   matches a draw fails as stale, so the ledger cannot outlive the reason.
3. `dev/check-rng.R` enforces both rules as step `2b3c` in `dev/check.R`, and
   carries a built-in self-test on every run.

`marker_export_outcomes()` draws under `withr::with_preserve_seed()` after
`set.seed(NULL)`: the salt is still drawn fresh from the process clock, so two
exports differ, and the caller's stream is restored when the draw returns.

## Consequences

- A caller may seed a pipeline once; exporting outcomes in the middle no longer
  moves any later draw. Reproducibility is a property of the inputs again.
- The pseudonym promise is unchanged: the salt is random per export, and the
  identity map is still reproducible only from the salt itself.
- A new `sample()`/`runif()` in `R/` fails the gate with its `unit|primitive` key
  until it is seeded or registered; the failure names the wrapper to add.
- Limit: the nonce is clock-seeded, not cryptographically unguessable. The promise
  is unlinkability between exports, not resistance to an attacker who can observe
  the process clock. That is the same limit the salt had before this decision.
