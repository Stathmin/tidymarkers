# 0178 — A position is whole before every cast, not only the one spelled `as.integer()`

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (fourteenth), ZV238
- Builds on: ADR 0045 (a position is a whole number before the cast), ADR 0068
  (a position column is whole in its spelling), ADR 0082 (a guard covers the
  cast it names), ADR 0095 (the cast gate judges an interval too)

## Context

`dev/check-casts.R` (ADR 0045 and its amendments, ZV45-ZV107) fails on a
top-level function in `R/` that casts a position-like expression without a
guard for that expression. Its scanner named exactly one head:

```r
position_cast <- identical(name, "as.integer") && length(expr) == 2L &&
  mentions_position(expr[[2L]])
```

`as.integer()` is not the only way to lose the fraction. `trunc()` is the same
operation under another name — `trunc(250.9)` is `250` — and `floor()`,
`ceiling()` and `round()` change the value just as silently. Measured on `main`
@ `4073660b`, by adding each spelling to `R/` and running the gate:

```r
probe_trunc   <- function(x) trunc(x$pos)        # gate: ok, no hit
probe_floor   <- function(x) floor(x$start)      # gate: ok, no hit
probe_ceiling <- function(x) ceiling(x$end)      # gate: ok, no hit
probe_round   <- function(x) round(x$pos)        # gate: ok, no hit
probe_named   <- function(x) as.integer(x = x$pos)  # gate: hit
```

The gate printed `ok 59 position/threshold cast(s)` with all four truncating
bodies in the tree. The hole is the one ADR 0177 describes on the case gate:
the matcher knew one spelling of its subject, and the self-test could not catch
the gap because it probed only the spelling the matcher already knew. Its own
`fractional` row — `as.integer(x$pos + 0.5)` — showed the intent: a position
changed before the cast is the defect, not the head that spells it.

The four heads are a real hole, not a theoretical one. `floor()` is what a
reader reaches for when a computed coordinate is "close enough", and `trunc()`
is what a reader writes when they mean "drop the decimal". Both produce a
plausible-looking base pair from an input the package promises to refuse.

## Decision

`dev/check-casts.R` reads the value, not the head:

1. **Four more heads count as a cast.** A call to `trunc()`, `floor()`,
   `ceiling()` or `round()` over a position value is a position cast and needs
   a guard for that value, or a row in `dev/casts.yml`.
2. **The position must be the value, not a mention.** These four heads are
   matched on a *direct* position expression (a name, or `$`/`[[` of one).
   `round(bp / 1e6 * n)` is an estimate in seconds; it mentions `bp` and is not
   a position. `as.integer()` keeps the wider `mentions_position()` match, so
   the hand-rounded spelling `as.integer(x$pos + 0.5)` stays a hit (measured:
   `seed_scan_cost_warn()` in `R/marker_specificity.R` is exactly this case,
   and is not a false hit precisely because the value is an estimate).
3. **The self-test names every spelling.** `truncated`, `floored`,
   `ceilinged`, `rounded` and `rounded_fraction` must be caught;
   `rounded_guarded` must be covered by its guard; `rounded_tm` and
   `rounded_derived` must not be reported.

Out of scope, named: `as.vector(x, "integer")` and `storage.mode(x) <-
"integer"` cast a position too, but neither appears in `R/` and both are
spellings of an assignment, not a call; the scanner reads calls. A position
passed whole into an arithmetic result and rounded afterwards is a derived
value, and the gate would have to guess.

## Consequences

- A rounding call on a position is refused by the gate, not by the next reader.
  The live scan does not change: `R/` has no such site, so the ledger stays at
  59 casts, 27 guarded in place, 32 registered, and an entry is added only if a
  site appears.
- The false-positive direction is measured and bounded: `round()` on a derived
  quantity (`round(bp / 1e6 * n)`) is not reported, because the argument is
  arithmetic over a position, not the position.
- `dev/casts.yml` gains no entry from this change; the registry's stale check
  therefore has nothing new to say.
