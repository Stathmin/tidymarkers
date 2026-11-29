# ADR 0191 — A ledger entry must still be about something

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0172, ADR 0183, ZV233, ZV243, ZV245, ZV253

## Context

Every roster in `dev/` is checked in both directions: `check-casts`,
`check-missing`, `check-case`, `check-writers`, `check-dead`,
`check-empty-schema`, `check-formals` and `check-rng` all fail when an entry
"no longer has a site". `check-handrolled` checked one direction only.

Measured on `main` at `eeab62ec`, with two rows appended to
`dev/handrolled.yml`:

| row | subject | gate answer |
|---|---|---|
| `symbol: zz_probe_interpolation`, `status: justified` | a function that does not exist | `ok 9 registered hand-roll(s); 7 heuristic hit(s) all registered` |
| `symbol: as_scheme_ids`, `status: justified` | a real function that matches no heuristic | same `ok` |

The gate exited 0 both times. A `justified` row is what a reader consults before
believing the hand-roll must stay, and it is what `dev/graphify-handrolled.R`
turns into a `supersedes` edge: an entry whose subject is gone keeps a reason
nobody can read, and the graph claims `Biostrings::complement` replaced a
function it never saw.

The same file had a second gap on the same axis: it ran no self-test. Every
sibling gate passes one on every run, so a scanner that stopped matching is
named instead of answering "all registered" over a tree.

## Decision

`check_handrolled()` judges the claim, not only the hit:

- a `justified` or `todo` row whose `symbol` is not a function in `R/` fails with
  `hand-roll entry names no function`;
- a `justified` row whose symbol matches no heuristic fails with
  `justified entry no longer covers a hand-roll`;
- a `replaced` row with an empty `replacement` fails with
  `replaced entry names no replacement`, because that status exists to name what
  took over.

`replaced` is exempt from the first rule: its symbol is supposed to be absent,
and that absence is already checked.

The gate now runs a synthetic self-test on every call: one clean ledger and one
probe per failure mode above, including an unregistered hit and a `todo` symbol
that still exists. The fixtures are built in the script, so they cannot drift
with `R/`.

## Consequences

- A justified hand-roll that a later refactor removed, or rewrote to use the
  installed package, now fails the gate instead of keeping a stale reason and a
  false `supersedes` edge.
- A `replaced` row cannot be a claim with no content.
- The gate's scanner is exercised on every run, so the seven current rows are
  not the only evidence that it works.
- Cost: a new justified row must be added together with the code that matches a
  heuristic. That is the same cost the other rosters already charge.
- Not covered: a heuristic that matches a rewritten body under a *different*
  pattern still passes, because the pattern list is deliberately narrow
  (ordinary loops and `sum()` are not hits). A row that is right about the
  symbol and wrong about which pattern it covers is not detected; the reason
  text is prose, not a checked field.
