# ADR 0216 — A declared roster of reductions is judged in both directions

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0130, ADR 0133, ADR 0190, ADR 0214, ADR 0215, ZV240, ZV285

## Context

`dev/check-missing.R` reports a top-level function that drops a missing value in
a reduction (`sum(x, na.rm = TRUE)`) without a ledger entry. The scan judges a
call only when its head is in a declared roster:

```r
reduce_primitive <- c(
  "sum", "min", "max", "mean", "median", "prod", "any", "all",
  "pmin", "pmax", "sd", "var"
)
```

and `na_rm_arg()` returned `NULL` for every other head. A reduction outside the
roster — `range(x, na.rm = TRUE)`, `stats::quantile(x, na.rm = TRUE)` — was
therefore invisible, and the header could only ask a reader to keep the roster
current. That is the same shape as ZV283 and ZV284: a gate whose predicate is
narrower than the claim in its own name.

Measured on the live tree: every `na.rm` call head in `R/` today is already in
the roster (`any`, `max`, `min`, `all`, plus one `rlang::exec()` documented as
outside the scan), so the gap was latent, not live. A probe file with
`probe_range <- function(x) range(x, na.rm = TRUE)` confirms it: the gate before
this change names no such function, and the patched gate reports
`probe_range (range)`.

## Decision

The walk collects two rosters in one pass. A head in `reduce_primitive` that
drops a missing value is a declared drop, judged against `dev/missing.yml` as
before. A head outside the roster is a finding of its own:

> reduction outside the roster (add it to reduce_primitive, or drop the NA)

A new reduction therefore cannot arrive unjudged. Adding it to the roster is the
affirmative answer; keeping the `NA` is the safe one.

`rlang::exec()` is the one head the syntactic scan cannot judge, because the
reduction is chosen at run time. It is named in `rm_dispatch` with the site in
the header, so the exemption is a written decision, not an omission.

The scan still stops at a nested `function` and still reads a template's braced
spans as code (ADR 0190).

## Consequences

- The gate's pass line states the out-of-roster count, so a silent roster gap
  would show as a number that stopped matching the roster.
- The self-test plants `range_drop`, `quantile_drop` (namespaced), `exec_drop`
  and `range_kept`, and asserts that registering the declared drops isolates the
  out-of-roster finding — a scanner that stopped reporting `outside` fails.
- A future reduction with `na.rm` costs one roster line plus its ledger entry,
  which is the same cost as a new declared drop.
