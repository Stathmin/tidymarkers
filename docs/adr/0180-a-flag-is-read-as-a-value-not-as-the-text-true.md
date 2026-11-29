# 0180 — A flag is read as a value, not as the text `TRUE`

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (fourteenth), ZV240
- Builds on: ADR 0177 (a base-set predicate is read as a call, not as one
  spelling of it — the `ignore.case = TRUE` / `fixed = T` axis)

## Context

`dev/check-missing.R` (ZV18-ZV30) fails on a top-level function in `R/` that
drops a missing value in a reduction without a ledger entry. It decided that
the reduction drops by comparing the argument's source text:

```r
if (!is.null(rm_arg) && identical(paste(deparse(rm_arg), collapse = ""), "TRUE")) {
```

`T` is the same `TRUE` base reserves, and `sum(x, na.rm = T)` drops the missing
value exactly as `TRUE` does. Measured on `90dd0832` with probes in `R/`:

| probe | counted by the gate before |
| --- | --- |
| `probe_short <- function(x) sum(x, na.rm = T)` | no |
| `probe_one <- function(x) mean(x, na.rm = 1)` | no |
| `probe_named_short <- function(x) max(x, na.rm = T)` | no |

The gate printed `11 function(s) drop a missing value in 13 reduction(s)` and
named none of them. This is ADR 0177's second axis on a second gate: the scan
knows one spelling of its subject, and its self-test only tried that spelling,
so the hole was invisible to the gate's own proof.

## Decision

The `na.rm` argument is judged as a value. `flag_true()` reads the three
spellings R itself reads as true — the logical `TRUE`, the reserved name `T`,
and the numeric `1` — and rejects everything else, including the string
`"TRUE"` (text, not a flag) and `FALSE`/`0`. The self-test names
`dropped_short` and `dropped_one` as hits and `quoted_true` as a non-hit beside
the existing rows, so a future narrowing of `flag_true()` fails the gate's own
proof rather than passing silently.

## Consequences

- Live scan unchanged: `11` functions, `13` reductions, `11` ledger entries, no
  new site in `R/` at the time of the fix.
- The three probes now red the gate by name; the real scan is unchanged because
  no package function writes `na.rm = T`.
- `NA` in `na.rm` is neither true nor false for R (`sum(x, na.rm = NA)` errors),
  so it counts as no drop; naming it as a drop would report a body that cannot
  run.
- Out of scope: a flag held in a variable (`rm <- TRUE; sum(x, na.rm = rm)`).
  The scan is syntactic by design, the same limit `dev/missing.yml` states.
