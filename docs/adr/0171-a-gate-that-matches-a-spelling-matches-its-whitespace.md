# 0171 — A gate that matches a spelling matches its whitespace

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (eighth), ZV232
- Builds on: ADR 0136, ADR 0140, ADR 0141, ADR 0152 and ADR 0153 (an empty answer
  keeps its documented columns), ADR 0028 (a written record reads back), ADR 0167
  (a gate that reads one direction is not a gate)

## Context

`dev/check-empty-schema.R` looks for the 0 × 0 answer that the empty-schema
family exists to prevent. Its matcher was a fixed string:

```r
grepl("tibble::tibble()", b$text, fixed = TRUE)
```

A fixed string sees one spelling. The same call written with a space, or split
over two lines by a formatter, is the same 0 × 0 table and was invisible to the
gate:

```r
foo <- function(x) {
  if (!length(x)) return(tibble::tibble( )) # MISSED
}
bar <- function(x) {
  if (!length(x)) return(tibble::tibble(     # MISSED
  ))
}
```

No site in `R/` uses either spelling today (all five registered sites write the
call on one line), so the hole cost nothing yet — and that is exactly the state
a gate is for: the next site is written by someone who has not read this file.
The scanner's own self-test could not catch the hole either, because it probed
only the spelling the matcher already knew.

## Decision

The gate matches the call regardless of the whitespace inside its parentheses:

```r
grepl("tibble::tibble\\(\\s*\\)", b$text, perl = TRUE)
```

- `\s*` covers a space, several spaces, and a newline, so a call split by the
  formatter is the same call.
- The built-in self-test now carries three sites — the one-line spelling, the
  space spelling and the two-line spelling — and asserts that all three are
  found and that a populated `tibble::tibble(a = ...)` is not.
- The ledger is unchanged: the scan still finds the same five functions, each
  still registered with a reason. The change widens what the gate sees, not what
  it demands.

## Consequences

- A function that answers `tibble::tibble( )` or a line-split `tibble::tibble(`
  must now be registered in `dev/empty-schema.yml` like any other 0 × 0 answer.
- A self-test that probed one spelling of its own pattern would have passed
  through this hole; it now probes the spellings a formatter can produce. This
  is the same lesson as ADR 0167 in a smaller place: a gate that reads one
  spelling of its subject reads one direction of it.
- `Rscript dev/check-empty-schema.R` reports the same five answers, five
  registered with a reason, self-test passed.

## What this does not decide

- It does not make the scan structural. A table assembled through a variable,
  `rlang::exec()`, or an unqualified `tibble()` alias stays outside a textual
  scan. `NAMESPACE` imports no `tibble` symbol today, so the unqualified call
  cannot be written without a new import; adding one would be the moment to
  revisit this.
- It does not add `data.frame()` to the scan. The family's failure mode is the
  0 × 0 tibble whose `$column` reads `NULL`; a zero-row data frame keeps its
  columns, and no site answers one on an empty path.
- It does not normalise the whitespace between `tibble`, `::` and `tibble`.
  `tibble :: tibble()` is legal R and styler does not write it, so the gate
  stays with the spellings the tree's own formatter produces.
