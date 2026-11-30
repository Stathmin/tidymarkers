# ADR 0215 — A dead-code ledger reads definitions from the registry, callers from text

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0172, ADR 0214, ZV224, ZV283, ZV284

## Context

`dev/check-dead.R` reports a top-level helper that no other line of `R/` names.
Its roster of definitions came from a private line regex:

```r
hit <- grep("^[A-Za-z_.][A-Za-z0-9_.]*[[:space:]]*<-[[:space:]]*function", lines)
```

That recognises one spelling of a top-level binding. R accepts four: `name <-`,
`"name" <-`, a definition that begins on the line after `<-`, and `name =`. A
dead helper written in any of the other three never became a unit, so the gate
reported a smaller list than its own predicate claims. Measured on a probe file
with one orphan per spelling:

```text
$ Rscript dev/check-dead.R
  fail no body names plain_orphan(); remove it or register it in dev/dead.yml
fail: 1 dead-code problem(s)              # three orphans were invisible
```

The same line regex lived in `dev/check-empty-schema.R` and was removed there
under ADR 0214. The two files were the last readers of a unit that did not come
from `dev/template-code.R`.

## Decision

1. `dev/check-dead.R` sources `dev/template-code.R`; `defined_names()` and its
   regex are deleted. `unit_names()` keeps the gate's scope — top-level units
   only, no `parent/child`, no `<anonymous>`.
2. Callers stay textual. The gate counts mentions over `R/` with comments
   removed, which is a different question from "what is a unit", and the parsed
   tree cannot see `get("name")` or a discovery pattern literal.
3. `mentions()` escapes the whole name before building its pattern. A quoted
   binding may be an operator (`"%op%" <- function`), and the old `.`-only
   escape left `|`, `+` and `*` live inside a regular expression.
4. The self-test plants the three spellings the regex missed, and the comment
   self-test reads its units through the same helper.

## Consequences

- Live answer unchanged: `ok   8 uncalled helper(s), 8 registered with a
  reason; self-test passed`; no ledger row changed.
- Negative control: the four-spelling probe now fails on all four names instead
  of one.
- A dead helper can no longer hide behind the spelling of its binding; the
  question "what is a unit" is answered in `dev/template-code.R` for every gate.
- Cost: one extra parse of `R/` per gate run; the mentions scan is unchanged.
