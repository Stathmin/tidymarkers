# ADR 0214 — A gate that judges a unit reads the shared registry

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0197, ADR 0200, ADR 0201, ADR 0204, ZV264, ZV269, ZV281, ZV283

## Context

`dev/check-empty-schema.R` decides which functions may answer a bare
`tibble::tibble()` and which may keep a `NULL` fallback on a `list_rbind()`
result. It found its subject with a private line regex:

```r
starts <- grep("^[A-Za-z_.][A-Za-z0-9_.]*[[:space:]]*<-[[:space:]]*function", lines)
```

That accepts exactly one spelling of a top-level definition. R accepts four:
a bare name, a quoted name, a definition that begins on the line after `<-`,
and `name = function`. The other three were invisible, so a function written
that way could answer a 0x0 table or keep a dead `NULL` fallback with the gate
green. Measured on a probe file with one function per spelling, gate before the
change:

```text
$ Rscript dev/check-empty-schema.R          # R/probe.R: four spellings
  fail undeclared 0x0 answer: plain_empty()
fail: 1 empty-schema problem(s)             # quoted, split and `=` are silent
```

This is the case ADR 0200 (ZV269) already decided for `check-formals.R`: a gate
that judges a unit reads `dev/template-code.R`, and a private unit reader is a
second answer to the same question. `check-empty-schema.R` was written after
that decision and still carried a copy, so the defect came back one file over.

## Decision

1. `dev/check-empty-schema.R` sources `dev/template-code.R` and judges
   `r_definitions()`; its private `function_blocks()` line reader is deleted.
2. Scope is unchanged: top-level units only (`parent/child` filtered), and an
   `<anonymous>` unit stays outside the roster because no ledger row could name
   it. A nested definition is judged under its parent's name, as before.
3. The self-test plants each spelling the registry accepts — `"quoted" <-`,
   `name <-` continued on the next line, `name =` — and a nested helper, on both
   rosters (0x0 answers and dead `NULL` fallbacks).

## Consequences

- Live answer unchanged: `ok   5 empty answer(s), 5 registered; 0 dead NULL
  fallback(s), 0 registered; self-test passed`; no ledger row changed.
- Negative control: the same probe file now fails on all four spellings, naming
  each one, instead of only the bare one.
- The gate reads the same parse as `check-formals.R`, `check-casts.R`,
  `check-missing.R`, `check-case.R`, `check-handrolled.R` and
  `check-mcp-parity.R`; a new spelling accepted by the registry reaches all of
  them at once.
- Cost: one parse of `R/` per gate run (already paid by six other gates); the
  gate no longer re-parses each block it found by text.
