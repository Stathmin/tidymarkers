# ADR 0213 — A constant set is named by the name the assignment binds

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0197, ADR 0200, ZV217, ZV264, ZV282

## Context

`dev/check-case.R` catches a base test written without case folding
(`x %in% c("A", "C", "G", "T")`). When the set is named rather than spelled at
the call site, the gate follows the name: `BASES <- c("A", "C", "G", "T")` in
`R/` or inside a body makes `x %in% BASES` a hit. Two readers build that map —
`base_constants()` for a body-local assignment and `r_constants()` for a
package-level one — and both required a bare symbol on the left-hand side:

```r
if (identical(call_name(expr), "<-") && length(expr) == 3L && is.name(expr[[2L]])) {
```

R binds a quoted left-hand side to the same name: `"BASES" <- c("A", "C", "G",
"T")` creates `BASES`, and `x %in% BASES` then runs. The guard skipped it, so
the constant was absent from the map and the predicate was never judged —
measured on the live functions before the change:

```text
$ Rscript -e 'q <- parse(text = "\"BASES\" <- c(\"A\", \"C\", \"G\", \"T\")")[[1L]]; base_constants(q)'
list()
```

The gate stayed green because no R/ file binds a base set that way today. Same
family as ADR 0197 and ADR 0200: a gate asked for the spelling it expected
instead of the name the code binds. It differs from ZV264 in direction — there
the unit *name* was lost, here the unit's *value* is lost, and the predicate
that reads it goes unchecked.

## Decision

1. `bound_name(lhs)` beside `call_name()`: a bare symbol or a one-element
   character literal is the bound name, anything else is `""`.
2. `base_constants()` and `r_constants()` read the left-hand side through it, so
   a quoted and a bare binding enter the map under one key.
3. The self-test plants both spellings: a body-local
   `"LOCAL" <- c("A", "C", "G", "T")` must be reported as a hit, and a
   package-level `"FILE_BASES" <- c(...)` in a temporary file must be read by
   `r_constants()`.

## Consequences

- Live answer unchanged: `ok   18 function(s) test a base case-sensitively in
  19 predicate(s), 18 registered with a reason; self-test passed`.
- A quoted base-set binding now reaches the map, so a predicate over it is
  judged instead of passing silently.
- `bound_name()` is the one place the question "what does this assignment bind"
  is answered in this gate; the next reader of a constant uses it.
- Cost: one extra `is.character()` test per assignment, no extra parse.
