# ADR 0190 — A template carries code the gates cannot see

- Status: accepted
- Date: 2026-11-29
- Related: [0068](0068-a-position-column-is-whole-in-its-spelling.md), ADR 0081,
  ZV96–ZV104, ZV110, ZV238, ZV250

## Context

`glue` and `cli` evaluate the R inside `{...}` at run time. To the syntax tree
that every gate in `dev/` reads, that R is a string constant, so a rule written
in a message is not checked:

```r
msg <- glue::glue("marker starts at {as.integer(x$pos)}")
```

`as.integer()` there truncates `10.9` to `10` exactly like the casts ZV96–ZV104
closed, and no gate reported it. Measured on `main` at `a62e8147`, with one
planted probe file in `R/`:

| probe in the template | gate | answer |
|---|---|---|
| `as.integer(x$pos)` | `dev/check-casts.R` | `ok 59 casts, 27 guarded, 32 registered` |
| `sum(x, na.rm = TRUE)` | `dev/check-missing.R` | `ok 13 reductions, 11 registered` |
| `intersect(toupper(x), c("A","C","G","T"))` | `dev/check-case.R` | `ok 19 predicates, 18 registered` |

All three exited 0. The gates were not wrong about what they scanned; they
scanned a string. The same blindness produced 24 false "assigned but may not be
used" findings from `codetools::checkUsagePackage()`, every one of them a
variable read only inside a `{...}` span — which is also why no gate runs
`codetools`: its output needs a reader that knows about templates first.

## Decision

`dev/template-code.R` is the single reader of template code:
`template_code(call)` returns the parsed expressions of the braced spans of a
`glue`/`cli` call's string arguments, `{{`/`}}` excluded.

Gates that judge code call it at the node they already walk, so a rule inside a
template is judged by the same rule as a rule beside it. Wired today:
`dev/check-casts.R` (a position cast in a message must be guarded or
registered).

The reader is deliberately static and narrow:

- Only a string *constant* is a template. `glue(msg)` and `glue("...", .envir =)`
  are out of reach of any reader that does not run the code, and are not
  claimed.
- Only the heads in `template_heads` are read; `paste0("{...}")` is literal.
- A span that does not parse is skipped: `cli` markup such as `{.code x}` is
  prose as often as it is code (`{.code marker_genome(bsgenome = )}` is a
  usage example), and both `glue` and `cli` abort on a genuinely broken span at
  run time.

## Consequences

- A position cast a user reads in a message is now gated like one they never
  see; `check-missing` and `check-case` took the same one-line hook (ZV251), and
  the three gates' counting is unchanged by it (59 casts, 11 missed-value
  functions, 18 case predicates).
- `codetools::checkUsage()` becomes a usable gate: `dev/check-unused.R` (ZV252)
  subtracts the names a body reads in its templates and requires a
  `dev/unused.yml` row for what is left. On the tree it reports zero, and a
  planted `a <- 1` with no reader is caught by name.
- `dev/template-code.R` is a library, not a gate: it changes no exit code on
  its own, and a gate that forgets to call it is not caught by anything. The
  self-test in each wired gate is the guard. It also holds the shared
  `collect_units()`/`r_functions()` body walker, because the ZV222 numbering fix
  had reached `check-case` alone and the three gates were drifting.
- The regex-and-braces reading of a string cannot know whether a span is
  rendered or merely described. A span written as an example still counts as
  code; the caller's ledger is where that disagreement is recorded. The same
  coarseness applies to the unused reader: it subtracts by name inside a unit,
  so a dead `x` beside a template reading a different `x` is excused.
