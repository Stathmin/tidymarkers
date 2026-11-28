# ADR 0119 — A dead-code audit counts calls, not words

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0080 (the gate checks the day's run metrics),
  ADR 0111 (the cast gate names `bp`)

## Context

`dev/audit-deps.R` reported an internal function as dead when its name appeared
nowhere in the tree. "Appeared" was a token count over the raw source text:

```r
mentions <- table(tokens_of(called_text))  # strsplit on non-identifier chars
```

A planted probe showed the hole. A function whose only mention was a comment
passed the audit:

```r
# audit_probe_comment_only is named in this comment, and nowhere else
audit_probe_comment_only <- function() 2
```

`Rscript dev/audit-deps.R` printed `ok: dependency and function surface is
consistent`. The audit could not see dead code that a comment, a message or a
vignette sentence happened to name — the exact case a vulture-style report is
for. The miss is silent: the report says "0 dead functions", which reads as a
measured fact.

The same count served the `importFrom` check, so a symbol named only in prose
counted as used.

## Decision

- A reference is parsed R code, not a word in the text. `walk_symbols()` walks
  the `parse()` tree and collects `is.symbol()` nodes; comments are gone (the
  parser drops them) and string literals are data.
- A glue/cli brace is code. `"{f(x)}"` runs `f`, and the package reports its
  diagnostics that way (`glue::glue()`, `abort_msg()`), so every balanced
  `{...}` group inside a string is parsed and walked too. Text outside the
  braces stays data: `"f is prose"` does not count.
- A vignette's prose is not a call; only its fenced `{r}` chunks are parsed.
- The definition itself is one reference, subtracted as before, so a function
  with no other mention is dead.
- `--self-test` pins the three rules on a temporary file (comment, prose,
  glue brace) and exits non-zero without them, the way `dev/check-casts.R`
  pins its roster.

## Alternatives rejected

- **Strip comment lines before counting.** The old script already dropped whole
  comment lines, and the probe still passed: a trailing comment or a message
  string is enough. Stripping more text keeps the same class of miss.
- **Count only call position (`f(`).** A function passed as a value
  (`purrr::map(x, helper)`) would be reported dead, which is worse: a false
  positive deletes live code.
- **Whitelist the four dynamic hits (`index_arg()`, `trace_schema_label()`,
  `snp_label()`, `ingest_registry_columns()`).** All four are real calls inside
  glue braces; a ledger of exceptions would hide the next one instead of
  teaching the walker about braces.

## Consequences

- The audit's "0 dead functions" now means "no internal function is called from
  nowhere in code, tests, scripts or vignette chunks".
- `getExportedValue()`, `requireNamespace()`, NSE columns and S3 dispatch stay
  invisible, as the header says; the report is still "look here".
- `--self-test` runs in no gate step yet; it is the script's own contract, as
  the cast and writer rosters keep theirs.

## Verification

- `Rscript dev/audit-deps.R --self-test` — 4 rules pass: a comment mention is
  not a call, a definition is one reference, a glue brace is a call, prose in a
  string is not.
- Planted probes in `R/`: comment-only and never-mentioned functions are
  reported dead; a function called only from `glue::glue("v {f()}")` is not.
- `Rscript dev/audit-deps.R` — 32 `Imports`, 25 `Suggests`, 1047 functions,
  0 unused imports, 0 dead internals; the same four documented delegating
  bodies remain under `--strict`.
