# ADR 0197 — A gate that reads a registry parses its directives, not their spelling

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0183, ZV263

## Context

`NAMESPACE` is R code, and R's namespace loader parses it: `parseNamespaceFile()`
accepts `export(foo)`, `export (foo)`, a directive wrapped over several lines,
quoted names (`export("foo")`) and qualified S3 generics
(`S3method(vctrs::vec_cast, marker_criteria.marker_criteria)`). Seven dev gates
read the same file with their own line-based regexes instead:

| gate | reader |
| --- | --- |
| `dev/check-user-api.R` | `grep("^export\\(")` + `sub("^export\\((.*)\\)$")` |
| `dev/check-dead.R` | the same rule in `exported_names()` |
| `dev/check-docs.R` | `regexec` on `^export\\(` and `^S3method\\(` |
| `dev/check-formals.R` | `exported_plain()` |
| `dev/audit-deps.R` | `^importFrom\\(` / `^import\\(` |
| `dev/graphify-faithfulness.R` | `^export\\(` |
| `dev/graphify-health.R` | `^export\\(` + `^S3method\\(` |

The regexes answer the spelling that happens to be in the file today, not the set
of directives R will honour. A wrapped directive yields the bogus name `export(`
and hides every name it carries; a space before `(` hides the export; a quoted
name keeps its quotes in some readers and is dropped in others.

Measured with the directives R's loader accepts, through the old rule and the new
reader:

| directive | old rule | `namespace_directives()` |
| --- | --- | --- |
| `export(foo)` | `foo` | `foo` |
| `export (bar)` | missed | `bar` |
| `export(` / `  baz` / `)` | `export(` | `baz` |
| `export("quoted")` | `quoted` | `quoted` |
| `S3method(print, foo)` | `print.foo` | `print.foo` |
| `S3method (print, "baz")` | `S3method (print, baz)` | `print.baz` |

The failure mode is silent in both directions: an export the regex misses is
reported as a stale CSV row or as a dead function, and a bogus `export(` name is a
stale row too — the gate fails with a name no one can find, or passes a file it
should reject, depending on which side of the comparison it lands.

## Decision

1. `dev/namespace-read.R` is the one reader. `namespace_directives(code)` parses
   the lines and dispatches on the call's head; `namespace_file(path)` reads the
   file. It returns `exports`, `s3` (`generic.class`, with a `pkg::` prefix kept
   exactly as written because the user-api CSV keys those methods that way),
   `s3_generic`, `s3_class`, `imports` and `import_from`.
2. Every gate above sources that file and uses those answers; a gate keeps no
   line regex for `NAMESPACE`.
3. `dev/check-user-api.R` carries the self-test: a probe NAMESPACE with each
   spelling above, so the reader's contract is asserted on every gate run.

## Consequences

- All seven gates answer the same numbers on the live tree (215 exports, 54 S3
  methods, 1 `importFrom`), unchanged from before the reader: this is a coverage
  fix, not a behaviour change.
- The proof of the fix is the negative control: the old rule misses `bar` and
  `baz` and invents `export(` and `S3method (print, baz)`; the reader answers
  what `parseNamespaceFile()` answers.
- A future directive spelling R accepts and the reader does not is a defect in
  one file, not in seven, and the self-test in `check-user-api.R` is where the
  next spelling gets planted.
- The reader parses, so a syntactically broken `NAMESPACE` now fails loudly in
  the gate that reads it — the same way `R CMD check` would fail.
- The rule is not about `NAMESPACE` alone: an R binding may name itself with a
  string, `"+.marker_plan" <- function(e1, e2)`, and the shared unit registry in
  `dev/template-code.R` filed that definition as `<anonymous>` for every gate
  that reads it. The registry and `check-user-api.R`'s formals reader now take
  the string form as the name (ZV264); the live counts are unchanged (1 668
  units, 0 `<anonymous>`) because the only such definition in `R/` is an S3
  method.
