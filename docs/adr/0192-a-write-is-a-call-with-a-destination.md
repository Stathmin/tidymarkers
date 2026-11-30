# ADR 0192 — A write is a call with a destination

- Status: accepted
- Date: 2026-11-29
- Related: [0029](0029-an-output-writer-creates-its-files-not-writes-through-a-link.md),
  [0033](0033-a-cache-and-a-rendered-file-are-declared-names.md),
  [0035](0035-a-guard-refuses-a-name-a-hit-test-only-reports-one.md),
  0036, 0045, ZV29–ZV45, ZV255

## Context

ADR 0029 says a function that creates a file declares the name first, so a link
at that name is refused instead of followed. `dev/check-writers.R` (ZV45) makes
that rule a checked roster: a top-level function in `R/` that calls a write
primitive must call a guard, or be registered in `dev/writers.yml`.

The roster named the verbs: `writeLines()`, `write_csv()`, `saveRDS()`,
`ggsave()`, `file.copy()`, `zip()` and their siblings. `marker_patent_export()`
is the package's Word export, and it writes the draft through a different
spelling — a method dispatch that carries the file as an argument:

```r
print(doc, target = path)          # R/marker_patent.R:517, patent_docx_write()
```

`print()` was not on the roster, so `patent_docx_write()` was not a writer to
the gate at all. Measured on `main` at `1d046bff^`:

| gate | answer |
|---|---|
| `dev/check-writers.R` | `ok 35 writer(s), 27 guard in place, 8 registered` |
| same gate, planted `probe <- function(p) print(doc, target = p)` | `ok 35 writer(s)` — not reported |

The gate was not wrong about what it scanned; it scanned a name. The behaviour
was safe by luck of the caller (`marker_patent_export()` refuses a link at
`output` before the helper runs), but the ledger that is supposed to make the
whole family checked could not see this member, so any future `print(target=)`
or `cat(file=)` would have been green too.

A head is a verb, and R lets a function write a file under any verb. The
destination argument is the signal that a file is created: `print(doc)` writes
the console, `print(doc, target = path)` writes `path`; `cat("x")` writes
stdout, `cat("x", file = path)` writes `path`.

## Decision

`dev/check-writers.R` calls a call a writer when either

- its head is a roster primitive (unchanged; `write()` joined it, because a
  bare `write(x)` writes the file `data`), or
- it carries the destination argument named for its head, in
  `file_argument`: `print(target=)`, `cat(file=)`, `sink(file=)` and
  `align(output_file=)`.

The write is then reported under a token that names the argument
(`print(target=)`), so the ledger and the failure message say which spelling
was found. A call without the argument is not a writer, and the gate's
self-test names both sides — `print(doc, target = p)` and `align(...,
output_file = p)` are reported; `print(doc)` and `cat("x")` are not.

The roster stays a declared list, not a grep: a new verb that can write a file
needs a row in `file_argument` with a self-test case, the same way ADR 0109
makes a new RNG primitive a row in `dev/check-rng.R`.

`patent_docx_write()` is registered in `dev/writers.yml` with the reason the
rule asks for: its only caller, `marker_patent_export()`, declares `output`
before the call, so the helper cannot know the directory and must not declare
it a second time.

## Consequences

- The gate now sees 36 writers instead of 35; the one it adds is the one that
  writes the applicant's `.docx`.
- A writer spelled as `print(target=)`, `cat(file=)` or an aligner's
  `output_file=` can no longer pass unregistered.
- A verb whose destination argument R core adds later needs a row in
  `file_argument`. Until then it is outside the roster, exactly as an RNG
  primitive outside `rng_primitive` is.
- `write()` is a roster primitive rather than an argument pair: a bare
  `write(x)` writes the file `data` in the working directory, so the call is a
  writer whether or not it names `file=`.
