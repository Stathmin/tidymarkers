# 0183 — A gate that cites a test reads every spelling of the name

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (sixteenth), ZV243
- Builds on: ADR 0035 (a guard refuses a name; a hit test only reports one),
  ADR 0177 (a gate whose subject is read in one spelling), ADR 0180 (a gate's
  self-test must try the spelling its scanner does not know), ADR 0182 (a gate
  that counts the day's blockers asks for the day's row)

## Context

`dev/check-criteria.R` (ZW1) requires every `gate` / `check` criterion to be
exempt with a reason or backed by a fixture that names a real test
(`tests/testthat/helper-criterion-fixtures.R`). The citation is a string
`tests/testthat/file.R::test name`, and `zw1_citation_exists()` answered whether
that name is a header in the file. It read the header in one spelling only:

```r
headers <- regmatches(lines, regexpr('^test_that[(]".*"', lines))
headers <- gsub('^test_that[(]"|"$', "", headers)
```

A probe on a synthetic test file measured the gap: `test_that("bare")` was found,
while `test_that( "spaced")`, `testthat::test_that("qualified")`,
`test_that('single')`, a header wrapped across lines and a name holding an
escaped quote all answered "a cited test does not exist". The citation is a
`test_that()` header of this repo, and R gives the name in each of those
spellings; the gate was reading its own subject's spelling rather than the
subject.

No live citation used another spelling when this was found (1696 bare headers,
3 non-header `test_that(` mentions in prose, 0 qualified calls), so the gate was
green. The defect is that a rename into any of those spellings is a false red at
the pull-request gate — the same family as ADR 0177 and ADR 0180.

## Decision

1. **One reader for the name.** `zw1_test_names(file)` reads the file as one
   text, finds every `test_that(` call with a quoted first argument —
   single- or double-quoted, whitespace after the parenthesis, `testthat::`
   qualification, a header wrapped across lines, escaped quotes inside the name —
   and returns the unescaped names. `zw1_citation_exists()` calls it and answers
   by membership; the citation's file half is unchanged.
2. **The reader self-tests in the suite.** `test-falsifiable.R` writes a
   synthetic test file carrying each spelling and asserts the reader returns
   exactly those six names. The assertion is `setequal`, so a name the reader
   misses and a name it invents both fail.
3. **The live scan stays the proof.** The gate message is unchanged: 140
   registered criteria, 138 fixture-backed, 2 exempt, every citation resolves.

## Consequences

- A test renamed into any spelling R accepts keeps its citation green; the gate
  fails only when the test is really absent.
- The reader reads the whole file, not a line: a wrapped header is found, and a
  name containing `\n` would be compared with the newline as written.
- Out of scope, named: a `test_that()` reached through a local alias
  (`tt <- test_that`) or built from a variable is not seen — the ledger cites a
  literal header, and a citation's job is to point at one; a name assembled by
  `paste0()` is not a header a reader can match, and the fixture row is written
  as the literal string.
