# 0185 — A name filter refuses a name it does not know

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (eighteenth), ZV245
- Builds on: ADR 0035 (a guard refuses a name; a hit test only reports one),
  ADR 0154 (`%in%` answers `FALSE` for an unknown, so an unknown is never an
  answer), ADR 0155 (an empty answer names its columns), ADR 0160 (a predicate
  that folds nothing is case-sensitive)

## Context

`marker_example(type = NULL)` filtered the bundled example table with
`ex$type %in% type`. Every measurement below is a live call on this tree:

| call | before | after |
|---|---|---|
| `marker_example("SNP")` | 6 rows | 6 rows |
| `marker_example("snp")` | **0 rows** | refused |
| `marker_example("SNPp")` | **0 rows** | refused |
| `marker_example(NA)` | **0 rows** | refused |
| `marker_example(character(0))` | **0 rows** | refused |
| `marker_example(1)` | **0 rows** | refused |
| `marker_example(c("SNP", "bogus"))` | 6 rows, `bogus` unnoticed | refused |

The table names four types (`SNP`, `MNP`, `insertion`, `deletion`); every other
spelling answered an empty tibble with the right columns, which is exactly the
shape ADR 0155 calls a valid empty answer — so nothing downstream could tell the
typo from a real "there are none". The lower-case spelling was not invented by a
user: `vignettes/reading-results.Rmd` taught `marker_targets(marker_example("snp"))`
inside an `eval = FALSE` chunk, so the vignette's own example answered no
targets.

Two symptoms followed, both measured. `marker_targets()` on that frame answers an
empty target list silently, and `marker_solve()` then stops with
`The plan has no targets; add them with marker_targets() or name a `region`.`,
which blames the call the reader did make. Neither message names the misspelt
type, because by then the spelling is gone.

`dev/check-case.R` does not see this: it reads base-letter predicates over
`ACGTN`, not name filters. No gate in the tree asks a filter of a *name column*
to refuse a name it cannot match.

## Decision

1. **A `type` that names no bundled type is refused before the filter runs.**
   The guard reads the table's own `type` column, so it cannot drift from the
   data it protects: `known <- unique(ex$type)`.
2. **The guard refuses an `NA`, a zero-length vector and a non-character
   argument too.** All three were silent 0-row answers, and all three mean the
   caller did not name a type. `%in%` maps every one of them to `FALSE`
   (ADR 0154), so the test is `is.na(match(type, known))`, not `%in%`.
3. **The message names the types that exist**, because the caller's spelling is
   the thing that was wrong: `` `type` must name an example target type: SNP,
   MNP, insertion, deletion. ``
4. **Case is not folded.** The bundled names are the capitalised ``"SNP"`` /
   `"MNP"` and the lower-case `"insertion"` / `"deletion"`, so a fold would have
   to guess which of two spellings is "the" name; refusing sends the reader to
   the message, which lists the exact strings.
5. **The vignette is corrected to `"SNP"`** — the code that taught the spelling
   is part of the defect, not an outside witness to it.

## Consequences

- A misspelt `type` fails at the call that misspelt it, naming the allowed
  strings, instead of at `marker_solve()` naming a missing target list.
- `marker_example()`'s documented contract grows one sentence (`@param type`):
  a spelling that names no bundled type is refused.
- The filter after the guard keeps `%in%`, which is safe there: every element
  has just been matched against the same vector, so an unknown can no longer
  reach it.
- Out of scope, named: the other `%in%` filters in `R/` select internal labels
  (`kind`, `role`, `label`) that no user spells, so they are not this family; and
  a filter over a *free-text* column (`gene`, `id`) keeps answering 0 rows,
  because "nothing matched this gene" is a real answer there.
