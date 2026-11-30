# 0181 — A bind of nothing is the other spelling of a 0x0 answer

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (fifteenth), ZV241
- Builds on: ADR 0136 (an empty answer keeps its documented columns), ADR 0140,
  ADR 0171 (a gate that matches a spelling matches its whitespace), ADR 0177
  (a predicate is read as a call, not as one spelling)

## Context

`dev/check-empty-schema.R` fails on a top-level function in `R/` whose body
contains a bare `tibble::tibble()` without a ledger reason. That call is one
spelling of the 0x0 answer the family is about; it is not the only one:

```r
purrr::list_rbind(list())        # 0-column, 0-row tibble
dplyr::bind_rows()               # same
purrr::map_dfr(list(), identity) # same
```

None of them answers `NULL`. A body that builds a table with a bind and then
falls back on `is.null()` — or on `%||%` — cannot fire, because the empty build
is a table, not a missing one. The 0x0 answer travels on with its schema lost.

Measured on `5e9e8ba1` by adding the second spelling to the gate: the scan
named five functions.

| function | what the 0x0 answer did |
| --- | --- |
| `artefact_checks()` | `marker_artefact()` tests `!is.null(checks)`, so it wrote a **0-byte** `checks.csv` and named it in the manifest (`files$checks = "checks.csv"`) while a populated run writes the grade table's columns |
| `pcr_products_from_hits()` | `%||% empty_pcr_products()` never reached the 14-column schema; a no-hit scan answered `names()` = `character(0)` |
| `haplotype_variants()` | `linked` answered a 0x1 table with only `shared` — no `target`, `haplotype` or `linked` column — and the designers read `linked$linked` as `NULL` |
| `artefact_overrides()` | the `is.null(rows)` branch was dead (harmless, but the branch claimed a case it could not see) |
| `hit_tables_per_chrom()`, `exact_hit_table()`, `find_dcaps_enzymes()` | already correct: each tests `nrow()`/`ncol()` beside the `NULL` test |

The first three are real: two return a table whose columns are the contract, and
one writes a file the manifest names. The last group is the shape the fix
follows.

## Decision

1. **The gate reads the second spelling.** `dev/check-empty-schema.R` also
   reports a top-level function that keeps a `NULL` fallback on a value
   `list_rbind()`, `bind_rows()` or `map_dfr()` produced. A `%||%` directly on a
   bind is always reported; an `is.null(x)` is reported only when the bind that
   assigned `x` came earlier and the same block never tests `nrow(x)`,
   `ncol(x)` or `length(x)`. `rbind()` is not a bind here: base answers `NULL`
   for no rows, so the fallback does catch it.
2. **The roster is checked.** `dev/empty-schema.yml` gains a `fallbacks:` list
   beside `entries:`; an undeclared site, a stale row and a row without a reason
   all fail. Both rosters share one judge.
3. **The fix is `nrow()`, not a new sentinel.** `artefact_checks()` answers
   `NULL` when the bind has no rows (that is what its caller documents),
   `pcr_products_from_hits()` answers `empty_pcr_products()`, and
   `haplotype_variants()` answers `NULL` for `linked`. No signature changes.

## Consequences

- `marker_artefact()` no longer writes a headerless `checks.csv` for a solve
  with nothing gradeable, and its manifest does not name one.
- A no-hit in-silico PCR answers the documented 14 product columns.
- `haplotype_variants()$linked` is either `NULL` or a table with `target`,
  `haplotype`, `linked` and `shared`.
- The live scan after the fix: 5 empty answers / 5 registered, 0 dead NULL
  fallbacks / 0 registered. The gate's self-test names both spellings of the
  fallback (`%||%`, `is.null()`), the pipe form, and the `nrow()`-guarded body
  as a non-hit.
- Out of scope, named: a fallback keyed on a bind that is not a tidyverse bind
  (`rbind()` answers `NULL`, `data.table::rbindlist()` answers `NULL` with
  `fill = FALSE`), and a name reassigned after the test — the scan is
  name-based and reads the assignment before the test, not the value at run
  time.
