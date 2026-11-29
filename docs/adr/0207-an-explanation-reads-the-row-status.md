# ADR 0207 — An explanation reads the row status, and names a column it did not get

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV276
- Builds on: ADR 0205 (a summary of an evaluation reads the row status),
  ADR 0202 (a check that was not evaluated is not a failure)

## Context

ADR 0205 moved every summary of an acceptance table onto
`evaluation_row_status()`, because the table has two layouts: the current one
carries a three-valued `status`, and a legacy one carries only the logical
`pass`, where `NA` meant unknown. `plot_checks()` received that guard explicitly
(`R/marker_plots_map.R`):

```r
if (!"status" %in% names(chk)) {
  chk$status <- evaluation_row_status(chk)
}
```

`marker_explain()` is the readable view over the same table and is exported. Its
documentation accepts "a check table already returned by
`marker_design_checks()`", which includes a stored table written before
statuses existed. It read the status column directly:

```r
status <- as.character(chk$status)
rank <- match(status, c("fail", "unknown", "pass", "not_applicable"))
keep <- !is.na(rank) & status != "not_applicable"
chk <- chk[keep, , drop = FALSE]
```

Measured on a legacy table (`criterion`, `observed`, `limit`, `pass`, two rows,
one failed and one `NA`):

```
Warning: Unknown or uninitialised column: `status`.
Error in `chk[keep, , drop = FALSE]` at tidymarkers/R/marker_explain.R:47:3:
! Can't subset rows with `keep`.
✖ Logical subscript `keep` must be size 1 or 2, not 0.
```

`chk$status` is `NULL`, so `as.character(NULL)` is `character(0)`, `keep` is
`logical(0)`, and the row subscript refuses the table. The one visible diagnosis
is a tibble warning about a column the caller never promised to carry. A reader
with an older table gets no explanation and no reason.

Resolving the status exposed a second, quieter site in the same function:
`explain_reason()` reads `row$detail`, and a hand-built table without that column
warns `Unknown or uninitialised column: 'detail'` once per row. `%||%` cannot
help, because the warning comes from `$` before the `NULL` is replaced.

## Decision

`marker_explain()` declares the columns its view reads, once, at the entry
point:

- `status` is resolved through `evaluation_row_status()`, the one rule for both
  layouts; the resolved status is also what the returned table shows.
- `observed`, `limit` and `detail` are added as `NA` when the input table does
  not carry them. The viewer reads a value, a bar and a detail; a table without
  one has "nothing to show" there, which is `NA`, not a refusal.

The row set, ordering (`fail`, `unknown`, `pass`), reasons, and headline are
unchanged for a table that already carries every column.

## Consequences

- A legacy table is explained instead of refused: each row gets its status, its
  reason and the headline counts (`0 passed, 1 failed, 1 unknown`), and the
  caller sees no warning.
- `marker_artefact()` is the second caller: it explains `artefact_checks()`
  output, and an old solved object carries a pass-only evaluation. Such an
  object now writes `why.csv` with its unevaluated row as `unknown` instead of
  failing the write.
- A hand-built table without `detail` no longer emits a per-row tibble warning;
  its unknown rows explain as `not evaluated` with no parenthetical detail.
- The viewer reads what it was given, like `plot_checks()`. A future column it
  starts reading belongs in the same declaration loop; otherwise the contract
  grows the same silent per-row warning again.
