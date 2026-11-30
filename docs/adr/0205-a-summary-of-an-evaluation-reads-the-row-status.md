# ADR 0205 — A summary of an evaluation reads the row status, not the pass column

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV274
- Builds on: ADR 0202 (a check that was not evaluated is not a failure),
  ADR 0154 (`%in%` maps an unknown to `FALSE`)

## Context

ADR 0202 fixed one reader of the acceptance-check table — `marker_risk()` — and
named the family: a two-valued test applied to a three-valued answer. The shared
resolver is `evaluation_row_status()`; it reads a `status` column when the table
has one and folds a legacy logical `pass` (`NA` was unknown) when it does not.

Three more readers still asked the stored column directly, and all three
summarized a whole evaluation rather than one row:

1. `design_kasp_markers()` writes a per-locus verdict row from
   `marker_design_checks()`:

   ```r
   n_fail = sum(!chk$pass)
   verdict = if (all(chk$pass)) "pass" else "warn"
   note = paste(chk$criterion[!chk$pass], collapse = "; ")
   ```

   The constructor stores `pass = status == "pass"`, so every `unknown` row is
   `FALSE` and `!FALSE` is `TRUE`. Measured on a genome-only KASP design with
   `variants = NULL` (four rows unevaluated: three footprint counts and
   `AS 3' mismatch base pair`): the row reported `n_fail = 2` and named the
   unevaluated mismatch criterion in `note` beside the one real `AS GC`
   failure, while `evaluation_verdict()` on the same assay answered `doomed`
   from the real failure only and `evaluation_row_status()` called the other
   row `unknown`.

   With the failure absent, the same arithmetic turns a fully untested locus
   into `verdict = "warn"` — a claim of a test that ran. A legacy table with
   `pass = NA` reaches `if (NA)` and is caught by the surrounding
   `tryCatch` as `verdict = "error"`, which reads as "the design threw".

2. `plot_checks()` draws every row of an assay's evaluation and documents
   that a row which was not evaluated is drawn neutral. Its fallback for a
   table without a `status` column was

   ```r
   chk$status <- dplyr::if_else(chk$pass, "pass", "fail")
   ```

   `if_else()` is stricter than `ifelse()` and returns `NA` for `NA`, but the
   drawing rule below it maps anything not `pass`/`unknown`/`not_applicable`
   to `"broken"`, and `case_when()` sends a `NA` condition to the default
   branch. Measured on a two-row legacy table (`pass = NA`, `pass = TRUE`):
   the first row became `NA` and was drawn `broken` — red — while
   `evaluation_row_status()` answers `unknown` for it.

3. `marker_print_duplex()` printed the compatibility stage of a pairing with
   the same legacy fallback, then labelled only `fail` and `not_applicable`:

   ```r
   st <- if ("status" %in% names(x$compatibility)) {
     as.character(x$compatibility$status)
   } else {
     ifelse(x$compatibility$pass, "pass", "fail")
   }
   bad <- x$compatibility$gate[st == "fail"]
   unknown <- x$compatibility$gate[st == "not_applicable"]
   ```

   A legacy `pass = NA` became `NA` in `st`, and the logical `NA` index
   selected an `NA` gate name, so the line read `compatibility: failed NA`. A
   table that does carry statuses but has a row nobody evaluated was neither
   `fail` nor `not_applicable`, so the print fell through to
   `compatibility: ok`. Measured on a two-gate table (`unknown`/`pass`, then
   `NA`/`TRUE`): before the change `ok` and `failed NA`; after it
   `not evaluated gate_duplex_targets` for both. The line therefore claimed a
   pass exactly where the table said nothing was measured, and a phantom
   failure where it said nothing was measured at all.

## Decision

A summary of an evaluation resolves its rows with the shared
`evaluation_row_status()`, exactly as `evaluation_verdict()` and
`marker_risk()` do. No reader re-derives the three-valued status from `pass`.

- `design_kasp_markers()` counts `n_fail = sum(status == "fail")` and adds
  `n_unknown = sum(status == "unknown")`. The verdict is `"warn"` when a check
  really failed, `"unknown"` when none failed but some were not evaluated, and
  `"pass"` only when every row passed. `note` names failed criteria plainly and
  unevaluated ones with the prefix `not evaluated: `. An all-pass row carries
  `note = NA`, not the empty string a zero-length `paste()` produces.
- `plot_checks()` takes `status` from the shared resolver when the table has no
  `status` column, so a legacy `NA` row is `unknown` and draws neutral, as its
  documentation already promised.
- `marker_print_duplex()` takes both layouts through the same resolver and
  names `unknown` beside `not_applicable` as `not evaluated`, so neither
  layout can print `compatibility: ok` for a gate that was not tested.

`unknown` is not a warning: a warning says something happened, `unknown` says
nothing was measured. The two keep separate words, as in ADR 0202. An assembly
warning on an `unknown` row still appends to `note`, but does not upgrade the
verdict to `"warn"`.

## Consequences

- The batch report and `evaluation_verdict()` no longer disagree about the same
  assay, and the batch table gains one column (`n_unknown`) whose meaning is the
  same as in `marker_risk()`.
- `verdict` gains one value. `as_marker_solved()` already keeps only
  `"pass"`/`"warn"` rows, so a partly evaluated locus is not handed back as a
  solved marker — it was not proven one.
- Any future summary of an evaluation table has one rule to follow. A reader
  that wants "did everything pass" (the exported `passes_all()`) still reads
  `all(pass)`, because its documented answer is the two-valued one; the rule
  here is about summaries that report per-row outcomes.
