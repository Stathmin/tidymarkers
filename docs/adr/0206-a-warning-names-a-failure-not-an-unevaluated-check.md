# ADR 0206 — A warning names a failure, not an unevaluated check

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV275
- Builds on: ADR 0205 (a summary of an evaluation reads the row status),
  ADR 0202 (a check that was not evaluated is not a failure),
  ADR 0154 (`%in%` maps an unknown to `FALSE`)

## Context

ADR 0205 fixed the summaries that read an evaluation table by its stored `pass`
column, and listed three sites. One more reader of the same table was left out
because it reads only the *ungated* subset:

```r
ungated <- KASP_UNGATED_CHECKS(scheme)
hit <- !out$evaluation$pass & out$evaluation$criterion %in% ungated
bad <- out$evaluation$criterion[hit]
```

`assemble_kasp_assay()` computes the in-silico PCR and the ideogram after the
pair is chosen, then warns if one of the criteria the selection does not gate
failed. Its table is the same three-valued one: `marker_evaluation_table()`
stores `pass = marker_check_pass(status)`, so an `unknown` row is `FALSE` and
`!pass` is `TRUE` for it. A check nobody ran was therefore named as a failed
structural/specificity screen.

Measured by making the in-silico PCR fail the way an engine error does
(`assay_pcr_products` raising, genome present, `variants = NULL`):

```
WARNING: in-silico PCR failed: engine down
WARNING: genome ideogram failed: engine down
WARNING: The chosen assay fails structural/specificity checks: in-silico PCR (REF 1 / ALT 0); off-target exact primer hits (n).
ℹ Selection does not gate these yet - inspect assay$evaluation and consider a trade-off.
```

Both named rows have `status = "unknown"` and `observed = NA`; neither was
evaluated. The same arithmetic also names a `not_applicable` row as a failure
for a scheme where the criterion does not apply. The warning says "the chosen
assay fails" about checks that measured nothing.

The `bad` vector itself is sound when it holds a real failure, so only the
predicate is wrong, not the message or its placement.

The same read survived in the design-search animation. `design_search_frames()`
draws the final frame from the acceptance table:

```r
failed <- checks$criterion[!checks$pass]
detail = if (length(failed)) paste("failing:", ...) else "all criteria met - ready to order"
```

Measured on an assay whose footprint columns were not observed (`as_n_3p = NA`,
`as_dropout = NA`): the row was listed under `failing:` although its status was
`unknown`, while `sum(checks$pass)` in the headline counted it as not passing.
When every real check passed, the detail went the other way and printed
`all criteria met - ready to order` with an unevaluated check in the table.

## Decision

The failures an assembly warning may name are resolved from the row status, as
in ADR 0205. `ungated_failures(ev, scheme)` returns the criteria whose status is
`fail` and which the scheme's selection does not gate; `assemble_kasp_assay()`
warns on that vector only.

- A row with status `unknown` or `not_applicable` is not named and does not
  trigger the warning. "Not measured" is not "failed" (ADR 0202).
- A real failure still warns exactly as before, with the same text and the same
  per-scheme exclusion (`KASP_UNGATED_CHECKS()`), so C10 is unchanged.
- The resolver lives beside the ungated set it reads, in `marker_criteria.R`,
  because the scheme filter and the status filter are two halves of one
  question.
- `design_search_frames()` resolves the same status. Its final frame names
  `failing:` only for `fail`, names `not evaluated:` for `unknown`, and prints
  `all criteria met - ready to order` only when every row passed. A frame with
  both prints both, separated by `|`. Its headline reports the unevaluated
  count as its own number (`24 / 28 acceptance checks pass, 4 not evaluated`),
  so the tally cannot be read as four failures.

## Consequences

- A failed in-silico PCR no longer produces a second, false claim about the
  specificity screen; the PCR failure has its own warning already.
- The warning can be silent while an ungated check is unknown. That is the
  documented three-valued policy: `evaluation_verdict()` and the stored
  `status` column carry the unknown outcome; the warning is only for failures.
- The animation no longer says `ready to order` for an assay with an
  unevaluated check, no longer puts one in its failure list, and its headline
  no longer leaves the unknown rows to be read as failed checks.
- Any future reader of an evaluation table has the shared resolver to call;
  `ungated_failures()` is the second one that adds a scheme filter to it.
