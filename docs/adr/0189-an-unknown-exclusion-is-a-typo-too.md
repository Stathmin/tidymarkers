# ADR 0189 — An unknown exclusion is a typo too

- Status: accepted
- Date: 2026-11-29
- Related: [0188](0188-an-unknown-scheme-id-is-a-typo-not-a-design-failure.md),
  [0185](0185-a-name-filter-refuses-a-name-it-does-not-know.md), ZV249

## Context

`marker_tech()` takes four things that name a chemistry: `schemes`, `exclude`,
`costs` and `priors`. Three of them judge the names they were given:

- `costs`: ``"Unknown chemistry cost(s): %s. Known schemes: %s."``
- `priors`: ``"Unknown scheme(s) in `priors`: %s. See marker_schemes()."``
- `schemes`: refused later, at solve time, by `plan_schemes()` —
  ``"Unknown scheme(s) in the plan: %s; see marker_schemes()."``

`exclude` was the fourth and it judged nothing, because the one place that
would have caught the typo drops the id first:

```r
plan_schemes <- function(plan) {
  allowed <- plan$schemes
  if (is.null(allowed)) allowed <- per_locus_schemes()
  allowed <- setdiff(allowed, plan$exclude)      # the typo leaves here
  unknown <- setdiff(allowed, marker_schemes()$scheme)   # ...so it is never seen
```

Measured on `inst/extdata/example_region.fa`, `main` at ZV248:

| call | allowed schemes after `plan_schemes()` | message |
|---|---|---|
| `marker_tech(schemes = c("snp","hrm"), exclude = "hrm")` | `snp` | none (correct) |
| `marker_tech(schemes = c("snp","hrm"), exclude = "hrh")` | `snp, hrm` | **none** |
| `as_scheme_ids(c("snp","hrh"))` | — | none: `snp,hrh` comes back |

So "I excluded HRM" and "I misspelt HRM" produced the same silent plan, and the
plan then tried the chemistry the user meant to rule out. The failure is of the
ZV248 shape: a name the registry does not hold is read as a statement about the
set (`that scheme was never allowed`) instead of about the name.

## Decision

`marker_tech()` judges `schemes` and `exclude` against
`marker_schemes()$scheme` before the layer is built, with the message the other
two already use: ``"Unknown scheme(s): %s. See marker_schemes()."``

Both arguments are judged, although `schemes` was already refused at solve
time, because the call site is where the user can still fix the name; the solve
time refusal stays as the second line of defence for a plan built without
`marker_tech()`.

`as_scheme_ids()` keeps its permissive contract on purpose: it is the typed
bridge from a registry table (or a plain character vector) to ids, and its
documented job is the shape (no `NA`, no empty string), not membership. The
membership rule lives where the ids are used.

## Consequences

- A misspelt `exclude` aborts with the registry's name, and the allowed set has
  not been touched yet.
- `exclude` and `costs`/`priors` now refuse unknown names the same way, so the
  four arguments of `marker_tech()` have one rule between them.
- A plan that excludes a chemistry this build does not ship is now an error
  rather than a no-op. That was the only way to write such a plan, and it is
  the same trade `schemes =` already made; a portable plan lists ids from
  `marker_schemes()`, which includes every discovered `scheme_def_*()`.
