# ADR 0120 — An enzyme cut offset is whole in its spelling

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0068 (a position column is whole in its spelling),
  ADR 0045 (a position is a whole number before the cast),
  ADR 0109/0111 (the cast gate names every spelling of a position)

## Context

The cast gate (`dev/check-casts.R`) and ADR 0068 close the rule for every name
a genomic position can be written with: `pos`, `start`, `end`, `bp`, `offset`.
A restriction enzyme's `cut` is the same kind of value — the top-strand offset
of the cut from the site's first base — and it is read from a **caller's
table** through the exported `enzymes =` argument of `caps_fragments()`,
`find_caps_enzymes()`, `find_dcaps_enzymes()` and `design_caps_marker()`.

Neither reader judged it:

```r
caps_operative_enzymes(): key <- paste(enzymes$site, as.integer(enzymes$cut))
caps_fragments():        cut_at <- sort(unique(starts + as.integer(cut)))
```

Measured before the fix, with `site = "GAATTC"`, `seq = "GAATTCTTAAGGAATTC"`:

| `cut` | digest |
|---|---|
| `1` | cuts at 0 and 11 |
| `1.5` | **the same** cut boundaries and fragments as `1` |

The fractional enzyme is silently digested as the whole one. On the catalogue
path the same cast is in the isoschizomer key, so `(site, cut = 1.5)` folds
into `(site, cut = 1)` and the separate enzyme disappears from the table
altogether. Downstream, `caps_site_label()` prints `G^AATTC` for a cut of 1.5,
so the marker's gel and its label describe an offset the caller never gave.

This is the last member of the family on the *input* side: the value is a
position-like integer with no `pos`/`start` name, so the gate could not see it
(the scan matches names, and `cut` was not one).

## Decision

- `cut` is a position spelling: it must be one whole, non-negative offset per
  enzyme. A fraction, `NA`, `Inf` or a negative is refused with a message that
  names the column, the enzyme and the value — never truncated.
- The judgement lives in one helper, `caps_enzyme_table()`
  (`R/marker_caps.R`), which also keeps the list-column `site` refusal that
  remainder №5 already required. It returns the table with `cut` as integer,
  so the digests and the isoschizomer key read an integer by construction
  rather than each casting again.
- It is called at the entries a caller's table reaches:
  `caps_operative_enzymes()` (and therefore `restriction_enzymes()`),
  `caps_fragments()`, and `find_dcaps_enzymes()`; `find_caps_enzymes()` and
  `design_caps_marker()` are covered through `caps_fragments()`.
- `cut` joins `position_name` in `dev/check-casts.R`, so a future
  `as.integer(cut)` that is not judged in its own body is a gate failure. The
  one remaining cast, `caps_site_label()`, is registered in `dev/casts.yml`
  with its reason: it renders a `site` row built from a table that already
  passed `caps_enzyme_table()`.

## Alternatives rejected

- **Register the casts with a reason and leave the code.** The reason would
  say "the catalogue is integer", which is false for the exported `enzymes =`
  argument; a hand-built table is exactly the case the list-column guard
  already treats as reachable.
- **Round the fraction.** `round(1.5)` in R is 2 (banker's rounding), so the
  cut would move to a boundary the caller never named; a refusal names the
  argument instead.
- **Only guard in `caps_fragments()`.** `find_dcaps_enzymes()` accepts the
  table too, and an enzyme whose candidates are all empty never reaches the
  digest, so the fractional `cut` would survive into `marker$site` unjudged.

## Consequences

- A fractional, missing or negative `cut` stops the digest with a message
  naming the column; the catalogue path is unchanged (all rows whole).
- `caps_operative_enzymes()` no longer needs `as.integer()` for its key: the
  validated table already carries an integer `cut`, and the fold is byte-equal
  for every catalogue table.
- The catch is later than before for a *valid* table by one vectorised
  predicate per call; no digest is computed twice.

## Verification

- `tests/testthat/test-caps.R` — "a fractional enzyme cut is refused, not
  truncated to the whole offset": cut 1 and cut 2 give different bands (so the
  offset is load-bearing), `1.5` and `NA` are refused by `enzymes$cut`.
- `Rscript dev/test.R caps` — `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 191 ]`.
- `Rscript dev/check-casts.R` — the new `cut` spelling is scanned; the only
  unguarded site carries the ledger reason.
