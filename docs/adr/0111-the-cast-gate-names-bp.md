# 0111 — The cast gate names `bp`, a position's third spelling

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0110](0110-a-dossier-position-is-whole-before-it-is-compared.md)
  (a dossier position is judged before the cast), [ADR 0109](0109-the-rng-roster-names-every-primitive.md)
  (a roster names the class, not the day's cases)

## Context

`dev/check-casts.R` (step `2b` in `dev/check.R`) refuses an `as.integer()`
cast of a position unless a guard judged the value first. It knew six
spellings:

```r
position_name <- c("pos", "POS", "pos_raw", "positions", "stab_at", "start", "end")
```

The ZV151 defect was a dossier field spelled `bp`. The gate stayed green while
`locus_dossier_locus()` truncated `locus$bp` and `associations[[1]]$bp`, for
the same reason ADR 0109 describes: the roster was the memory of the fields
that existed when it was written, not the class of fields it claims to cover.

`bp` is the spelling the Merovingen `gwas-locus-dossier-v1` contract uses for
the locus base. It is not covered by `start`/`end` (the rule from ZV106),
because the dossier names the base directly.

## Decision

`bp` joins the roster. A function that casts a field or variable named `bp`
to integer must judge it with a guard primitive first, or be registered in
`dev/casts.yml` with a reason. The self-test gained the fixture
`unguarded_bp <- function(x) as.integer(x$bp)`, so the new row is exercised
on every run.

`bp` remains a legitimate name for a length in base pairs elsewhere: the
gate only reports an `as.integer()` cast of it, and the registry is the place
to say "this is a length, not a genomic coordinate". `as.numeric(bp)` (the
cost arithmetic in `marker_pareto()`) is not a position cast and stays
invisible.

## Consequences

- The ZV151 reader is guarded in place: `bad_position(bp_raw)` precedes
  `as.integer(bp_raw)` in the same body, so the gate reports it as guarded,
  not as an exception.
- A new dossier-like reader that casts `$bp` without judging it fails with
  the unit's name; the gate no longer waits for a nightly shift to find it.
- No registry line was added: the package has no other `as.integer()` of a
  `bp` field.
- Limit: the roster still enumerates spellings. `locus_bp`, `base`, or a field
  renamed on the way in (`pos <- doc$locus$bp` is covered through `pos`) need
  a row like this one; the self-test makes a broken row loud, not a missing
  spelling.

## Amendment 2026-11-28 — the raw copy counts as the same position

The roster named the field (`bp`) but not the local copy a guard reads
(`bp_raw`), so `as.integer(bp_raw)` after `bad_position(bp_raw)` was invisible
to the gate: the guard could be dropped and the gate would still pass. The
roster now names `bp`, `bp_raw` and `abd_raw` (ZV154), and the self-test
fixture `unguarded_bp_raw` proves the raw spelling is scanned.
