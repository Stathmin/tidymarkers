# ADR 0102 — An acceptance limit is a two-number window before the design reads it

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0088 (a window is judged before the filter), ADR 0089 (a
  ranking target is one finite number), ZV133

## Context

`asq_limits()` is the exported constructor of ASQ's acceptance thresholds.  It
copied `KASP_LIMITS` and then wrote the three caller fields with a bare
`as.numeric()`: `amplicon` (bp), `as_tm` and `com_tm` (C).  Every consumer reads
the result as a pair — `dplyr::between(value, limits$as_tm[1], limits$as_tm[2])`
in `marker_design_checks()`, and `[1]`/`[2]` in the criteria table — so the
constructor's shape is a contract, not a hint.

Measured on the tree before this decision:

| call | result |
|---|---|
| `asq_limits(amplicon = 150)` | one-number slot; `[2]` is `NA`, so `between()` is `NA` for every candidate and the design reports "no marker" |
| `asq_limits(as_tm = c(62, NA))` | `NA` upper bound, same silent empty result |
| `asq_limits(com_tm = c(60, 62, 64))` | accepted; the third number is ignored, the window is 60-62 without a word |
| `asq_limits(as_tm = "62-64")` | `NA` plus a base R coercion warning, then the same empty result |
| `asq_limits(amplicon = c(0, 200))` | accepted; no amplicon can be 0 bp |

All five are finite-looking objects, so no later `is.finite()` or window check
can recover the caller's intent: the argument has to be judged where it is
written.

## Decision

1. Each of `amplicon`, `as_tm`, `com_tm` is exactly two finite increasing
   numbers.  `check_window()` (ADR 0088) is the shape predicate; a one-number
   slot is refused by name rather than read as a point window, because every
   consumer indexes `[2]`.
2. `amplicon` is additionally positive: a base-pair window cannot include zero
   or a negative length.
3. No new helper and no new interval argument: the constructor calls the
   existing predicate and adds the length and positivity tests inline.
4. The defaults (`100-200` bp, `62-64` C, `62-68` C) are unchanged, and a legal
   window is returned as the caller wrote it (no coercion).

## Rejected alternatives

- Keep `as.numeric()` and let the downstream filter decide: it reports "no
  marker", which is indistinguishable from a real negative result.
- Treat one number as `c(x, x)`: silent behaviour change for callers who meant
  a bound, and the documented object is a window.
- Add a `length = 2` option to `check_window()`: one caller needs it; the
  inline test keeps the shared helper's "one or two" semantics for windows that
  genuinely allow a single bound.

## Consequences

A malformed limit is refused at construction with the argument's name, before
any design work, and cannot be stored in a `marker_assay` as a plausible
threshold set.  Legal limits and the ASQ defaults are bit-for-bit unchanged.

## Verification

`Rscript dev/test.R '^asq$'` — the new block refuses a one-number amplicon, a
reversed window, `NA`, three numbers, a non-positive amplicon and a string, and
keeps `c(60, 62)` unchanged; the file is 83 pass / 0 fail.
`dev/check.R --quick --no-render` is the narrow gate.

## Amendment 2026-11-28 — the shared limits predicate judges the same shape

`as_limits()` is the exported way a user hands `marker_design_checks()` a
limits list, and its internal predicate `check_limit_values()` judged only the
names and finiteness.  The same defect therefore remained on that path:
`as_limits(list(as_tm = 60))` returned a one-number slot (the missing fields
were not noticed either), `list(amplicon = c(100, 50))` a reversed window,
`gc = c(40, 60)` a percent window read as a fraction, `amplicon = c(0, 100)`
an empty-bp window, and a partial list was accepted even though every consumer
reads every name.

Decision: `check_limit_values()` applies the same rule as `asq_limits()`.
(1) Every `KASP_LIMITS` name must be present, because the gates read all of
them.  (2) `amplicon`, `as_tm`, `com_tm` and `gc` are exactly two increasing
finite numbers; `gc` is judged against the fraction interval `[0, 1]`.
(3) `amplicon` is positive.  `asq_limits()` now builds its list and delegates
to this predicate, so the ASQ constructor and the generic `as_limits()` path
cannot drift apart.

Verification: `test-criteria.R` refuses a scalar, a reversed window, a percent
GC, an empty amplicon and a partial list, and `as_limits(KASP_LIMITS)` stays
identical; `test-asq.R` keeps 83 pass.  `dev/test.R '^(criteria|asq)$'` is
397 pass / 0 fail.
