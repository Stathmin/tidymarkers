# 0188 — An unknown scheme id is a typo, not a design failure

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (nineteenth), ZV248
- Builds on: ADR 0185 (a name filter refuses a name it does not know),
  ADR 0181 (a bind of nothing is the other spelling of a 0x0 answer),
  ADR 0073 (a position is whole in its spelling)

## Context

Three public entry points take a chemistry name: `design_markers()`,
`design_marker_batch()` and, through them, `design_kasp_markers()`. All of them
end in `marker_design_at()` (`R/marker_target.R`), the seam that resolves an id
to a designer through `scheme_designer()` (`R/marker_scheme_registry.R`). That
resolver is a `switch()` whose last arm is `extra_scheme_designer()`, so an id
neither branch knows answers `NULL`. The seam read that `NULL` as "this
chemistry has no locus designer" and returned `NULL`; the batch then recorded
`status = "fail"`, `message = "not designable for this scheme"`, and the
summary that `design_markers()` returns keeps `scheme`/`ok` and **drops the
message**:

```
design_markers(g, loci[1, ], scheme = "bogus")   scheme "bogus"  ok FALSE
design_markers(g, loci[1, ], scheme = "HRM")     scheme "HRM"    ok FALSE
design_markers(g, loci[1, ], scheme = "")        scheme ""       ok FALSE
design_markers(g, loci[1, ], scheme = NA)        scheme NA       ok FALSE
design_markers(g, loci[1, ], scheme = c("hrm","caps"))  scheme NA  ok FALSE
```

A misspelt or wrongly cased chemistry therefore reads as "the locus is not
designable", which is a verdict about the *locus*. A caller who counts
`sum(ok)` over a batch gets zero for a reason that has nothing to do with the
targets, and nothing in the returned table says so. `NULL` is the right answer
for exactly one id: `"primer"`, which is documented as having no locus-level
designer (C13, `marker_design_at()`'s own comment). The defect is that the seam
could not tell that documented absence from an id the registry has never heard
of — the same shape as ADR 0185, one layer down: a miss named as an absence.

The house validator already refused unknown *values*: `marker_scheme()`
(`R/marker_schemes.R`) is the registry's "one scheme's row, validated", and
`R/marker_scheme_registry.R:260` says "an unknown id aborts here". Two things
kept the seam from using it. The design path never called it, and the validator
itself read only one *shape* of its subject:

```
marker_scheme(c("snp", "hrm"))   Error: the condition has length > 1
marker_scheme(character(0))      Error: argument is of length zero
```

Both errors come from `if (is.na(i))` on a `match()` result that is not length
one. Neither names the argument, the registry or the allowed ids, so a vector
`schemes` argument reaches the user as a base-R condition in a package whose
every other refusal is a named `abort_msg()`.

## Decision

1. **The seam refuses an id the registry does not know.** In
   `marker_design_at()`, `scheme_designer()` returning `NULL` now asks
   `marker_scheme(scheme)` before answering `NULL`; that call aborts for an
   unknown id and passes for `"primer"`. The cheap path (`f` not `NULL`) is
   unchanged, so the hot per-candidate loop pays nothing.
2. **One shape rule, in one place.** `check_scheme_id()` (next to
   `marker_scheme()`) refuses anything that is not one character scalar that is
   not `NA`, naming the argument. `marker_scheme()` uses it, and so does
   `marker_design_at()` — the seam needs it *before* `scheme_designer()`,
   because `switch()` on a vector answers a base error and on a number answers
   positionally (`switch(1, a, b)` is `"a"`).
3. **The batch judges its `design` before the loop.** `design_marker_batch()`
   validates a non-`NULL`, non-function `design` with `marker_scheme()`. The
   per-locus `tryCatch()` that keeps one bad locus from killing a batch is right
   for a locus and wrong for the chemistry, which is the same for every row.
4. **`NULL` for a known id with no designer stays.** `design_markers(scheme =
   "primer")` still answers one row of `ok = FALSE`; that is the documented C13
   state, and `marker_design_at()` keeps its comment naming it.

## Consequences

- A misspelt chemistry is refused by name, with the same message the rest of
  the registry uses: `Unknown marker scheme HRM; see marker_schemes().` A
  vector, `NA`, `character(0)` or a number is refused as `` `scheme` must be one
  scheme id ``. Neither reaches the per-locus loop.
- `sum(ok)` over a batch is about loci again: an unregistered chemistry can no
  longer dilute it.
- `marker_scheme()` gains a shape refusal, so the eleven call sites that already
  relied on it for value validation now also get a named message for bad shape
  instead of `"the condition has length > 1"`.
- Out of scope, named: `as_scheme_ids()` still passes an unknown id through
  unchanged (it is documented as a typed bridge, and the plan layer is where
  ids are matched to the registry); and `index_tool()`/`index rows` switch on a
  strategy that is validated upstream by `match.arg()`, so the two are not the
  same class.
