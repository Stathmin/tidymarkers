# 0164 — A claim about the build is measured, not remembered

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV223
- Amends: ADR 0135 (the `match()`-not-`%in%` decision stands; its citation of a
  "length-4 logical" does not)
- Builds on: ADR 0154 (a wobble guard is defeated by the test it feeds)

## Context

`AGENTS.md` carries a section, "R behaviour on this build that has bitten real
work", that every agent is told to read before touching a slicer, a lookup or a
reducer. Its preamble says the members are measured on R 4.6.1 here. Nothing
re-ran them: they were prose written from memory of a wrong answer.

On 2026-11-29 all five base-R members were re-measured on R 4.6.1 (2026-06-24)
and every one was wrong or misleading as written:

| claim in `AGENTS.md` | measured |
|---|---|
| `"N" %in% c("A", "C", "G", "T")` is a length-4 logical | `FALSE`, length 1; `NA %in% c("A", "C")` is also `FALSE` |
| `x[NA]` reads as out of range | `c(1, 2, 3)[NA]` is `c(NA, NA, NA)` |
| `substr()` is not vectorised over `x`; truncates to the first element | vectorised over `x` (`c("ab", "ef")`); returns `length(x)`, so `substr("ACGT", 1:3, 2:4)` is `"AC"` |
| `c(a_matrix, TRUE, FALSE)` counts the matrix as its number of columns | `length(c(matrix(1:6, 2), TRUE, FALSE))` is `8`: every cell is unlisted |
| `x[cbind(i, j)]` with repeated `i` returns the cross product | pairwise for a matrix and a data frame; only an atomic `x` flattens the index matrix |
| `paste0()` with a zero-length argument gives empty output | `paste0("x: ", character(0))` is `"x: "`, length 1 |

The cost is visible in the same commit: two working `substring()` calls
(`internal_duplex_dg_one()`, `internal_duplex_terms()`) carried a comment
justifying themselves by the false claim, and ADR 0135 justified `match()` over
`%in%` by an example that does not reproduce. A reader who trusts the section
either writes defensive code that is not needed or trusts a lookup that answers
`FALSE` for an unnamed base.

A sixth member was added the same day: `paste0()` treats a zero-length argument
as empty text, so a failure list assembled over an empty subset printed one bare
prefix. The gate that found the first five was itself built that way.

## Decision

A testable claim about the build is a roster entry, not a sentence.

- Every base-R claim the section states is quoted verbatim in
  `dev/check-idioms.R` together with the answer it promises, and re-measured on
  every gate run (step 2b3g of `dev/check.R`).
- The gate fails in both directions: when `AGENTS.md` stops quoting a claim the
  gate holds, and when the build stops agreeing with one.
- The comparator has a built-in self-test, so a gate that stopped discriminating
  is caught on the same run.
- A member of the section that is about the package's own tooling
  (`pkgload::load_all()`, `BSgenome`'s weak cache, `roxygenise()`) stays prose:
  it is not a base-R fact a small expression can settle.

## Consequences

- The section now states the measured answer for each of its five base-R
  members, including the `substr()`/`substring()` length contract that the code
  comments in `R/marker_dg_internal.R` now spell correctly.
- A future R upgrade that changes one of these answers fails the gate before an
  agent acts on the stale sentence.
- ADR 0135's decision is unchanged: `anyNA(match(x, code))` is still how an
  unknown base is kept unknown. Only its parenthetical citation is superseded —
  `%in%` maps `NA` to `FALSE`, which is a stronger reason for the same choice.

## What this does not decide

- The gate does not read the section and derive its claims: the table is hand
  written, and a new bullet needs a new row to be checked.
- It does not cover the tooling members named above, nor base-R behaviour that no
  bullet in `AGENTS.md` claims.
