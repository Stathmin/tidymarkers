# ADR 0208 — A shift is named by its verb, not by its scope

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV277
- Builds on: ADR 0012 (autonomy and self-repair), ADR 0199 (a repair row names
  the commit it repairs)

## Context

`dev/check-repair-row.R` asks the newest commit of a shift for a repair row, so
that a fix is never merged without a journal entry. The set of shift subjects
was a prefix test:

```r
is_shift <- function(subject) grepl("^(fix\\(|docs\\(roadmap)", subject)
```

The prefix names a spelling, not the thing: `fix(` assumes a scope, and
`docs(roadmap` assumes the next character is a closing parenthesis. Both
assumptions are wrong in this repository's own history.

Measured over the 1587 commits at HEAD:

- 17 commits spell a fix as a bare verb — `fix: a negative depth weighs zero,
  not less` (`eeb23408`), `fix: drop the unused alias`. None of them was read
  as a shift, so none of them was ever asked for a journal row.
- 7 commits spell the roadmap commit with a scope list — `docs(roadmap,news):`
  and `docs(roadmap+news):`. These were read as shifts before and must stay
  read as shifts now.
- The subjects that must stay out are `fixture(gate) …`, `fixup! …`, `fixes a
  typo` and `docs(adr): …`: they share the first letters, not the verb.

A broad rule matching `^fix` and `^docs\(roadmap` matches all 476 shift commits
and none of those four non-shifts. The colon is optional because a commit may
write `fix(io) update the reader`.

The cost of the miss is a metric, not a build: the gate only judges the newest
shift, so an unread bare `fix:` is one blocker/hour and one MTTR value short
(ADR 0182, ADR 0199 family). The newest bare `fix:` (`eeb23408`) is older than
the newest scoped fix, which is why the gate stayed green while the rule was
wrong — the defect was hidden by ordering, not absent.

## Decision

A shift subject begins with the verb `fix`, optionally followed by a scope in
parentheses and by a breaking marker, and then by a colon, whitespace or the end
of the subject; or it begins with `docs(roadmap` followed by a closing
parenthesis, a comma or a plus.

```r
is_shift <- function(subject) {
  grepl("^fix(\\([^)]*\\))?!?(:|[[:space:]]|$)", subject) |
    grepl("^docs\\(roadmap[),+]", subject)
}
```

The gate's own self-test gains one case per spelling (bare, breaking, scoped,
scope list, no colon) and keeps one case per non-shift (`fixture(`, `fixup!`,
`fixes `, `docs(adr):`), so the rule is measured on every run, not only over
the live history.

## Consequences

- The 17 bare `fix:` commits become shifts. They are historical, so no live
  verdict changes today, but the next bare `fix:` must carry a row.
- Closes a silent gap in blockers/hour and MTTR: those numbers now count every
  fix commit, whatever its scope spelling.
- A subject that merely starts with the same letters is still not a shift; the
  self-test states both directions, so a future widening of the rule has to
  keep `fixture` and `fixup!` out.
