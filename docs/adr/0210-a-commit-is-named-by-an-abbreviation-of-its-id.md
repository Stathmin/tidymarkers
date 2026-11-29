# ADR 0210 — A commit is named by an abbreviation of its id

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV279
- Builds on: ADR 0209 (a journal cell names a commit, whatever markdown wraps
  it), ADR 0199 (a repair row names the commit it repairs)

## Context

`dev/check-repair-row.R` decides whether a journal row names the newest shift:

```r
row <- which(log_commits == commits$sha[[i]])
```

`commits$sha` comes from `git log --format=%h`, and `log_commits` comes from the
journal's sixth column. Both are abbreviations of a commit id, and the
comparison requires them to be the *same* abbreviation. Nothing in the journal
format fixes that length, and the writer (`dev/repair.R --commit`) takes the
caller's spelling verbatim.

Measured on the journal at HEAD, after ADR 0209 strips the markdown wrappers:

| cell length | rows |
| ----------- | ---- |
| 7           | 129  |
| 8           | 70   |

`git log --format=%h` answers eight digits in this tree (git grows the default
abbreviation with the object count), and seven was its answer when most of the
journal was written. 129 of 199 rows therefore name the same commit in a
different spelling and are refused:

```r
unlogged_shift(
  data.frame(sha = "aaa1111", date = "2026-11-29", subject = "fix(gate) x", ...),
  t, "aaa111"
)
# commit aaa1111 (...) is the newest shift and no log row names it: append the
# row (dev/repair.R --commit aaa1111) ...
```

A row exists; the gate says none does. The remedy it prints is to append a
second row, which is the opposite of what the journal wants.

The rule that made this fragile was "the same spelling", not "the commit": an
abbreviation is a name for the id, and any unambiguous prefix of it names the
same object. Git itself resolves an abbreviation of seven or more characters;
seven is its documented default minimum.

## Decision

A cell names the commit when it is a hex abbreviation of at least seven
characters and a prefix of the commit's id:

```r
names_commit <- function(cell, sha) {
  nchar(cell) >= 7L & startsWith(sha, cell)
}
```

`unlogged_shift()` uses it instead of `==`; the hour check that follows is
unchanged. The self-test gains a seven-digit row (passes), a six-digit row
(refused: too short to be a name) and a seven-digit foreign id (refused).

## Consequences

- The 129 seven-digit rows name their commits for the gate. A shift whose row
  follows the older convention is green, as it should be.
- The published `repair_stats()$commits` still carries the cell as written; a
  consumer that joins on a full id must resolve the abbreviation, which is what
  `git rev-parse` is for.
- A cell shorter than seven characters is not a name. It stays refused even if
  it happens to be a prefix, so the gate never reads a one-letter cell as a
  match for a whole history.
- A prefix collision is possible in principle (two ids sharing seven hex
  digits); the row would then be checked against the hour as well, which is the
  behaviour a duplicate name should have.
