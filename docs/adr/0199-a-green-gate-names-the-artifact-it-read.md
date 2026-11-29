# ADR 0199 — A green gate names the artifact it read, not the day it looked at

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0182, ADR 0184, ADR 0197, ZV267, ZV268

## Context

`dev/check-repair-row.R` promises that the newest shift left a journal row
(ADR 0182). Two of its own answers were green without reading anything:

1. **The window.** `read_commits(n = 60L)` read the newest sixty commits. A
   shift commit is one whose subject starts `fix(` or `docs(roadmap`, and a wave
   of other subjects can be longer than the window. At `0049033b` the newest
   shift is 110 commits back, so the window held none:

   ```text
   $ git log -n60 0049033b --format=%s | grep -cE '^(fix\(|docs\(roadmap)'
   0
   $ Rscript dev/check-repair-row.R   # at that tree, old rule
     ok   newest shift NA has a log row; self-test passed
   ```

   `unlogged_shift()` returned no problem for a frame with no shift, and the
   closing `message()` printed the `NA` a zero-row subset yields.

2. **The evidence.** A row counted when its *day* matched the commit's day, not
   when it named the commit. A fix made on a day that already had a row passed
   with no row of its own: the ZV266 commit `fbe2a074` was green
   (`grep -c fbe2a074 self-repair-log.md` → 0) until this change. The
   `docs(roadmap` marker has the same shape, so a roadmap commit on a busy day
   could pass unlogged too.

Both are the same defect as ZV263/ZV265 in the layer above it: the gate answered
a question it had not asked. A green line that names `NA`, or a day instead of a
row, is not evidence.

## Decision

1. `read_commits()` reads the whole history (`git log`, no `-n`). The tree here
   is 1 537 commits and the read costs ~30 ms; the rule is worth more than the
   window saved. `selftest_history()` compares the row count with
   `git rev-list --count HEAD`, so a capped read fails its own test:
   `Error: self-test: the read stopped at 60 of 1537 commits`.
2. A tree whose history holds no shift says so (`no shift commit in this tree's
   history`) and exits 0. Nothing is printed that a commit is expected in.
3. The newest shift passes only on a row whose commit cell names it. The hour
   check follows unchanged; a row for another commit is a missing row, not a
   neutral fact. `unlogged_shift()` loses its `log_days` argument — the day was
   never the evidence.
4. The self-test pins the distinction: a row that names the fix passes, a row on
   the same day that names another commit fails and names the missing one.

## Consequences

- A `fix(` commit now reddens the gate until its own row exists, even on a day
  with twenty rows. That is the intended friction; the row and the metric are
  written by `dev/repair.R --commit <sha>`.
- The gate's cost grows with history, not with a constant: one `git log` over
  all commits per run. At 1 537 commits it is below a 30 ms step; if that ever
  matters, the read is one call to replace, not one per shift.
- A repository whose commits predate the marker convention has no shift subject
  and passes with an honest line; it is not asked for rows it never kept.
- Legacy rows whose commit cell is prose (`в этом коммите`) are not evidence for
  a named commit. They are history and are outside the scan; only the newest
  shift is judged.
