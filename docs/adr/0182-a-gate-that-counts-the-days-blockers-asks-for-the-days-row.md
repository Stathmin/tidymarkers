# 0182 — A gate that counts the day's blockers asks for the day's row

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (fifteenth), ZV242
- Builds on: ADR 0012 (autonomy and self-repair), ADR 0035 (a guard refuses a
  name; a hit test only reports one), ADR 0168 (a log the day's numbers come
  from is read whole or refused), ADR 0169 (a dated report counts the log as of
  its own day), ADR 0172 (a comment is not a call site), ADR 0174 (a gate runs
  every `dev/check-*.R` it names)

## Context

`docs/plans/self-repair-log.md` is append-only and is the only source of the
self-repair numbers in the daily report: `blockers/hour`, MTTR, the share of
auto-resolved blockers and tasks per blocker (ADR 0012, ADR 0168). `dev/repair.R`
writes a row and the timed metric row together, and `dev/metrics.R --check`
compares the committed report with a render of the data and the log (ADR 0179).

That chain reads the log correctly and never asks whether the log is complete.
ZV241 was found, fixed and committed, and the row for that shift came only
afterwards. Nothing was red while it was missing: a shift that fixes by hand —
edit `R/`, run `dev/test.R`, commit — skips `dev/repair.R` by construction, and
`blockers/hour` and MTTR counted a day that never saw the blocker.

This is not a defect in code, so it does not have a code symptom. It is a
coverage gap in the gate that already knows how to read the log: the same shape
as ADR 0174 (a `dev/check-*.R` nobody runs) and ADR 0167 (an index checked in
one direction).

## Decision

1. **The newest shift must have a row.** `dev/check-repair-row.R`, step `2b3k`
   in `dev/check.R`, reads `git log` and takes the newest commit whose subject
   starts `fix(` or `docs(roadmap` — the two markers the roadmap names. It
   requires the log to have a row dated that commit's day. Otherwise the step is
   red and names the commit, its date and the subject.
2. **The day is the committer date in UTC.** The log's first cell is
   `YYYY-MM-DD HH:MM` in UTC (its own header says so), so `git log` is read with
   `--date=format-local:%Y-%m-%d` under `TZ=UTC`. A row written just after
   midnight UTC satisfies the commit that preceded it only if the commit is also
   dated that new day; the window is one day, not two.
3. **Only the newest shift is judged.** Older commits are history the log was not
   written for; a gate that reddens them forever is bypassed, not obeyed. The
   rule moves with the work: the next shift is asked about as soon as it lands.
4. **The log keeps one reader.** The set of dated rows comes from
   `repair_stats()$days` in `dev/metrics.R`, the function that already refuses a
   row it cannot split (ADR 0168), rather than a second parse in the gate.
5. **The gate self-tests every run** on synthetic pairs: a logged shift passes,
   an unlogged one is named, an older shift is not judged, a newer non-shift
   commit does not hide the newest shift, and a subject that only resembles a
   shift is not one.

## Consequences

- A shift that commits a fix without a journal row is red at the next gate run,
  and the day's `blockers/hour` and MTTR are no longer short by that blocker.
- A tree without `.git` (a tarball, a source directory copied out) prints
  `no .git in this tree: a tarball has no shift` and passes; there is no shift
  to account for.
- The check reads 60 commits. A shift further back than 60 commits is outside
  the scan; the guard is the freshness of the commit, not its depth.
- Out of scope, named: a fix committed under a subject with no `fix(`/
  `docs(roadmap` prefix is not a shift to this gate — the marker is the one the
  roadmap chose, and widening it to every `docs(` subject would ask for a row on
  every prose edit; a row that names the wrong commit but the right day is
  accepted, because the day is what the report counts, not the sha; and a merge
  commit that lands a fix is not judged — the fix's own commit already was.
