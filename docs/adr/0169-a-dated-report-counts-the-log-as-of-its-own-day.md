# 0169 — A dated report counts the log as of its own day

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV230
- Builds on: ADR 0012 (autonomy and self-repair), ADR 0080 (the gate checks the
  day's run metrics), ADR 0168 (a log the day's numbers come from is read whole
  or refused)

## Context

`data/metrics/metrics-<date>.md` is the day's report: the rows its JSONL holds,
the p50/p95 and cost per route, and the self-repair line that says how much the
lane had to repair that day. That last line came from `repair_stats()`, which
read `docs/plans/self-repair-log.md` whole and counted every row it had ever
held.

A log that is only appended to therefore moved every past report. Two committed
files show it:

- `metrics-2026-11-27.md` said `17 log line(s), fixed 15`. The log has sixteen
  rows dated 2026-11-27; the seventeenth is dated `2026-11-28 01:40`, because the
  day's session ran past midnight and the report was rendered on the far side of
  it. A report for Thursday counted a row written on Friday.
- `metrics-2026-11-28.md` said `97 log line(s)`, regenerating it a day later
  said `154`: the same date, two answers, and the second one describes a day that
  had not happened yet when the first was written.

The same report had a second staleness of the same kind. Its `Files: 1; rows:
60` line predated eight repair rows appended to `2026-11-28-repair.jsonl`, so the
committed report disagreed with the file beside it, and nothing noticed: the
gate's `2b4` step ran `--check`, which validates the JSONL rows and never read
the report it had generated.

## Decision

A report for a day counts the log as it stood at the end of that day, and the
gate refuses a committed report its data no longer renders.

- `repair_stats()` takes `up_to`, the report's date, and keeps the rows whose
  first cell — `YYYY-MM-DD HH:MM` — is not after it. The gate and the interactive
  `--check` call it without `up_to` and still see the whole log.
- `up_to` needs a date to compare, so a row whose first cell is not
  `YYYY-MM-DD HH:MM` is named by line (`no_date_lines`) and refused by
  `check_repair_log()`, not dated by guess.
- The report's line says what it counts: `- self-repair: 154 log line(s) up to
  2026-11-29, ...`. The untimed-rows note and the malformed/unknown footnote are
  printed only when the day has something to explain; a day before the log began
  says nothing about repairs rather than "0 of 154".
- `dev/metrics.R --check <date>` renders `metrics-<date>.md` again when the file
  exists and compares it byte for byte. A mismatch is a problem that names the
  command that fixes it. Rendering is the same pure function the writer used, so
  the comparison needs no stored hash and no extra artifact.
- The three committed reports are regenerated: 2026-11-27 reads sixteen log
  lines, 2026-11-28 reads 128 and 68 rows (matching its JSONL), 2026-11-29 reads
  154.

## Consequences

- A committed report is reproducible. Rerunning `--report` on any past day gives
  the same bytes as long as the log is only appended to, which is what ADR 0012
  requires of it.
- The gate now catches the case that made the 11-28 report wrong: appending rows
  to a day's JSONL without regenerating its report is a red gate.
- An append-only log cannot be read "as of a day" without trusting the row's own
  start time. A row back-dated by hand will appear in an earlier report when that
  report is regenerated; the alternative — a timestamp taken from the filesystem
  or the commit — is not in the log at all.

## What this does not decide

- It does not make the run numbers (`Files`, `rows`, p50/p95) independent of the
  JSONL: those are a snapshot of the files, and `--check` makes the snapshot
  explicit rather than frozen.
- It does not add a report for a day that has no JSONL. A day with no run has no
  report to be stale.
- It does not put the report's rendering under the gate for dates other than the
  one `--check` is given; `dev/check.R` passes today's date.
