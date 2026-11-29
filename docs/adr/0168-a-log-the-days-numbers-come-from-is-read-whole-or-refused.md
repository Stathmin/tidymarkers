# 0168 — A log the day's numbers come from is read whole or refused

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV229
- Builds on: ADR 0012 (autonomy and self-repair), ADR 0080 (the gate checks the
  day's run metrics), ADR 0167 (an index of records is checked in both
  directions)

## Context

`docs/plans/self-repair-log.md` is the evidence that no blocker stopped the
lane (ADR 0012). `dev/metrics.R` reads it on every report and turns it into the
day's self-repair numbers: blockers per hour, MTTR, the auto-resolved share and
tasks per blocker. Those numbers are what the programme's own failure list calls
a red flag when the quarantine share climbs, so a row the reader cannot split is
not a formatting annoyance: it is a blocker that never counts.

`dev/repair.R` escapes a pipe inside a cell as `\|` before it writes a row, and
`repair_stats()` split rows on unescaped pipes accordingly. Rows written by hand
did not follow that rule. On 2026-11-29 the generated report ended with

    - self-repair log: 5 malformed row(s) left out, 0 row(s) with an unknown status

while the log held 154 rows. Five rows carried an unescaped pipe — a regex
alternation such as `` `'^(lamp|rpa|checks|decision)$'` `` or a code span such
as `` `probe_draw|rgamma` `` — so every count, the MTTR and the auto-resolved
share were computed from 149 rows, and `Rscript dev/metrics.R --check` (the gate
step `2b4` in `dev/check.R`) never read the log at all. The one line saying so
was a footnote in a generated file nobody gates; the tree was green.

Fixing the escaping exposed the second half of the same defect: one of those
five rows named a status outside the vocabulary (`recorded, fix deferred
(operator)`). It had been invisible twice over — dropped as malformed first, so
the `unknown` counter never saw it.

## Decision

A row the reader cannot split is named by line, and the gate refuses it.

- `repair_stats()` keeps the line number and the cell count of every refused
  row and of every row whose status is not one of `open`, `fixed`, `bypassed`,
  `quarantined`, `watchdog`. It no longer reports a bare count.
- `check_repair_log()` is part of `dev/metrics.R --check`, next to the JSONL row
  contract, so `dev/check.R` turns red on the commit that adds the bad row. The
  failure names the line and says how a pipe inside a cell is written.
- The reader does not guess a cell boundary. A short row is not "probably the
  next task in the status column"; it is refused with its count.
- The five historical rows are repaired by escaping the pipe inside the cell.
  That is not an edit of a result: the markdown renders the same text, and
  ADR 0012's append-only rule protects the record, not its escaping.
- The one prose status is read as `open`. A deferred fix is open, and the row's
  next-task cell already says what is deferred and to whom; a six-word sentence
  is not a state the counts can sum.
- A built-in self-test feeds a fixture with one escaped pipe, one bare pipe and
  one unknown status, so a reader that stopped naming its lines fails on every
  run rather than passing quietly.

## Consequences

- The day's self-repair numbers are whole, and the report names the line of any
  row it had to leave out instead of a count with no address.
- The status vocabulary is now enforced by the gate, so a future row that
  invents a state is a red gate instead of a silent gap in the quarantine share.
- `dev/metrics.R --check` reads two things now: the JSONL rows of the day and
  the log they are reported next to. Its `ok` line states both.

## What this does not decide

- It does not validate a row's prose, or that a row names a real commit.
- It does not require every row to carry a `repair`-stage JSONL line; a row
  without a start time still has no MTTR, as the report already says.
- It does not repair a log row whose *content* is wrong. That is a new line,
  per ADR 0012.
