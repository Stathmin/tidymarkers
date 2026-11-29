# 0179 — A writer that grows a report's data rerenders the report

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (fourteenth), ZV239
- Builds on: ADR 0012 (the self-repair log is the day's evidence), ADR 0168 (a
  row the reader cannot split is named, not dropped)

## Context

`dev/metrics.R --check` compares the committed `data/metrics/metrics-<date>.md`
with a render of the data beside it, so a report cannot claim numbers its JSONL
rows and self-repair log no longer support. `dev/repair.R` is the writer that
grows that data: it appends one journal row to `docs/plans/self-repair-log.md`
and one timed row to `data/metrics/<date>-repair.jsonl`. It did not touch the
report.

Measured on `4073660b`, before any change in this shift: the baseline
`Rscript dev/check.R --quick --no-render` failed step 2b4 with

```
FAIL metrics: 1 problem(s)
  - the committed report .../metrics-2026-11-29.md is not what its data renders:
    rerun dev/metrics.R --report 2026-11-29
```

The diff was one line, `self-repair: 158 log line(s) ... fixed 155, bypassed 1`
against `160 ... fixed 156, bypassed 2`: the two rows the previous shift logged
after it rendered. The gate was right; the writer was incomplete. Every shift
that logs a repair correctly leaves the same red behind, and the fix was a
remembered manual rerender — the class of defect where a rule lives in a
procedure instead of in the code that must obey it.

## Decision

The writer that grows the day's data also rerenders the day's report, in the
same run, after the rows are written. `dev/repair.R` calls `report_md(date,
dir)` and writes `metrics-<date>.md`; if the fresh render has a comparable cell
above its baseline it still writes the report and then fails, so the baseline
breach is never silent. If the render cannot be produced at all (an unreadable
row, a malformed journal), the row stays written and the reason is printed —
the repair is not lost over its summary.

`--check` keeps comparing the two. The comparison is what makes a committed
report a claim about the files beside it; branching it for "the report may be
stale within the same day" would stop it from catching exactly this drift.

## Consequences

- Logging a repair with `dev/repair.R` now leaves the tree gate-green: one
  command, no rerender to remember.
- The report is rendered from the state *after* the append, so its row counts
  include the row being logged; a caller that renders the report separately and
  then appends a row gets the drift back. The gate names it if that happens.
- A report whose baseline cell is breached fails the repair run, not the metric
  gate later; the message names the baseline, so the cell is found where it
  moved.
