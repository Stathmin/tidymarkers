# 0184 — A journal hour names its offset, or it is not an instant

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (seventeenth), ZV244
- Builds on: ADR 0012 (autonomy and self-repair), ADR 0168 (a log the day's
  numbers come from is read whole or refused), ADR 0169 (a dated report counts
  the log as of its own day), ADR 0179 (a writer that grows a report's data
  rerenders the report), ADR 0182 (a gate that counts the day's blockers asks
  for the day's row)
- Amends: ADR 0182 §2 ("The log's first cell is `YYYY-MM-DD HH:MM` in UTC (its
  own header says so)" — the header's claim was an assumption, and it was
  measurably false)

## Context

`docs/plans/self-repair-log.md` is the append-only record the day's
`blockers/hour` and MTTR come from (ADR 0012). Its header names the first cell
`time (UTC)`, and every row was written as a bare `YYYY-MM-DD HH:MM` with no
offset — `dev/repair.R` wrote exactly that, and nothing downstream parsed the
hour. `repair_stats()` read the day with `substr(x, 1, 10)`, so `2026-11-29
25:99` was accepted as a row of that day.

The header's claim is false. Comparing each row with the committer time of the
commit it names in its own `commit` cell:

| row's hour | commit | commit time (UTC) | delta |
| --- | --- | --- | --- |
| 2026-11-29 14:35 | 2c3819d0 | 11:35:27 | +180 min |
| 2026-11-29 14:39 | f0cbd0fa | 11:39:00 | +180 min |
| 2026-11-29 15:00 | 3e1168e3 | 11:43:20 | +197 min |
| 2026-11-29 15:55 | 974e4117 | 12:07:19 | +228 min |
| 2026-11-29 12:19 | 8e1e5187 | 12:19:10 | -0.2 min |
| 2026-11-29 12:33 | e5de6b10 | 12:33:50 | -0.8 min |

So the same spelling holds the operator's local clock (`+03:00`) and UTC, the
two newest rows being the UTC ones. The column is also non-monotonic: 15:55 is
listed above 12:19. An hour with no offset is not an instant, and the file
proves that guessing one of the two clocks is wrong for half of it.

## Decision

1. **One reader, and it does not guess.** `log_time()` in `dev/metrics.R` turns
   `YYYY-MM-DDTHH:MMZ` into a UTC `POSIXct` and leaves a bare
   `YYYY-MM-DD HH:MM` as `NA`: the bare spelling has no offset, so it has no
   instant. `repair_stats()` returns that column as `times` beside the `commit`
   cell of each row.
2. **A bare hour is still validated as an hour.** A cell that is neither
   spelling — or a bare spelling that is not a real time, such as `25:99` — is
   `NA` and `check_repair_log()` names the line. The gate refuses an unreadable
   hour; it does not date it by truncation.
3. **The writer names the offset it always meant.** `dev/repair.R` writes
   `format(ended, "%Y-%m-%dT%H:%MZ", tz = "UTC")`, so every new row is
   self-describing.
4. **The row that names the newest shift is checked against that commit.**
   `dev/check-repair-row.R` already reads the newest `fix(`/`docs(roadmap`
   commit; it now also reads `%ct` (the committer epoch) and requires the row
   that names that commit to carry `Z` and to be within 120 minutes of it. A
   local-clock row is named as three hours off. The scope stays the newest
   shift, exactly as ADR 0182 chose: older rows are history.
5. **The header stops claiming what the rows do not.** The first header cell
   now says the hour is `YYYY-MM-DDTHH:MMZ` (UTC) and that bare rows are legacy
   with no offset. Only rows are append-only; the header is a claim and is
   corrected when it is false.

## Consequences

- History is not rewritten. The rows written before this change keep their text
  and are not read as instants; the day counts, which use only the date, are
  unchanged. Converting them would be a guess of the same kind that produced
  the defect.
- The two newest rows (`12:19`, `12:33`) hold UTC in the bare spelling. They
  stay ambiguous to the reader by construction; once a newer shift lands they
  are no longer the newest row and are not re-judged.
- A row is written after the commit it names — it cannot name the commit that
  contains it — so the honest delta is small and positive. The 120-minute
  window is wide enough for a long repair and still names the measured
  `+180` to `+228` minute rows.
- MTTR is unaffected: the repair metric is built from the start/end pair in
  milliseconds, not from the journal's first cell.
- Out of scope, named: a hand-written row that is never compared with a commit
  (only the newest shift's row is), and a row whose `commit` cell holds the
  wrong sha but the right day (ADR 0182 already accepts the day, not the sha).
