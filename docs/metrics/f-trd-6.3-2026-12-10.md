# F-TRD-6.3 — the unlogged shift commits on `origin/main` are in the journal (2026-12-10)

- Task: `F-TRD-6.3`, from the orchestrator finding on `F-TRD-6`.
- Repo: `tidymarkers`; branch `f-trd-6.3-2026-12-10`, cut from `origin/main` at
  `e33c5a73` (`merge: f-trd-6.1-2026-12-10 into main (steward)`).
- Run: 2026-12-10T00:02 +03:00 (`date -u` = 2026-12-09T21:02Z), shift 2026-12-10.
- Interpreter: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
  with `PATH=/opt/R-4.6.1/bin:<repo>/.tools/bin:$PATH`,
  `UNAFOLDDAT=<repo>/.tools/share/oligoarrayaux`,
  `R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`.
- Packages added: none. Model lane: deterministic R; no LLM and no LAYA service.

## The finding, restated

`Rscript dev/check-repair-row.R` on `origin/main` `557f14e1` named `0604ab7d`
as the newest shift with no journal row:

```sh
git show -s --format='%H %cI' 0604ab7d
# 0604ab7dd848fd7dc70ae16b53fb2cf46306b391 2026-12-09T22:29:59+03:00
git show -s --format='%s' 0604ab7d
# fix(ci): remove the leftover cron line after dropping the weekly schedule
git merge-base --is-ancestor 0604ab7d 557f14e1   # exit 0
git merge-base --is-ancestor 0604ab7d 9461df57   # exit 1
```

So the `T-RD-MARK` gate run at `9461df57` could not have seen it. `0604ab7d` is
`2026-12-09T19:29:59Z` in UTC; the row's first cell is that commit's UTC hour
(ADR 0184).

## What moved while the task was queued

The steward merged `f-trd-6.1-2026-12-10` (`e33c5a73`), and the newest shift on
the new `origin/main` is no longer `0604ab7d`: it is `3e3b83f7`, the F-TRD-6.1
roadmap commit, which also had no row.

```sh
git rev-parse origin/main
# e33c5a73f7a83c826fb2ec1c055757c57d60e54c
git show -s --format='%H %cI' 3e3b83f7
# 3e3b83f7b2e15eb190e38415f5a9e258e88295e9 2026-12-09T23:52:22+03:00
git show -s --format='%s' 3e3b83f7
# docs(roadmap): re-measure the closure marker after the F-TRD-1 merge (F-TRD-6.1)
Rscript dev/check-repair-row.R
# fail commit 3e3b83f7 (2026-12-09, docs(roadmap): ...) is the newest shift
#   and no log row names it
# fail: 1 shift(s) without a log row
# exit=1
```

The gate judges only the newest shift, so closing `0604ab7d` alone would not
have made the gate green. Both shifts are now journaled, so neither day is
short by a blocker.

## Rows appended

All three rows were written by `dev/repair.R`, which also emits the metric row
and rerenders the day's report. `--end` used the measured `date -u` hour at the
run, not an invented one.

| row time (UTC) | commit named | commit UTC time | MTTR |
| --- | --- | --- | --- |
| `2026-12-09T21:02Z` | `0604ab7d` | 19:29:59Z | 92 min (5520000 ms) |
| `2026-12-09T21:02Z` | `3e3b83f7` | 20:52:22Z | 10 min (600000 ms) |
| `2026-12-09T21:02Z` | `13ee3519` | 21:02:29Z | 0 min (0 ms) |

`13ee3519` is this task's roadmap-section commit; the row for it is appended
after the commit exists, as the log has always done for a missing row
(`b860c6a5`, `4ca2d16a`, `fa8b40e1`).

## Measured result

```sh
Rscript dev/check-repair-row.R
#   ok   newest shift 13ee3519 (2026-12-09) has a log row; self-test passed
# exit=0
Rscript dev/metrics.R --check
# ok metrics 2026-12-09: 2 file(s), 5 row(s); self-repair log rows up to 2026-12-09: 237
# exit=0
```

`dev/metrics.R --check` also compares the committed
`dev/runlogs/metrics-2026-12-09.md` with a fresh render, so the report is not
stale: it now counts 5 rows in two files (gate + four repair rows).

## Known remainder, not this task

`Rscript dev/check-docs.R` still exits 1, but only for the two orphan reports
the previous merges added without an index link:

```sh
Rscript dev/check-docs.R
#   - docs/metrics/f-trd-1-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
#   - docs/metrics/f-trd-6-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
# exit=1
```

That is `F-TRD-6.4`'s row, as recorded in the F-TRD-6 finding. This report is
linked from `docs/INDEX.md`, so it adds no third orphan. The full
`Rscript dev/check.R` was not run: the task's rules reserve the full gate for
the steward and allow only targeted tests on the touched path.

## Diff

```sh
git diff --name-only e33c5a73
# ROADMAP.md
# dev/runlogs/2026-12-09-repair.jsonl
# dev/runlogs/metrics-2026-12-09.md
# docs/INDEX.md
# docs/metrics/f-trd-6.3-2026-12-10.md
# docs/plans/self-repair-log.md
```

No R code, no test and no closure marker changed.
