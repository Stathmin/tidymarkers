# ADR 0198 — A journal day is the UTC day of the instant it names

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0012, ADR 0080, ADR 0184, ZV266

## Context

The self-repair log dates every row in UTC: `2026-11-29T22:40Z`. Three readers
took the day from somewhere else:

| reader | day it used | what the day names |
| --- | --- | --- |
| `dev/check-repair-row.R` | `git log --date=format-local:%Y-%m-%d` | the host's calendar |
| `dev/repair.R` | `format(Sys.Date())` | the operator's calendar |
| `dev/metrics.R` (`--check`, `--report`, `--baseline`) | `format(Sys.Date())` | the operator's calendar |

`--date=format-local` is the host zone by definition, and `Sys.Date()` is the
host's day; the log cell is UTC. The mismatch is invisible on a host at UTC and
decides the answer anywhere else.

Measured on this tree (host at UTC+3):

```text
$ git log -n3 --date=format-local:%Y-%m-%d --format=%h%x1f%ct%x1f%cd
0dfce4fc  1795970077  2026-11-29        # host MSK
$ TZ=Pacific/Kiritimati git log ...
0dfce4fc  1795970077  2026-11-30        # the same commit, "another day"
```

The gate then reddens a correct journal — the ZV266 commit is `16:34Z` on
2026-11-29, and under `TZ=Pacific/Kiritimati` it becomes a shift with no row dated
2026-11-30:

```text
fail commit ae8a206a (2026-11-30, ...) is a shift with no self-repair log row dated 2026-11-30
```

The writer splits the row from its metric. `dev/repair.R` appends
`| 2026-11-29T22:40Z | ... |` but files the missing-time metric by the operator's
day:

```text
ok repair /tmp/.../2026-11-30-repair.jsonl
row: | 2026-11-29T22:40Z | probe | ... |
```

So the 2026-11-29 report does not count that repair, and MTTR for the day is
short by one — the same class of silent undercount that ZV241 named for a fix
with no row at all.

## Decision

1. The day is derived from the instant, in UTC: `format(time, "%Y-%m-%d", tz =
   "UTC")`. `read_commits()` reads the committer epoch (`%ct`) and formats the
   day from it; it no longer reads `%cd`.
2. `dev/repair.R` files the metric and its report under the UTC day of `ended`,
   the same instant its row's first cell names. `--date` still overrides it.
3. `dev/metrics.R`'s `utc_day()` is the default for `--date`, `--check`,
   `--report` and `--baseline`; an explicit day is unchanged.
4. The gate measures the rule on every run: `selftest_history()` sets
   `TZ=Pacific/Kiritimati` (UTC+14), reads the commits, and refuses any row whose
   day is not the UTC day of its epoch. A host-clock read cannot pass the test.

## Consequences

- The gate is green at `16:34Z` under `TZ=Pacific/Kiritimati`,
  `TZ=America/New_York` and the host zone; before the change it failed under the
  first two.
- A repair row and its metric file always name the same day, so
  `dev/metrics.R --check <day>` counts the row it is asked about.
- The operator can still file a report under another day with `--date`; the
  default is the UTC day, not the calendar on the wall.
- A historical report that was filed under a local day keeps its name: the
  default changes future runs, it does not rewrite committed files.
