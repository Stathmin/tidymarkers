# data/metrics — run logs, not package data

This directory holds the machine-readable run log written by `dev/metrics.R`
and the day marker written by `dev/steward.sh`:

- `YYYY-MM-DD-<run>.jsonl` — one object per stage: numbers and ids only;
- `metrics-YYYY-MM-DD.md` — the day's report, rendered from those rows;
- `gate-green-YYYY-MM-DD`, `tidy-green`, `roadmap-complete` — merge markers.

It is excluded from the tarball by `.Rbuildignore` and nothing in `R/` reads it.
Human-readable evidence belongs in `docs/metrics/`; test output belongs in
`dev/logs/` (ignored). Do not add a package dataset here: a real dataset would
be `data/*.rda` and would force this directory to move (see
[`docs/layout.md`](../../docs/layout.md)).
