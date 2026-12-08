# dev/ — what each script is for

`dev/` is the lab notebook: the gate, the benchmarks, the renderers and the
provenance scripts behind the numbers in `docs/metrics/` and the ADRs. None of
it ships (`.Rbuildignore`).

A script's name is its category. Every new `dev/*.R` is added to this table in
the same commit; an unlisted script is removed or moved to `dev/archive/`.

## Gate and CI

Run by `Rscript dev/check.R` or `.github/workflows/R-CMD-check.yaml`:

`check.R`, `test.R`, `install-deps.R`, `metrics.R`, `repair.R`, `steward.sh`,
`artifacts.R`, `render-all.R`, `render-decision.R`, `render-gallery.R`,
`render-targets.R`, `mcp-schema.R`, `namespace-read.R`, `audit-deps.R`,
`audit-remainders.R`, `ci-status.R`, `fetch-rebase.R`, `warm-demo-cache.R`,
`graphify-health.R`, `graphify-calls.R`, `graphify-faithfulness.R`,
`graphify-handrolled.R`, `check-*.R` (one gate each).

`profile.R` is the R profiler; the PCR-gate budget in `T-PCR-GATE-PERF` uses it.

## Benchmarks and measurements

These produce the numbers a report or ADR cites. They are run by hand, not by
the gate:

`bench.R`, `bench-*.R`, `compare-thermo.R`, `cross-tool-sweep.R`,
`primer3-crosscheck.R`, `specificity-oracle.R`, `validation-*.R`,
`success-model.R`, `single-score-baseline.R`, `step-cost.R`,
`tm-reanchor-measure.R`, `offtarget-audit.R`, `panel-*.R`, `perf-gate.R`,
`profile-gif.R`, `proc-mem.R`, `mutation-test.R`, `omsk-kasp-repro.R`,
`polyploid-traps-omsk.R`, `duckdb-aggregation-bench.R`, `probe-*.R`,
`z8-harness.R`.

## Data preparation

`build-gwas-locus-crates.R`, `build-soybean-crate-fixture.R`, `dump-dags.R`,
`relabel-bonsai.R`, `template-code.R`.

## Archived

No code outside this directory reads these; they are kept for the record:

- `archive/dissect-targets.R`
- `archive/graphify-claims.R`
- `archive/haplotype-panel.R`
- `archive/render-plots.R`
- `archive/render-screen.R`
- `archive/soybean-phasing.R`

## Logs

- `dev/runlogs/` — machine run logs and merge markers (`dev/metrics.R`,
  `dev/steward.sh`).
- `dev/logs/` — test output, ignored.
