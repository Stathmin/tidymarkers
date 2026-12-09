# Repository layout

One table for the top level. If an entry is not here, it does not belong at the
top level. `CONTRIBUTING.md` states the rule for adding a file; this page states
where the existing ones live.

## Directories

| Path | Holds | Ships in the tarball? |
| --- | --- | --- |
| `R/` | exported functions and internal helpers, one layer per file family | yes |
| `man/` | generated Rd and `man/figures/` | yes |
| `tests/` | testthat suite and fixtures | yes |
| `vignettes/` | the articles and their figures | yes |
| `inst/` | `inst/extdata/` evidence tables, MCP registry, Python helpers | yes |
| `data-raw/` | generators for `inst/extdata/`, source reads behind the rules | no |
| `dev/runlogs/` | machine run logs (JSONL) and the daily report; **not** package data | no |
| `data/metrics/` | ops gate markers read by the nightly KASP bench (`tidy-green`); **not** package data | no |
| `docs/` | ADR, decisions, metrics reports, plans, generated artifacts, architecture, ideas, this page | no |
| `dev/` | the gate (`check.R`, `test.R`), benchmarks, renderers, `dev/lecture/`, `dev/logs/` (ignored) | no |
| `results/` | git-ignored benchmark outputs from `dev/` scripts; regenerable | no |
| `.tools/` | downloaded engines and the vendored ELK layout sources | no |
| `.agents/` | the canonical repo skills | no |
| `.cursor/` | a symlink view of `.agents/skills` | no |
| `.github/` | CI workflows and issue templates | no |
| `docker/` | container build and entrypoint | no |
| `po/` | translation catalogue (Russian) | yes |
| `revdep/` | CRAN reverse-dependency notes | no |

## Files

| Path | Holds |
| --- | --- |
| `DESCRIPTION`, `NAMESPACE`, `LICENSE`, `LICENSE.md` | package metadata |
| `README.md` | the public entry point: scope, levels, validated results, quick start |
| `VALIDATION.md` | the evidence accounting behind the rules |
| `ROADMAP.md`, `NEWS.md` | internal queue and changelog (Russian by convention) |
| `CONTRIBUTING.md`, `AGENTS.md`, `CREDITS.md`, `CODE_OF_CONDUCT.md`, `SECURITY.md` | contribution and conduct |
| `CITATION.cff`, `cran-comments.md`, `_pkgdown.yml`, `renv.lock`, `tidymarkers.Rproj` | release and tooling metadata |
| `_quarto.yml` | project config for `dev/lecture/kasp-slides.qmd` |

## Rules

- **Three kinds of metrics, three homes.** Machine logs go to `dev/runlogs/`;
  human reports go to `docs/metrics/`; test and gate logs go to `dev/logs/`
  (ignored). Never put a run log in `inst/extdata/`.
- **Evidence vs generation.** A file a test reads lives in `inst/extdata/`; the
  script that produced it lives in `data-raw/`.
- **Generated artifacts** go to `docs/generated/`, `man/figures/` or
  `vignettes/figures/`; never the repository root.
- **Scratch** goes to `/tmp/opencode` or a worktree, never into the repository.
- **Dated reports** are `YYYY-MM-DD-topic.md` under `docs/metrics/`.
- **ADRs** are `NNNN-slug.md` under `docs/adr/`; a path move updates a link,
  never the decision text.
- `dev/runlogs/` holds machine run logs, not `data/*.rda`; `data/` is reserved
  for real package datasets. The one exception is `data/metrics/`: the nightly
  KASP bench reads its gate marker from that path (`.Rbuildignore` keeps it out
  of the tarball). The 2026-12-08 move from `data/metrics/` updated the writer,
  the steward markers and the historical links.
