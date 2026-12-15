<img src="man/figures/logo.png" align="right" width="150" alt="tidymarkers logo" />

# tidymarkers

<!-- badges: start -->
[![R-CMD-check](https://github.com/Stathmin/tidymarkers/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Stathmin/tidymarkers/actions/workflows/R-CMD-check.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
<!-- badges: end -->

Design and quality control of genetic markers in pure R.

## What it is

tidymarkers is three things at once: a marker design tool for a single
researcher (Level 1), a unified grammar for marker design across chemistries
(Level 2), and infrastructure for community-wide method refinement through
aggregated design traces (Level 3). Each level stands on its own; together
they define a new way to work.

tidymarkers designs marker assays from a reference genome and a variant or
allele table, grades them against a single criterion registry, and returns the
chosen design with the reason every alternative failed. The package works at
two levels: the **plan grammar** for one target,

```r
marker_plan(genome) +
  marker_targets(snp) +
  marker_context(variants = vcf) +
  marker_tech(schemes = "kasp") +
  marker_traps(homeologs) +
  marker_trap_policy("reject") |>
  marker_solve()
```

and the **marker-system layer** for every allele at a locus:
`design_system(alleles, chemistries = ..., context = ...)` composes that same
grammar into a `marker_system`, reconciling the per-allele markers into REF/ALT
arms, allele-by-arm matrices, the selected suite, shared screen counters and
target-scoped trap reports. `marker_schemes()` lists the chemistries;
`marker_schemes_for()` filters them by zygosity task; `marker_readout()`
reports what a marker's readout model does or explicitly does not simulate.

Layers carry identity (`targets`), evidence (`context`, `traps`), chemistry
(`tech`) and policy (`trap_policy`). The public surface is that grammar and the
system composer; the flag-heavy builders are implementation seams (ADR 0225).

## Scientific model

1. **Each chemistry reads its product through one shared layer.** The scheme
   registry (`marker_schemes()`) declares each chemistry's family, readout and
   discrimination mechanism. Allele-specific PCR, CAPS/ARMS digests, fragment
   sizes, probes, guides, melt curves, isothermal products and sequencing reads
   all resolve to one comparable observation via `readout_signal()` and one
   comparison via `adverse_effect()`; the same functions feed selection, layer
   screens and acceptance checks. `marker_design_checks()` evaluates every
   threshold in `marker_criteria()`, and `marker_criteria()$severity` separates
   `blocking` failures (which doom a design) from `warning` failures (which
   move the verdict to `warn`). An unmeasured blocking check is `unknown`, never
   a pass; inapplicable checks are `not_applicable`.
2. **Specificity is a layered screen.** `specificity_seed()` counts 3′-seed
   hits, `in_silico_pcr()` checks paired products and amplicon size, and
   `pcr_gate()` grades tolerated products with the chemistry's 3′-weighted
   mismatch ladder. A marker system batches every unique primer into one
   `marker_screen_system()` pass: when an index is available it gets one
   BLAST+/bowtie/index query for all candidates, otherwise one pattern pass;
   sites are classified exact, body, seed or gapped, paired products and
   hybridisation hits are stored on the markers, and one counter reports the
   query actually made. `competitive_homologs()` supplies polyploid homolog
   traps for the same screen.
3. **Traps are target-scoped.** In a linkage region each target carries its own
   homolog set; a trap on the lead never decides a linked target, and a linked
   fallback is accepted only after its own traps are checked (ADR 0226).
   `marker_traps()` and `marker_trap_policy()` declare the layer and its policy
   (`reject`, `penalise` or `report`); trap hits, trap amplicons and their
   readout outcomes travel with each marker and the system report.
4. **The decision is deterministic and explained.** Hard gates run first;
   survivors are ranked lexicographically by tier; if nothing clears, gates are
   lifted least-grave-first within their declared floors and the least-bad
   candidate is returned with the violated list. `marker_design_checks()`,
   `marker_explain()`, `marker_decision_graph()` and `marker_decision_text()`
   expose the same criteria, thresholds and graph the engine used.
5. **Every result is replayable.** `marker_artefact()` writes hashed inputs,
   engine stamps, parameters, overrides, decisions, checks and reasons;
   `marker_replay()` reruns the artefact; `marker_trace_from_artefact()` and
   the `marker_trace_*()` writers project it into the portable trace schema;
   `marker_record_outcome()` binds a lab result to the same identifier.

The thermodynamic engines are compared, not blended: `thermo_crosscheck()`
reports SantaLucia 2004, Allawi 1998, Sugimoto 1996 and Breslauer 1986
separately, and no disagreement is averaged into a correction factor.

## Record layer and meta-analysis

A design is one row in a record that can be replayed and pooled.
`marker_artefact()` writes hashed inputs, engine stamps, parameters, overrides
and a 19-column decision table; `marker_trace_*()` projects it into
`tidymarkers/trace@1` with no replay copy and no absolute path;
`marker_record_outcome()` binds a lab result (`works` / `fails` / `unknown`) to
the same row, and `marker_outcome_corpus()` reads those rows across artefacts.
Wet-lab calls enter through `marker_calls_import()` and are summarised per
marker and plate by `marker_validation_report()`, which keeps call rate and
concordance apart, names the missing input, and validates a marker only when
the observed comparable calls agree.

That is the meta-analysis path: the same row records the design decision and what
happened when the assay was run, so pooled rows can expose a gate that never
fires, or fires wrongly, and the criteria can be revised under another schema
version. The pooled corpus and the falsification test are not implemented yet;
see `docs/architecture.md` §3 and §7.

## Validated results

| Claim | Evidence |
| --- | --- |
| 3′-seed specificity equals exhaustive enumeration (8/8) | `dev/specificity-oracle.R`, `test-specificity.R` |
| Exact in-silico PCR equals `vmatchPattern` (3/3) | `dev/specificity-oracle.R` (local `results/specificity-oracle.csv`) |
| Tm ranking against measured 4096 19-mers: r = 0.958 | `dev/test.R tm-mm2020` |
| Omsk 51 SNP, full 14.7 Gb indexed screen: 51/51 finished, 8 pass / 34 warn / 6 unknown / 3 fail | `docs/metrics/wave-omsk-2026-12-04.md` |
| KASP marker-level success 50/60 = 83.3% (CAPS/dCAPS opt-in; KASP-only 20/60) | `docs/metrics/kasp-final-2026-12-05.md` |
| Exact off-target is a selection filter: 0 pass assays with >1 exact hit (was 5) | `docs/metrics/t-offtarget-filter-2026-12-07.md` |
| 134 registered literature sources | `inst/extdata/scientific_sources.csv` |
| 233 ledger `test_file` links across 380 ledger rows | `inst/extdata/science_ledger.csv` |
| 221 criterion rows, 0 fitted here | `docs/decision-audit.md` |

Against the 4096 measured 19-mer Tm values the ranking is intact while the level
sits low; three recorded steps account for it (-16.9 °C from the default salt
term, -9.6 °C after the NN-consistent `SantaLucia1998-2` correction, ≈ -5.4 °C
after matching the set's own 1 µM strand), and the offset is recorded, not
corrected away ([`VALIDATION.md`](VALIDATION.md#cross-tool-comparison)).

Every count here is re-derived, not hand-typed. `Rscript dev/check-docs.R`
reads `inst/extdata/` and checks this file against it: 134 registered literature
sources (each with a DOI and an access level), 233 ledger `test_file` links
across 380 ledger rows, and 221 criterion rows in the registry, none of them
fitted here.

## Quick start

```r
fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
genome <- marker_genome(fa) # Rsamtools index
genome$bowtie_index <- marker_bowtie_index(genome, basename = tempfile("quick-"), threads = 1L)
snp <- tibble::tibble(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
plan <- marker_plan(genome) +
  marker_targets(snp) +
  marker_tech(schemes = "kasp")
assay <- marker_solve(plan, flank = 150L, cores = 1L, progress = FALSE)$report$marker[[1]]
assay # prints a summary
marker_design_checks(assay) # row by row, what and why
passes_all(assay) # one verdict over every row
```

Any reference works: a FASTA through `marker_genome()`, a `DNAStringSet`, or a
Bioconductor `BSgenome` through `marker_bsgenome()` (`vignette("custom-genome")`).
`ath_genome()` is the cached TAIR10 demo.

## Architecture

- `R/marker_plan.R` — the plan grammar: `marker_plan()`, `marker_targets()`,
  `marker_context()`, `marker_tech()`, `marker_traps()`, `marker_trap_policy()`,
  `marker_solve()`, `+.marker_plan`.
- `R/marker_system.R`, `R/marker_system_matrix.R` — `design_system()` and the
  per-allele `marker_system` composition, REF/ALT arms, allele matrices and
  suite selection; `R/marker_suite.R` chooses one candidate per allele from the
  shared screen signals.
- `R/marker_schemes.R`, `R/marker_scheme_registry.R`, `R/marker_technology.R` —
  chemistry registry, discovered `scheme_def_*` modules and technology
  composition; one file per chemistry (`R/marker_assemble_kasp.R`,
  `R/marker_caps.R`, `R/marker_arms.R`, `R/marker_hrm.R`, `R/marker_sanger.R`,
  `R/marker_ssr.R`, `R/marker_indel_size.R`, `R/marker_taqman.R`,
  `R/marker_dpcr.R`, `R/marker_duplex.R`, `R/marker_castpcr.R`,
  `R/marker_snapshot.R`, `R/marker_lamp.R`, `R/marker_rpa.R`,
  `R/marker_crispr.R`, `R/marker_asq.R`).
- `R/marker_screen_system.R`, `R/marker_specificity.R`,
  `R/marker_specificity_hits.R`, `R/marker_specificity_pcr.R`,
  `R/marker_specificity_policy.R`, `R/marker_homologs.R`, `R/marker_bowtie.R`,
  `R/marker_fm.R`, `R/marker_genome.R`, `R/marker_index.R` — one-batch marker
  system screen, specificity scans, virtual PCR, mismatch policy and homolog
  traps.
- `R/marker_adverse.R`, `R/marker_layer_screen.R`, `R/marker_readout.R` —
  shared chemistry observations (`readout_signal()`, `adverse_effect()`),
  avoid/haplotype layer screens and readout-model reporting.
- `R/marker_criteria.R`, `R/marker_criteria_table.R`,
  `R/marker_criteria_evidence.R`, `R/marker_checks.R`,
  `R/marker_checks_generic.R`, `R/marker_decision*.R`, `R/marker_risk.R`,
  `R/marker_colours.R` — criterion registry with `blocking`/`warning` severity,
  generic and KASP evaluators, decision graph/render/text and risk grading.
- `R/marker_artefact.R`, `R/marker_trace_schema.R`,
  `R/marker_export_outcomes.R`, `R/marker_export_rocrate.R`,
  `R/marker_calls.R`, `R/marker_outcomes.R`, `R/marker_validate.R` —
  replayable artefacts, portable traces, wet-lab calls, outcomes and the
  outcome corpus.
- `R/marker_plots.R`, `R/marker_plots_map.R`, `R/marker_plot_methods.R`,
  `R/marker_plots_output.R`, `R/marker_result_registry.R` — generic sequence
  maps, ideograms, check tables and per-class plot methods.
- `R/marker_crate.R`, `R/marker_crate_plan.R`, `R/marker_locus_crate.R`,
  `R/marker_panel.R`, `R/optimize_panel.R`, `R/panel_primers.R`,
  `R/panel_from_gwas.R`, `R/marker_performance.R` — crates, panel design,
  analytical-quantity definitions and multi-locus plans. Development-time
  run metrics live in `dev/metrics.R`.

<img src="man/figures/decision-tree.svg" width="470" alt="KASP selection decision tree" />
<img src="man/figures/decision-multiplex.svg" width="470" alt="duplex KASP decision tree" />

The decision tree is data, not prose: `dev/render-decision.R` draws both
figures from `marker_decision_schema()`, the same constants the engine reads,
so the picture cannot drift from the code.

Design decisions live in `docs/adr/`; the layer map, the meta-analysis loop and
the open gaps are in `docs/architecture.md`; the idea inventory from the paper
drafts is `docs/ideas.md`; the API roster is `docs/user-api-surface.csv`; the
generated tool registry is `docs/tool-registry.csv`.

## Scope and limits

`tidymarkers` designs and screens markers; it does not call genotypes from raw
fluorescence, run wet-lab validation, or decide a breeding programme. Those are
separate instruments and separate evidence. A `pass` means the design cleared
the declared gates on the declared reference — not that the assay works in a
field.

## Install

```r
# from GitHub
pak::pak("Stathmin/tidymarkers")
```

System libraries: see `AGENTS.md` (Biostrings, DECIPHER, Rsamtools, Rbowtie,
OligoArrayAux). The package uses a local cache for genome indexes and models.

## Citation and licence

Citation metadata is in `CITATION.cff`; the licence is MIT. Scientific sources
behind the constants are listed with DOIs in
`inst/extdata/scientific_sources.csv`.
