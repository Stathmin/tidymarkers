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
aggregated design traces (Level 3). Each level stands on its own; together they
define a new way to work.

A marker is a decision, not an oligo. `tidymarkers` takes a reference and a
variant table, designs allele-specific and common primers, and returns the
candidate that survived the hard gates together with the reason every other
candidate failed. One grammar covers KASP, CAPS/dCAPS, tetra-primer ARMS, HRM,
Sanger, SSR, InDel-size, TaqMan/dPCR, SNaPshot, LAMP/RPA and CRISPR-Dx.

The package is built around a **plan grammar**:

```r
marker_plan(genome) +
  marker_targets(snp) +
  marker_context(variants = vcf) +
  marker_tech(schemes = "snp") +
  marker_traps(homeologs) +
  marker_trap_policy("reject") |>
  marker_solve()
```

Layers carry identity (`targets`), evidence (`context`, `traps`), chemistry
(`tech`) and policy (`trap_policy`). The public surface is that grammar; the
flag-heavy builders are implementation seams (ADR 0225).

tidymarkers is three things at once: a marker design tool for a single
researcher (Level 1), a unified grammar for marker design across chemistries
(Level 2), and infrastructure for community-wide method refinement through
aggregated design traces (Level 3). Each level stands on its own; together
they define a new way to work.

## Scientific model

1. **Allele specificity is 3′-anchored.** The AS primer discriminates at its
   3′ base; the common primer is free to move. Discrimination is scored by
   `DECIPHER` (Taq-aware), with thermodynamics from `TmCalculator` and
   OligoArrayAux. A pair that cannot separate REF from ALT is rejected before
   ranking, not after.
2. **Specificity is layered, not one BLAST call.** `specificity_seed()` counts
   3′-seed hits; `in_silico_pcr()` checks paired products and amplicon size;
   `pcr_gate()` scans at radius 1–2 with the chemistry's 3′-weighted ladder and
   treats a second tolerated product as a failure; `competitive_homologs()`
   finds homeologs/paralogs for polyploids. Exact off-target is a diagnostic,
   not the selection rule.
3. **Traps are target-scoped.** In a linkage region each target has its own
   homolog set; a trap on the lead never decides the linked target, and a linked
   fallback is accepted only after its own traps are checked (ADR 0226).
4. **The decision is deterministic and explained.** Hard gates run first;
   survivors are ranked lexicographically by tier; if nothing clears, gates are
   lifted least-grave-first and the least-bad candidate is returned with the
   violated list. `marker_design_checks()`, `marker_explain()` and
   `marker_decision_text()` expose the same table the engine used.
5. **Every result is replayable.** `marker_artefact()` writes hashed inputs,
   decisions, checks and reasons; `marker_replay()` reruns the artefact, and
   `marker_record_outcome()` binds a lab result to the same id.

The thermodynamic engines are compared, not blended: `thermo_crosscheck()`
reports SantaLucia 2004, Allawi 1998, Sugimoto 1996 and Breslauer 1986
separately, and no disagreement is averaged into a correction factor. Against
the 4096 measured 19-mer Tm values the ranking is intact while the level sits
low; three recorded steps account for it (−16.9 °C from the default salt term,
−9.6 °C after the NN-consistent `SantaLucia1998-2` correction, ≈ −5.4 °C after
matching the set's own 1 µM strand), and the offset is recorded, not corrected
away; the full comparison is in
[`VALIDATION.md`](VALIDATION.md#cross-tool-comparison).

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
fires, or fires wrongly, and the criteria can be revised under a new schema
version. The pooled corpus and the falsification test are not implemented yet;
see `docs/architecture.md` §3 and §7.

## Validated results

| Claim | Evidence |
| --- | --- |
| 3′-seed specificity equals exhaustive enumeration (8/8) | `dev/specificity-oracle.R`, `test-specificity.R` |
| Exact in-silico PCR equals `vmatchPattern` (3/3) | `results/specificity-oracle.csv` |
| Tm ranking against measured 4096 19-mers: r = 0.958 | `dev/test.R tm-mm2020` |
| Omsk 51 SNP, full 14.7 Gb indexed screen: 51/51 finished, 8 pass / 34 warn / 6 unknown / 3 fail | `docs/metrics/wave-omsk-2026-12-04.md` |
| KASP marker-level success 50/60 = 83.3% (CAPS/dCAPS opt-in; KASP-only 20/60) | `docs/metrics/kasp-final-2026-12-05.md` |
| Exact off-target is a selection filter: 0 pass assays with >1 exact hit (was 5) | `docs/metrics/t-offtarget-filter-2026-12-07.md` |
| 134 registered literature sources | `inst/extdata/scientific_sources.csv` |
| 230 ledger `test_file` links across 377 ledger rows | `inst/extdata/science_ledger.csv` |
| 216 criterion rows, 0 fitted here | `docs/decision-audit.md` |

The thermodynamic engines are compared, not blended. Against the 4096 measured
19-mer Tm values the ranking is intact while the level sits low; three recorded
steps account for it (-16.9 °C from the default salt term, -9.6 °C after the
NN-consistent `SantaLucia1998-2` correction, ≈ -5.4 °C after matching the set's
own 1 µM strand), and the offset is recorded, not corrected away
([`VALIDATION.md`](VALIDATION.md#cross-tool-comparison)).

Every count here is re-derived, not hand-typed. `Rscript dev/check-docs.R`
reads `inst/extdata/` and checks this file against it: 134 registered literature
sources (each with a DOI and an access level), 230 ledger `test_file` links
across 377 ledger rows, and 216 criterion rows in the registry, none of them
fitted here.

## Quick start

```r
fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
genome <- read_genome_fasta(fa) # Rsamtools index
snp <- tibble::tibble(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
plan <- marker_plan(genome) +
  marker_targets(snp) +
  marker_tech(schemes = "snp")
assay <- marker_solve(plan, flank = 150L, cores = 1L, progress = FALSE)$report$marker[[1]]
assay # prints a summary
marker_design_checks(assay) # row by row, what and why
passes_all(assay) # one verdict over every row
```

Any reference works: FASTA through `marker_genome()` / `read_genome_fasta()`,
a `DNAStringSet`, or a Bioconductor `BSgenome` (`vignette("custom-genome")`).
`ath_genome()` is the cached TAIR10 demo.

## Architecture

- `R/marker_plan.R` — the grammar: `marker_plan()`, `marker_targets()`,
  `marker_context()`, `marker_tech()`, `marker_traps()`, `marker_trap_policy()`,
  `marker_solve()`, `+.marker_plan`.
- `R/marker_assemble_kasp.R`, `R/marker_*_marker.R` — chemistry builders behind
  the grammar (KASP, CAPS, HRM, Sanger, SSR, probe, isothermal, CRISPR).
- `R/marker_specificity*.R`, `R/marker_homologs.R`, `R/marker_bowtie.R` —
  specificity, virtual PCR, homolog traps.
- `R/marker_crate.R`, `R/marker_panel.R` — many-locus plans, panel design and
  reproducible artefacts.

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
