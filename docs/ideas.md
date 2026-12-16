# Ideas in the paper drafts

Four drafts live in `tidymarkers-papers` (outside this repository), written
against `main` @ `25cac9b`:

| Draft | Idea |
| --- | --- |
| `01-tool-paper.md` | One grammar over 20 chemistries; three levels; adversarial validation |
| `02-methodology-paper.md` | The record layer: artefact, trace, decision row; the self-generating corpus |
| `03-perspectives.md` | When a design process becomes self-correcting: C1–C3, falsification, governance |
| `04-case-study.md` | What an audited corpus can and cannot say about published conversion |

This page maps each idea to code and says what is still missing. The drafts are
a snapshot; the code and `ROADMAP.md` are the current authority. Where a draft
count disagrees with the tree, the tree wins.

## 1. Built

| Idea | Where |
| --- | --- |
| One candidate model and gate vocabulary across 20 schemes | `R/marker_plan.R`, `R/marker_decision.R` |
| A decision row wide enough to recompute a count: 19 columns, `stage`, `failed`, `relaxed`, `violated`, `reason`, `discrimination` | `R/marker_artefact.R` |
| Artefact: hashed inputs, engine stamp with `NA` for an absent engine, overrides as their own field, limitations, id excludes `created` | `marker_artefact()` |
| Trace: publication projection, no replay copy, no absolute path, constant `tidymarkers/trace@1`, field-by-field idempotent migration | `R/marker_trace_schema.R` |
| Outcome bound to the design row: `works` / `fails` / `unknown` | `marker_record_outcome()` |
| Corpus reader over many artefacts, with `artefact_id` and relative path; no aggregation | `marker_outcome_corpus()` |
| Criteria as one declaration projected into graph, text and runtime checks | `marker_criteria()`, `marker_decision_schema()` |
| Four thermodynamic parameter sets reported as a matrix, never averaged | `R/marker_thermo.R` |
| Adversarial validation: OligoArrayAux 4.8e-7 °C, Primer3 2.6.1 r = 1.000, TAIR10 8/8 and 3/3, mm2020 r = 0.958 at −16.9 °C | `VALIDATION.md` |
| Two defects found by independent oracles: UNAFold +999.999 sentinel, cross-chromosome PCR pairing | regression tests |
| Conversion registry with definition and decomposition separated; 15 rows, 11 publications, all `calibrated = FALSE` | `inst/extdata/conversion_rates.csv` |
| Soybean worked panel: 85 primers, 36 assays, 364 gate rows; one ALT primer's only exact hit on the wrong chromosome | `inst/extdata/soybean_worked_panel_*.csv` |
| Homeolog two-axis record: allele on the AS 3′ base, subgenome on the common primer's 3′ anchor | `inst/extdata/kasp_homeolog_axes.csv` |
| Patent sequence listing in WIPO ST.26 XML and DOCX | `marker_patent_export()` |
| RO-Crate with PROV-O | `marker_export_rocrate()` |
| Panel crate: artefact, GWAS/dossier sidecars, specificity scan, RO-Crate | `marker_crate()` |
| Pareto front, informativeness, pairwise duplex, many-locus panel | `marker_pareto()`, `marker_informativeness()`, `design_duplex()`, `marker_plan()` + `marker_solve()` |
| The same registry over MCP | `inst/mcp/tools.R` |

## 2. Partial

| Idea | What exists | What is missing |
| --- | --- | --- |
| Meta-analysis of successful and failed designs | Typed decisions, outcomes, corpus reader | No pooled multi-lab corpus; no join of decisions to outcomes; no gate-level rates; no base-rate comparison |
| Position × base × flanking-context discrimination | The record stores the AS 3′ base, its position, the common 3′ base and discrimination | No design-time criterion; Lefever 2019 and Kwok 1990 are read but not turned into a model |
| Homeolog specificity | Two axes named and recorded; PolyMarker's missing field identified | No A/B/D threshold from any experiment |
| Anonymisation | The trace refuses an identifier rather than scrubbing it | The separate guarantee (ZY7) is not implemented |
| Cross-tool comparison | Primer3 2.6.1 and TAIR10 oracles | Draft papers predate later ROADMAP work; check `ROADMAP.md` §ZY20 |
| Licence check in CI | `dev/check-licenses.R` and the workflow step (ZY28) | Drafts still list this as a gap; they are stale here |

## 3. Open

| Idea | Why it matters | Gate |
| --- | --- | --- |
| Pooled corpus (ZY5) | Without it, step 3 of the loop cannot run | Multi-lab traces under one schema; governance for deposit |
| Corpus deposit (Zenodo / ExperimentHub) | A trace is a file, not a citable record | Licence and consent policy; not an agent action |
| Falsification run | The thesis is inert unless pooled rows beat the base rate | Pooled corpus plus assay outcomes |
| Fitted success predictor | Maps design features to assay outcome | Public data has `design_success` rows and zero `assay_outcome` rows |
| Wet-lab data from this group | Closes the cycle here | Assays; none exist |
| 16 Gb wheat specificity scan | Specificity is shown on 119.7 Mb only | Indexed wheat assembly and runtime budget |
| Output bundle | One run id for patent, order, primers, checks, RO-Crate, report | `marker_bundle()` not implemented |
| Vendor-neutral order sheet | `export_primers()` emits IDT/LGC/tidy CSV, but no plate map, modifications, scales, checks and run id in one format | `marker_order_sheet()` not implemented |
| Minimal multiplex set | `design_duplex()` designs pairs; no optimiser picks the smallest compatible set | `optimize_multiplex()` not implemented |
| Pangenome specificity | Off-target over one reference, not assemblies/accessions | `pangenome_specificity()` not implemented |
| GWAS → panel → validation | The programme needs `panel_from_gwas()`, `optimize_panel()`, `validate_panel()`, `call_kasp()` | CandidateProgramme T1/T2/T4/T6 |

## 4. What the drafts refuse to claim

- No new conversion rate: nothing in the case study was assayed.
- No pooled community corpus, no deposit, no anonymisation guarantee.
- No PROV/RO-Crate/CWL/Snakemake conformance (the package has its own record
  layer, not a standard document).
- No fitted success model, no corrected conversion rate for any publication.
- No claim that `tidymarkers` designs better primers than Primer3 or PolyMarker;
  the claim is that the same design can be expressed, audited and compared.
- No homeolog threshold, no 16 Gb wheat scan, no wet-lab evidence.
