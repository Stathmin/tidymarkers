# Architecture

`tidymarkers` is three things at once: a tool for one researcher, a grammar
across chemistries, and the record layer that makes a meta-analysis of
successful and failed designs possible. The first two are the API; the third is
why the API is shaped the way it is.

The draft papers in `tidymarkers-papers` (outside this repository) state the
argument; this page states the implementation and records where the argument and
the code disagree.

## 1. Three levels

| Level | What it is | Where it lives |
| --- | --- | --- |
| 1 — tool | Design, score, export, record the lab result | the public functions |
| 2 — grammar | One candidate model and one gate vocabulary across 20 schemes | `R/marker_plan.R`, `R/marker_decision.R` |
| 3 — infrastructure | Typed decisions + outcomes pooled into evidence for revising the criteria | `R/marker_artefact.R`, `R/marker_trace_schema.R`, `R/marker_outcomes.R` |

Level 3 is a thesis with a falsification condition, not a claim that a community
exists. The corpus and the deposit are not implemented (see §7).

## 2. Layers

### 2.1 Plan grammar

`marker_plan()` + `marker_targets()` + `marker_context()` + `marker_tech()` +
`marker_traps()` + `marker_trap_policy()` + `marker_solve()`. The grammar is the
public API; flag-heavy builders are implementation seams (ADR 0225). Traps are
plan layers, not arguments (ADR 0224).

### 2.2 Criteria and decision

One declaration, `marker_criteria()`, generates the decision graph
(`marker_decision_schema()`), the text export (`marker_decision_text()`) and the
runtime checks (`marker_design_checks()`). Four properties follow:

- **Gates are siblings.** Within a stage they are evaluated on the same
  candidate set and AND-joined; the engine does not short-circuit them, so a
  reader sees every gate a candidate failed.
- **Two orders.** Each stage declares a listing order (grave and cheap first)
  and a relaxation order (mildest trade-off first). They are separate on
  purpose.
- **Soft-gate ladder.** A failing join descends the ladder; each rung that
  unblocks rejoins the survivors, and a spent ladder dooms the candidate.
- **Survivors are ranked, never gated.** Acceptance is a later, separate check
  (`checks.csv`).

### 2.3 Chemistries

Twenty schemes (`snp`, `indel`, `multi`, `duplex`, `lax`, `asq`, `primer`, `caps`,
`arms`, `hrm`, `ssr`, `indel_size`, `taqman`, `dpcr`, `snapshot`, `castpcr`,
`lamp`, `rpa`, `crispr`, `sanger`) share one candidate model. Builders live in
`R/marker_assemble*.R` and `R/marker_*_marker.R`; the shared KASP path is
`R/marker_assemble_kasp.R`.

### 2.4 Specificity

Layered, not one BLAST call:

1. `specificity_seed()` counts 3′-seed hits.
2. `in_silico_pcr()` checks paired products and amplicon size.
3. `pcr_gate()` scans at radius 1–2 with the chemistry's 3′-weighted ladder and
   treats a second tolerated product as a failure.
4. `competitive_homologs()` finds homeologs/paralogs for polyploids.

Exact off-target is a diagnostic and a selection filter, not the selection rule.

### 2.5 Record layer: artefact

`marker_artefact()` writes the record a single reader can replay:

| File | Contents |
| --- | --- |
| `artefact.json` | hashed inputs, package version and git SHA, every engine version, parameters, overrides, limitations |
| `decisions.csv` | one row per target × chemistry, 19 columns including `stage`, `failed`, `relaxed`, `violated`, `reason`, `discrimination` |
| `checks.csv` | the acceptance checks as evaluated |
| `targets.csv` | the input targets, normalised |
| `signals.csv` | regional plan only |
| `solved.rds` | the faithful object `marker_replay()` re-runs |

Five rules make the record comparable rather than merely documentary:

1. An absent engine is `NA`, never omitted.
2. Overrides are their own field; a pass under a loosened limit is not a pass
   under the default.
3. Limitations travel with the record.
4. The identity excludes `created`; two runs of the same plan share an id.
5. The decision table is wide on purpose; a count can be recomputed and checked.

### 2.6 Record layer: trace

`marker_trace_from_artefact()` projects the artefact into the publication format:
no replay copy, no absolute path, same provenance and decisions.
`TRACE_SCHEMA <- "tidymarkers/trace@1"` is a constant, not an option.
`marker_trace_write()` / `marker_trace_read()` migrate field by field and are
idempotent; an unknown or newer schema aborts and names the version. The code
carries 16 fields in `TRACE_FIELDS`; the draft paper counts 15 because it omits
`contract`.

A trace refuses an identifier in the first place; it does not scrub one
afterwards. Anonymisation is a separate promise.

### 2.7 Outcomes and the corpus

`marker_record_outcome()` appends `works` / `fails` / `unknown` to the artefact
that produced the design. `marker_outcomes()` reads one artefact;
`marker_outcome_corpus()` walks a directory, binds every `outcomes.csv`, and adds
`artefact_id` and the relative artefact path. Nothing is aggregated: rows from
different designs are not comparable until a laboratory says they are.

This is the meta-package in the only sense the package implements: **the same
row that records a design decision also records what happened when the assay was
run.** No separate annotation effort is required; the design run is the
annotation.

### 2.8 Outputs

| Output | Function |
| --- | --- |
| Design tables + artefact | `marker_export()` |
| Vendor primer order (IDT, LGC, tidy CSV) | `export_primers()` |
| Patent sequence listing (WIPO ST.26 XML, DOCX) | `marker_patent_export()` |
| RO-Crate with PROV-O | `marker_export_rocrate()` |
| Panel crate (artefact, GWAS/dossier sidecars, specificity, RO-Crate) | `marker_crate()` |
| Many-locus panel | `marker_plan()` + `marker_solve()` |
| Pairwise duplex design | `design_duplex()` |
| Candidate Pareto front | `marker_pareto()` |
| Marker informativeness (PIC, heterozygosity) | `marker_informativeness()` |
| Plots | `marker_plot()`, `plot_*()` |
| Agent surface | MCP registry in `inst/mcp/tools.R` |

The MCP `design_system` tool mirrors `design_system()` over JSON:
`genome_path` is the FASTA file, `alleles` rows are `{allele, chrom, pos, ref,
alt}`, `schemes` is the chemistry allow-list, and the optional `traps` array
carries homolog rows `{sequence, target_id?, homolog_id?, chrom?, start?, end?,
n_ins?, n_del?}` accepted by `marker_traps()`; `policy` is one of `reject`,
`penalise` or `report`. The handler validates the closed schema and passes the
`marker_traps()` data frame and `marker_trap_policy()` value into
`design_system()` unchanged, so the MCP result and the R result use the same
trap screen and verdict policy.

## 3. The meta-analysis loop

The point of the record layer is one loop:

1. A design run produces typed decision rows — every candidate, every gate it
   failed, every override that admitted it.
2. An assay outcome is attached to the same row in the same vocabulary.
3. Pooled rows across laboratories expose a criterion that never fires, or
   fires wrongly: a gate that rejects every candidate it ever saw, or admits
   candidates that later fail.
4. The criteria declaration is revised and the schema version advances, so
   records before and after the revision stay distinguishable.

Eligibility conditions (paper 03): several failing alternatives per target (C1),
a typed decision space (C2), and a measurable outcome independent of the
selection (C3). Allele-specific marker design meets C1 and C2 and has the
vocabulary for C3; no wet-lab outcome from this group exists, so the cycle has
never been closed here.

**Falsification condition.** If pooled decision rows from two or more
laboratories cannot predict an unseen assay's outcome better than the constant
base rate for that chemistry, the thesis is false for this corpus. It has not
been run.

## 4. What the record can already say

The scoped case study (paper 04) audits published conversion without pooling:

- 15 conversion rows cover 11 publications; 4 are fully decomposed, 11 give a
  start and an end only. Every row is `calibrated = FALSE` and its
  `conversion_definition` is one of `design` / `work` / `usable`.
- `steele2025_rice_kasp` reports 4000 / 3371 / 3366 / 635, and 3366 + 635 =
  4001. The discrepancy is recorded as published, not repaired.
- In an 85-primer soybean panel, one ALT primer's only exact-genome match is on
  chromosome 1, not its target chromosome 18. A primer table would have hidden
  it; the hit table does not.
- The homeolog axis is two axes carried by different primers: the allele by the
  AS primers' 3′ base, the subgenome by the common primer's 3′ anchor
  (`inst/extdata/kasp_homeolog_axes.csv`, from Grewal 2020 Data S5).

## 5. Invariants

- **Policy as data.** The published graph cannot drift from the code because
  both are projections of one declaration.
- **Absent is not default.** A missing engine, a missing check and a `not_run`
  are recorded as such.
- **Identity excludes time.** Same plan, same id.
- **No fabricated provenance.** Missing keys and unavailable engines refuse with
  a cause chain.
- **Identity is not anonymisation.**
- **Outcomes are ordinal, not probabilities.**
- **A criterion nobody can fail says nothing.** Every acceptance criterion needs
  a mutation that trips it, or a recorded reason why not.

## 6. Evidence layer

The claims in the papers are drawn from committed files, not prose:
`inst/extdata/scientific_sources.csv`, `science_ledger.csv`,
`scientific_backlog.csv`, `conversion_rates.csv`, `kasp_homeolog_axes.csv`, and
the soybean worked panel. `VALIDATION.md` is the human-readable projection.
`test-trace-schema.R`, `test-science-ledger.R`, `test-scientific-data.R` and
`test-falsifiable.R` guard the layer itself.

## 7. Open gaps

| Gap | State |
| --- | --- |
| Position × base × flanking-context discrimination criterion | Not modelled; Lefever 2019 and Kwok 1990 are read but no design-time criterion exists |
| Homeolog A/B/D threshold | Two axes named; no experiment establishes a threshold |
| 16 Gb wheat specificity scan | Demonstrated on 119.7 Mb TAIR10 only |
| Pooled multi-lab corpus | `marker_outcome_corpus()` reads a directory; no published corpus exists (ZY5 open) |
| Corpus deposit (Zenodo / ExperimentHub) | Not implemented |
| Fitted success predictor | No model; public data has `design_success` rows and zero `assay_outcome` rows |
| Wet-lab data from this group | None |
| Cross-tool sweep | Draft papers predate later ROADMAP work; check `ROADMAP.md` §ZY20 for current status |
| Anonymisation guarantee | Separate promise (ZY7), not part of the trace |

## 8. Decisions

- ADR 0224 — homolog traps are two layers of the plan grammar.
- ADR 0225 — the public API is the plan grammar; a public entry takes at most
  eight arguments.
- ADR 0220 — marker crate contract.
- ADR 0226 — target-scoped traps and trap-aware linkage fallback.
