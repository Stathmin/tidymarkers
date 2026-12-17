# tidymarkers — documentation index

Canonical entry point for every document in the repository. `dev/check-docs.R`
verifies that each document is linked from this page and that every relative
link resolves; `dev/check-artifacts.R` verifies the artifact graph.

## Project

- [README](../README.md) — what the package is, install, quick start, decision trees.
- [docs/architecture](architecture.md) — layers, record, meta-analysis loop, open gaps.
- [docs/ideas](ideas.md) — what the paper drafts propose, built / partial / open.
- [docs/layout](layout.md) — the top-level map, the three metrics homes and the rules for adding a file.
- [docs/debug](debug.md) — the debugging log.
- [AGENTS](../AGENTS.md) — agent instructions and the environment to run in.
- [CONTRIBUTING](../CONTRIBUTING.md) — conventions, scope and the merge gate.
- [CREDITS](../CREDITS.md) — contributor record and how work is ranked here.
- [ROADMAP](../ROADMAP.md) — the open queue (ZA8 is this docs/artifacts layer).
- [docs/roadmap-archive-2026](roadmap-archive-2026.md) — closed ROADMAP sections, moved verbatim.
- [NEWS](../NEWS.md) — changelog.
- [docs/news-archive-2026](news-archive-2026.md) — closed NEWS entries, moved verbatim.
- [VALIDATION](../VALIDATION.md) — what is checked against external evidence,
  what is not, and where the gaps are.

## Vignettes

Marker chemistries:

- [KASP and allele-specific designs](../vignettes/markers-kasp.Rmd) — `snp`,
  `indel`, `multi`, `duplex`, `lax`, `asq`, `primer`.
- [Gel and melt designs](../vignettes/markers-gel.Rmd) — `caps`, `arms`, `hrm`,
  `ssr`, `indel_size`.
- [Probe designs](../vignettes/markers-probe.Rmd) — `taqman`, `dpcr`,
  `snapshot`, `castpcr`.
- [Isothermal designs](../vignettes/markers-isothermal.Rmd) — `lamp`, `rpa`.
- [CRISPR and Sanger sequencing](../vignettes/markers-crispr-sequencing.Rmd) —
  `crispr`, `sanger`.

Other vignettes:

- [Vignette index](../vignettes/index.Rmd) — one page into all of them.
- [KASP introduction](../vignettes/kasp-intro.Rmd)
- [Custom genome](../vignettes/custom-genome.Rmd)
- [Reading results](../vignettes/reading-results.Rmd)

## Developer docs

- [dev/README](../dev/README.md) — the internal checks, renderers and benchmarks.
- [dev/INDEX](../dev/INDEX.md) — which script is gate, bench, data prep or archive.
- [dev/dag-rebuild-plan](../dev/dag-rebuild-plan.md) — the decision-DAG rebuild
  (closed 2026-11-19, §8): plan, invariants (C1–C14), agent scopes.
- [dev/bench-kasp-success-2026-11-30](../dev/bench-kasp-success-2026-11-30.md)
  — the T1 KASP yield bench: 60-SNP cohort, settings table, measured success
  rate and the named causes that keep 80–90% out of reach settings-only.
- [docs/plans/2026-11-27-integration-3day](plans/2026-11-27-integration-3day.md)
  — the three-day integration programme: J1–J7, parallel streams, gates and
  failure criteria.
- [docs/plans/day-1-gate](plans/day-1-gate.md) — the Day-1 state report and
  merge-marker evidence.
- [docs/plans/day-2-gate](plans/day-2-gate.md) — the Day-2 panel, loop and
  scale gate: runs, counts and the two open items.
- [docs/plans/self-repair-log](plans/self-repair-log.md) — the append-only
  blocker and repair log for the programme.
- [docs/plans/2026-12-12-design-system](plans/2026-12-12-design-system.md) —
  the unified `design_system()` plan: the current-surface audit, the
  `alleles` table, the system result, the zygosity-filter phase and the MCP
  tool (ADR 0229).
- [docs/plans/2026-12-15-arabidopsis-examples](plans/2026-12-15-arabidopsis-examples.md)
  — cache-only Arabidopsis worked examples over 20 genes and the scenario
  matrix (multiallelic, traps/policies, indels, dense SNPs, 70 kb regions,
  multi-chemistry complex genes).
- [docs/plans/2026-12-16-soy-handoff-acceptance](plans/2026-12-16-soy-handoff-acceptance.md)
  — plan-native acceptance of the GWASILIY 81-locus field handoff: inputs,
  gates, run counts, cached bowtie index and the 159-digital gap.
- [docs/metrics/claims-audit-2026-12-13](metrics/claims-audit-2026-12-13.md)
  — every ledger test row deleted by the evidence conversion, with the extract
  it names and why no package function consumes the number.
- [docs/metrics/claims-provenance-2026-11-30](metrics/claims-provenance-2026-11-30.md)
  — the T2 provenance check: which SNP a claim actually reads, the six linkage
  fields in `claims.tsv`/`patent-markers.csv`, and the forced linked fallback.
- [KASP false rejections](metrics/kasp-false-rejections-2026-12-01.md)
  — the T1b autopsy: which acceptance row rejected each of the 60 SNPs, the
  single-lift ceiling, and the `plant_m` profile.
- [KASP optimization](metrics/kasp-optimization-2026-12-01.md)
  — the T1c algorithm change: beam over AS placements, the caller's COM GC
  window, the six-profile oracle, the selected-loci panel rate and the
  `plant_x` counterfactual.
- [KASP + CAPS wave](metrics/wave-kasp-2026-12-04.md)
  — the same 60 SNPs: `plant_m` KASP at 33.3%, and 83.3% marker success with
  the opt-in CAPS/dCAPS route, zero specificity failures; the ten remaining
  loci and the slice limits.
- [Panel multiplex](metrics/panel-multiplex-2026-12-04.md)
  — the R2-T.1 packing of the T3 panel's 59 unique primer sets under the
  declared duplex gates: 59 → 43 reactions, the 32 assays blocked by their own
  primer screen, and why the cross-dimer rule is the binding constraint.
- [Panel redesign](metrics/roadmap-2026-12-05-r2t2.md)
  — the R2-T.2 wave: re-running the KASP designer at HEAD fixes 8 of the 32
  self-failing sets (27/59 → 35/59), taking the strict pack from 43 to 36
  reactions with no gate moved; the 24 remaining and the run-6 soft floor.
- [A clean COM is not a better COM](metrics/roadmap-2026-12-05-r2t3.md)
  — R2-T.3 measured and rejected: preferring a run ≤ 5 COM changes no assay
  (36 → 36) because every pool-clean COM fails a real Tm or amplicon gate;
  the rerun script and the per-locus gate evidence.
- [A clean AS pair beats discrimination](metrics/roadmap-2026-12-05-r2t4.md)
  — R2-T.4: 24 of 32 wave loci had a clean AS pair and 12 selected run 6
  anyway; `tier0` takes the panel from 36 to 33 reactions (35/59 → 40/59)
  without moving the gate, leaving 19 sets.
- [R2-T.4 landed in main](metrics/roadmap-2026-12-06-integration.md)
  — the integration step: main re-runs the same bench on `redesign-tier0.csv`
  and confirms 36 → 33 strict reactions (40/59 screen-clean) with the exact
  packer proving 33 is the minimum on the new set.
- [Exact packer](metrics/roadmap-2026-12-06.md)
  — the R2-T.5 wave: branch-and-bound on the same gates proves that the greedy
  36 (and 43 on the plain panel) is already the minimum, so packing is retired
  as a lever; cross-only drops 21 → 18 as a diagnostic only.
- [A multiplex-clean AS+COM trio beats a dirty one](metrics/roadmap-2026-12-06-r2t6.md)
  — the R2-T.6 wave: 11 of 19 residual loci had multiplex-clean rows, but
  most were palindromic or failed a pair gate; preferring the clean trio takes
  the panel from 33 to 31 reactions (40/59 → 42/59) with no gate moved,
  leaving 17 sets. The stronger variant that also accepted palindromic rows
  was rejected: it lost one cohort pass.
- [The AS beam walks to a multiplex-clean trio](metrics/roadmap-2026-12-06-r2t7.md)
  — the R2-T.7 wave: `tier0` ranks the clean trio but does not gate it, so the
  beam stopped at the first ranked pick and `as_beam` changed nothing. Keeping
  the first pick as a fallback and walking to the first clean trio takes the
  panel from 31 to 30 reactions (42/59 → 45/59), 14 → 16 groups, no set lost.
  The 60-locus cohort keeps its total (43), but `default` gains a pass and
  `plant_m` loses one; requiring a gate-clean pick too was rejected (20/21).
- [Wider candidate window](metrics/roadmap-2026-12-06-r2t8.md)
  — the R2-T.8 wave: widening `as_lengths`/`com_gaps` and trying profiles in
  order fixes 2 of the 14 residual sets (45/59 → 47/59) and takes the panel
  from 30 to 29 reactions; the other 11 fail on an allele-shared AS
  palindrome that no length window removes, so the window is retired as a
  lever and the next step must change the design class.
- [An internal stabilising mismatch rescues a palindromic AS](metrics/roadmap-2026-12-06-r2t9.md)
  — the R2-T.9 wave: when the chosen AS 6-mer is its own reverse complement, a
  one-shot retry over internal stabilising mismatch positions finds a clean
  trio. The retry is kept only when its trio passes the multiplex screen, so it
  cannot trade a sound design for a broken one: the panel goes from 29 to 24
  reactions (47/59 → 52/59), 12 → 7 singles, and the 60-locus cohort gains two
  passes with none lost.
- [Widening the COM pool changes nothing](metrics/roadmap-2026-12-06-r2t10.md)
  — the R2-T.10 probe on the seven residual sets: `com_gaps = 10:200` and
  `com_lengths = 18:35` change the COM for four sets but make no trio clean;
  three sets fail on the AS pair itself and three on the COM self-dimer at the
  Tm target. Recorded as `no_gain`; the ceiling of seven is accepted for this
  design class.
- [Wide stabilising-mismatch grid](metrics/roadmap-2026-12-06-r2t11.md)
  — the R2-T.11 wave: the AS retry's mismatch grid stops at position 12 by
  construction, not physics, so it now runs to the primer's 5'-penultimate
  base. Two sets clear (52/59 → 54/59), the panel drops from 24 to 23
  reactions (exact proves 23), none is lost, and both new sets give one ref
  product and no alt product. Repairing the COM primer instead passes the
  primer screen but yields zero PCR products, so that lever is retired.
- [PCR model with a COM mismatch](metrics/roadmap-2026-12-07.md)
  — the R2-T.12 wave: whether allowing a mismatch on the COM side only, with
  the AS side exact, clears the five residual sets R2-T.11 left behind.
- [CAPS/dCAPS for the KASP-screened remainder](metrics/roadmap-2026-12-07-r2t13.md)
  — the R2-T.13 wave: the four residual sets get a different assay class.
  Two clear (55/59 → 57/59) with natural CAPS sites on their own digest tube;
  the other two fail the same pair screen through a 6-mer in the fixed CAPS
  primer scaffold, so no further candidate search helps.
- [HRM for the remaining panel set](metrics/roadmap-2026-12-07-r2t14.md)
  — the R2-T.14 wave: HRM removes the allele-specific primer entirely, so
  the blocking 6-mer is absent. PC4 clears (57/59 → 58/59) on its own melt
  tube; PC2 fails HRM's GC/Tm window on AT-rich flanks.
- [Test isolation: the technology store](metrics/roadmap-2026-12-07-tech-store-isolation.md)
  — the hardening step taken because no roadmap checkbox was unblocked:
  `test-specificity.R` and `test-technology.R` registered three technologies
  and removed only the last one three times, leaking two each (4 entries, 4
  warnings); naming every id before the loop clears both counts to 0.
- [Exact off-target as a selection filter](metrics/t-offtarget-filter-2026-12-07.md)
  — T-OFFTARGET-FILTER: all three KASP primers are gated on exact (0-mismatch)
  genome matches; the Omsk 51 rerun has 0 passing analyses with a multi-copy
  primer, and the 8 Kansas+NYC warnings resolve to 4 clean trios and 4 `fail`s.
- [Competitive homologs for polyploid design](metrics/t-competitive-homologs-2026-12-07.md)
  — T-COMPETITIVE-HOMOLOGS: `competitive_homologs()` finds homeolog/paralog
  copies and stamps source/build; `design_kasp_markers(traps =, trap_policy =)`
  rejects, penalises or reports a primer that lands on one, while the default
  (`traps = NULL`) leaves the earlier verdict unchanged.
- [Wheat polyploid traps over the Omsk 51](metrics/t-polyploid-traps-2026-12-07.md)
  — T-POLYPLOID-TRAPS: bowtie1 seed prefilter plus `competitive_homologs()` on
  the 51 Omsk loci, primer binding on homeolog traps, per-hit coordinates and
  Cq-proxy, and the screened verdicts.
- [Homolog traps as plan layers](metrics/t-grammar-dsl-2026-12-07.md)
  — T-GRAMMAR-DSL: `traps`/`trap_policy`/`trap_max_mismatch` move from
  `design_kasp_markers()` arguments into `marker_traps()` +
  `marker_trap_policy()` layers; the old call is a wrapper, the default plan is
  unchanged, and the frozen Omsk 51 / KASP 60 verdicts are compared.
- [Competitive homologs: evidence plus trap layers](metrics/night-t01-homologs-2026-12-08.md)
  — N-T01: `competitive_homologs()` evidence and ADR 0224's
  `marker_traps()` + `marker_trap_policy("reject")` layers, proven on synthetic
  A/B/D homeologs and the 51 Omsk loci; subgenome labels, 0 silent passes, and
  the minutes-scale runtime.
- [Indexed mismatch-tolerant in-silico PCR gate](metrics/night-t02-pcr-2026-12-08.md)
  — N-T02: `pcr_gate()` scans a pair at radius 1-2 through the bowtie index,
  applies the 3'-weighted chemistry caps and the amplicon window, and passes
  only one tolerated product covering the target; the exact-only prefilter is
  removed, with the 51 Omsk loci re-designed.
- [PCR gate performance: ≤60 s/locus on 14.7 Gb](metrics/t-pcr-gate-perf-2026-12-08.md)
- [PCR tail audit: repetitive-primer profile and batch fix](metrics/t-pcr-tail-audit-2026-12-08.md)
  — T-PCR-GATE-PERF: the pooled PCR scans query the per-chromosome bowtie
  indexes through a bounded fork pool, keep a per-pattern hit cache, and the
  gate decides on the target chromosome first; the 51 Omsk loci are re-run on
  four shards with byte-identical verdicts.
- [PCR tail fix: a cap on the widened screen](metrics/t-pcr-tail-fix-2026-12-08.md)
  — T-PCR-TAIL-FIX: a primer at the 100-hit cap makes the pairing an explicit
  off-target screen before any product is built; 548,670 → 74,632 reported
  hits, 35/35 notes and 51/51 verdicts unchanged, longest shard 12.1 min.
- [GWAS handoff candidate panel](metrics/t-panel-gwas-2026-12-08.md)
  — T-PANEL-GWAS: `panel_from_gwas()` fixes the G-KASP-EXPORT contract,
  refuses every row that cannot name one variant, and returns the 53-locus
  candidate panel with its filters and provenance.
- [Minimal one-pot panel and cost](metrics/t-optimize-panel-2026-12-08.md)
  — T-OPTIMIZE-PANEL: `optimize_panel()` chooses one assay per locus, packs
  them by `one_pot_matrix()`, and minimises reactions, then cost; the
  synthetic optimum matches brute force and Omsk covers 14/51 loci in 9
  reactions for cost 14.
- [Panel primers and the cross-dimer screen](metrics/t-panel-primers-2026-12-09.md)
  — T-PANEL-PRIMERS: `optimize_panel()` reports `screen`/`n_primers` and sets
  `one_pot_ready` only after a real cross-dimer run; `panel_design_primers()`
  designs the ARMS primers that `panel_from_gwas()` deliberately leaves out.
- [Target-scoped traps and trap-aware linkage fallback](metrics/t-target-traps-2026-12-08.md)
  — T-TARGET-TRAPS: `marker_traps()` stores one set per target plus an optional
  `"*"`, `marker_apply_traps()` reports `trap_scope = target|plan|unchecked`,
  and the `allow_linked_targets` fallback screens the linked target's own traps
  before accepting it (ADR 0226).
- [One gate-fix row for 4b709046](metrics/t-gate-repair-row-2026-12-08.md)
  — T-GATE-REPAIR-ROW: the newest shift commit had no `self-repair-log` row and
  `dev/repair.R` defaulted its metric to the deleted `data/metrics`, so the row
  and its MTTR are written by one run again; `dev/check-repair-row.R` and
  `dev/check.R --quick --no-render` are green.
- [A warn names its reason](metrics/t-verdict-reason-2026-12-09.md)
  — T-VERDICT-REASON: `design_kasp_markers()` returns `reason` and
  `reason_kind` (`checks`/`offtarget`/`build_warning`/`unevaluated`/`trap`);
  `marker_design_summary()` prints them. The 12 Omsk warns with
  `n_fail=0`/`n_unknown=0` are build warnings, not failed checks; 42/42 warns
  classified, 0 unclassified.
- [An empty trap set is unchecked, not clean](metrics/t-trap-empty-2026-12-09.md)
  — T-TRAP-EMPTY: `trap_scope` separates `unchecked`/`empty`/`target`/`plan`,
  `trap_n` and `trap_hits_n` say how many copies were screened and hit, and a
  declared empty layer makes a non-failing verdict `unknown` with
  `reason_kind = "trap_empty"`; no path calls a zero-row set `target`.
- [Doomed locus stays as a negative example](metrics/t-rd-debt4-2026-12-10.md)
  — T-RD-DEBT4: the AGP10 one-base indel at `Gm06:13283509` stays in the
  soybean panel as the 529 bp Sanger amplicon; the KASP indel screen returns
  `No indel AS primer passed the homopolymer/SSR filter.`, and the shipped
  19,802 bp / r2 = 0.989 proxy is the rescue; 213 is unchanged.
- [N-T02 Omsk table filled](metrics/t-rd-nt02-close-r1-2026-12-10.md)
  — T-RD-NT02-CLOSE-R1: the `### 51 Omsk loci` placeholder is replaced by all
  51 loci with verdict and wall time (35 warn, 8 pass, 4 fail, 4 unknown),
  tied line-by-line to `t-pcr-gate-perf-2026-12-08.csv`.
- [N-T02 Reproduction made portable](metrics/t-rd-nt02-close-r2-2026-12-10.md)
  — T-RD-NT02-CLOSE-R2: the design command reads `GENOME`/`TSV_DIR`/`OUT` and
  optional `BOWTIE_BASE`/`IDS`, with no host-absolute paths or placeholder.
- [NT02-CLOSE-F3 one KASP amplicon window](metrics/nt02-close-f3-2026-12-10.md)
  — the gate's `marker_amplicon_window("kasp")` and the designer's default read
  the same `KASP_SNP_LIMITS$amplicon` (`c(50, 150)`), so a 100–150 bp product
  is no longer accepted by one and rejected by the other; `hrm`/`castpcr`
  keep 50–100.
- [KASP calls are imported, the panel awaits wet-lab data](metrics/t-wet-validation-2026-12-10.md)
  — T-WET-VALIDATION: `marker_calls_import()` and
  `marker_validation_report()` keep call rate and concordance apart per marker
  and plate; `validated` needs both. Of 86 designed assays, 0 have calls, so 0
  are validated and the exact `calls.csv`/`truth.csv` input is named. The row
  stays deferred until laboratory calls arrive.
- [Public API is the plan grammar](metrics/t-api-migration-2026-12-07.md)
  — T-API-MIGRATION: the plan grammar is the public design entry, 19
  user-facing exports with more than eight arguments become 0, legacy entries
  warn through `lifecycle`, and `dev/check-api-size.R` enforces the limit.
- [Debt clean: worktrees, merged branches, R2-T.11](metrics/debt-clean-2026-12-07.md)
  — the T-DEBT-CLEAN pass: R2-T.11 pushed, `roadmap/r2t10` and
  `orch/merge-f2-f4` merged and retired, the last nested worktree moved
  beside the repo with its 1582 files verified by checksum, and `.worktrees/`
  git-ignored.
- [Chore: prune worktrees and reclaim junk](metrics/t-chore-2026-12-08.md)
  — T-CHORE: 24 merged, clean worktrees removed and 24 merged local branches
  plus 3 merged remote branches deleted (branch debt 0 except backup); six
  worktrees with unique uncommitted files detached and kept; `.tmp` −504 MB,
  `graphify-out` −46 MB, `dev/logs` −22 MB, none of it referenced by a
  tracked file.
- [Housekeeping: graph, duplicates, dead code, sprawl](metrics/t-housekeeping-2026-12-07.md)
  — the T-HOUSEKEEPING pass: 58 internal helpers stopped being exported
  (57 after `snp_template` stayed for the documented assembly example), the
  examples moved with them, 11 now-uncalled helpers registered, and 0
  alpha-normalised duplicate bodies over 20 lines; the map, the removals and
  the remaining sprawl are tabulated.
- [ROADMAP next child](metrics/roadmap-2026-12-04-next.md)
  — what the next open child was, why multiplex came first, and the measured
  baseline → after → delta that closed it.
- [Ladder relaxation fix](metrics/roadmap-2026-12-05.md)
  — the inherited `test-lax.R` red: why the relaxed gate bar was raised by a
  row failing another gate, the one-line rule that fixed it, and the remaining
  AS self-complement defect (D13).
- [CI test fixes](metrics/ci-fix-tests-2026-12-05.md)
  — the inherited `R-CMD-check` red: the plot layer that inherited
  `.data$letter`, the AS self-complement gate softened to a 6 bp run, eight
  stale expectations, and the Windows-only crate-real/search-anim causes.
- [CI test fixes, second pass](metrics/ci-fix-tests2-2026-12-06.md)
  — the red reopened by the R2-T.6…R2-T.8 multiplex wave: the picks the
  clean-trio beam changed, the tailed-vs-screened primer set, the stale
  `com_gaps = 18:80` pin and the tube count that is an output, not a contract.
- [Crate API](metrics/crate-api-2026-12-01.md)
  — the F-T4 crate surface: `marker_crate()` as a terminal step, the plan it
  writes, and the calls it delegates instead of re-implementing.
- [Validation panel](metrics/validation-panel-2026-12-01.md)
  — the F-T2 panel: the 101 digital loci, the power table, the specificity
  cross-check and the claims provenance of every designed locus.
- [Omsk KASP rescue](metrics/omsk-kasp-2026-12-01.md) — 51 wheat lead SNPs,
  in-policy defaults and the opt-in alternatives kept separate.
- [Omsk indexed acceptance](metrics/wave-omsk-2026-12-04.md) — the same 51
  SNPs on the full 14.7 Gb genome through the bowtie batch scan: final
  `pass`/`warn`/`fail` verdicts, IUPAC expansion and timings.
- [KASP acceptance](metrics/kasp-final-2026-12-05.md) — the 2026-12-05
  acceptance record: 51/51 full-genome indexed verdicts, and the 60-SNP KASP
  result (50/60 = 83.3% with the opt-in gel route; KASP-only ceiling kept at
  20/60, oracle 23/60) with the `pass`/`warn`/`unknown`/`fail` table.
- [Validation panel 2026-12-01](metrics/validation-panel-2026-12-01.md) — the
  101 digital programme loci: selection, KASP design, in-silico PCR, a2
  off-target scan, per-locus power and the T2 claim provenance rows.
- [docs/presentation-claims-2026-11-30](presentation-claims-2026-11-30.md) —
  the T4 number audit: each presentation claim, the artefact behind it, the
  value measured today and the four claims that no longer match.
- [dev/runlogs/metrics-2026-11-27](../dev/runlogs/metrics-2026-11-27.md) —
  the generated run report: stage latencies, J1–J7 cost, failure share and the
  delta to the baseline.
- [dev/lang_purity](../dev/lang_purity.md) — the prose-tic audit: measured
  tiers, per-tier triage, and the verbosity meter roadmap.
- [docs/user-api-surface](user-api-surface.md) — the full export inventory,
  data classes, composition rules, the connectivity graph and the ZU defects.
- [docs/index-perf](index-perf.md) — one locus, memory vs per-chromosome bowtie:
  build and query times, and what the index object does not hold.
- [docs/deps-audit](deps-audit.md) — the R deptry/vulture analogue
  (`dev/audit-deps.R`): unused imports, duplicate names, dead internals.
- [docs/ci-bench-baseline](ci-bench-baseline.md) — the runbook for capturing
  the `github-ubuntu-latest` timing baseline on CI and committing it.
- [F-TRD-1 metrics](metrics/f-trd-1-2026-12-10.md) — the closure marker is
  certified against ROADMAP, not memory: `0/175/23` and the commits that closed
  the open rows.
- [F-TRD-6 metrics](metrics/f-trd-6-2026-12-10.md) — the marker moved after
  certification, so `c7305623` is history and `f79d7947` is the anchor.
- [F-TRD-6.1 metrics](metrics/f-trd-6.1-2026-12-10.md) — the closure re-measured
  after the F-TRD-1 merge: marker `f79d7947`, counts 0/175/23, and the two gate
  reds left to their own tasks.
- [F-TRD-6.3 metrics](metrics/f-trd-6.3-2026-12-10.md) — the unlogged shift
  commits `0604ab7d` and `3e3b83f7` are journaled through `dev/repair.R`, and
  `check-repair-row.R` is green.
- [F-TRD-6.4 metrics](metrics/f-trd-6.4-2026-12-10.md) — the two orphan metrics
  docs F-TRD-1 and F-TRD-6 are linked from this index, so `check-docs.R` is
  green on `origin/main`.
- [F-TRD-5 metrics](metrics/f-trd-5-2026-12-10.md) — the closure marker cited
  ignored `dev/logs/` and machine-local `/tmp` logs; the fixed marker names the
  command, the commit and the certified `1773b81f`, and the counts rerun.
- [F-DOCS-ORPHAN-SCOPE metrics](metrics/f-docs-orphan-scope-2026-12-10.md) —
  a scope limited to the document plus one ROADMAP sentence cannot add the
  index row the gate requires, so every such landing leaves an orphan.
- [Panel yield without a timeout](metrics/panel-53-yield-unmeasured-2026-12-10.md)
  — PANEL-53-YIELD: all 53 loci are designed as separate processes with no
  timeout and give 26 designed / 27 failed / 0 no_sequence in 18616.6 s; the
  cross-dimer screen keeps 26 assays in 23 reactions (`one_pot_ready`), and the
  last locus `shared:plant_height_cm:L03` failed after 12828.5 s.
- [Panel-yield ledger](metrics/panel-yield-ledger-2026-12-10.md) —
  PANEL-YIELD-LEDGER: all 53 shipped loci measured once (48 designed /
  5 failed / 0 no_sequence, 2345.6 s, worst 110.2 s), each row carrying the
  driver reason, wall time and genome screens; `dev/panel-yield-ledger.R`
  regenerates the table byte for byte from the committed CSV, and
  `dev/check-panel-yield.R` refuses a stale published number.
- [F-PANEL-YIELD-LEDGER-2 named prerequisites](metrics/f-panel-yield-ledger-2-2026-12-10.md)
  — a failed locus names the missing bowtie index or BLAST database instead of
  "it may have errored"; the CSV gains `reason_code` (`no_index`,
  `no_blast_db`, `no_sequence`, `gate_failed`, `error`) and all five failed
  loci carry `no_index`.
- [Panel 53 yield contract](metrics/panel-53-yield-contract-2026-12-10.md)
  — PANEL-53-YIELD-CONTRACT: `dev/check-panel-yield.R` is wired into
  `dev/check.R` and fails a document that publishes a panel-level yield without
  the 53-locus split, or that presents a smaller table as the full panel.
- [F-PANEL53-CONTRACT-1 metrics](metrics/f-panel53-contract-1-2026-12-10.md)
  — the guard has a named owner: the `T-PANEL-PRIMERS` roadmap row and gate
  step `2b3m`, with the 53-row pass, the deleted-row and 3-row failures, and
  the accepted `n = 3` pilot re-measured on the tree.
- [F-PANEL53-CONTRACT-1-OWNER metrics](metrics/f-panel53-contract-1-owner-2026-12-10.md)
  — the owner task closed on its own path: the same four contract cases
  re-measured at `6f13a6b5`, targeted tests 7/0, and the named limit that step
  `2b3m` only checks the two publishing documents.
- [F-PANEL53-OWNER-CLOSED metrics](metrics/f-panel53-owner-closed-2026-12-10.md)
  — the owner and the guard re-measured on the merged tree `e1a17490`: the
  53-row pass, the deleted-row and 3-row failures, the accepted `n = 3`
  pilot, targeted tests 7/0, and the same named limit of step `2b3m`.
- [Panel 53 claim reconciliation](metrics/panel-53-claim-reconcile-2026-12-10.md)
  — PANEL-53-CLAIM-RECONCILE: every published panel-yield sentence now names
  the measured n = 52 split (26 designed / 26 failed / 0 no_sequence) and
  marks the 22/31/0 driver-budget table `superseded`; the old and the new
  numbers are recorded with the command that produced each.
- [F-PANEL53-1 metrics](metrics/f-panel53-1-2026-12-10.md) — the seven
  `design exceeded budget` rows of the 2026-12-09 run are resolved locus by
  locus against the 2026-12-10 no-timeout measurement: 4 designed, 2 failed on
  their own gates, 1 unmeasured, so 22/31/0 counts driver timeouts, not locus
  verdicts.
- [F-PANEL53-RECONCILE-1 metrics](metrics/f-panel53-reconcile-1-2026-12-10.md)
  — the three published panel-yield claims (ROADMAP `PANEL-53-YIELD`, the
  `T-PANEL-PRIMERS` row and `t-panel-primers-2026-12-09.md:13`) all name the
  measured n = 52 split (26 designed / 26 failed / 0 no_sequence) and mark
  22/31/0 `superseded`; both counters are re-measured from the machine-local
  records.
- [F-PANEL53-2 metrics](metrics/f-panel53-2-2026-12-10.md) — row 46
  `shared:plant_height_cm:L03` is finite, not hung: its design grid holds 384
  candidates and each genome-wide `pair_screen_ok()` costs about 33 s (three
  probed screens: 36.5–44.0 s). The run
  returned `status=failed reason=No tetra-primer set cleared even the relaxed
  constraints.` after 12828.5 s; the 53-shard collect exits 0 with 26 designed /
  27 failed / 0 no_sequence and 18616.6 total locus seconds.
- [F-PANEL53-2-VERDICT-OWED metrics](metrics/f-panel53-2-verdict-owed-2026-12-10.md)
  — closes the verdict `F-PANEL53-2` left in flight: PID 727160 wrote its two
  files at 04:48:35.187 MSK and had exited by the first `ps` poll at 04:48:39,
  its log holds `status=failed reason=No tetra-primer set cleared even the
  relaxed constraints. s=12828.5`, and an independent
  53-shard collect gives 26 designed / 27 failed / 0 no_sequence and 18616.6
  total locus seconds, so row 46 is measured and no longer `unmeasured`.
- [F-PANEL53-2-VERDICT-OWED-1 metrics](metrics/f-panel53-2-verdict-owed-1-2026-12-10.md)
  — two writers shared one checkout: `235143bc` was committed on
  `f-panel53-2-verdict-2026-12-10`, `f-panel53-2-2026-12-10` was reset onto it
  at 04:50:13, and an untracked `dev/runlogs` row (mtime 04:05:07) went with
  it. One run is recorded twice; every number agrees except the close time,
  and the `locus-46` mtime 04:48:35.187 explains the 3 s difference.
- [F-PANEL53-2-1 metrics](metrics/f-panel53-2-1-2026-12-10.md) — confirms row
  46 by measurement instead of re-reading the record: the real design path
  walks exactly 384 genome screens (`6 × 8 × 8`) and ends with the recorded
  `failed` message, and the six outer-pair screens of the locus cost 31.5–40.8 s
  each (`64 × 207.94 = 13308.3 s`, ratio 1.037 to the recorded 12828.5 s). The
  on-disk record, the 53-shard collect (`26 / 27`, 18616.6 s) and the absence of
  `while`/`repeat` in the design path all check out.
- [F-PANEL53-2-VERDICT-OWED-1-1 metrics](metrics/f-panel53-2-verdict-owed-1-1-2026-12-10.md)
  — the `F-PANEL53-2` page named `f-panel53-2-2026-12-10` for a commit made on
  `f-panel53-2-verdict-2026-12-10`: `235143bc` is a `commit` entry only in the
  verdict branch's reflog, the F-PANEL53-2 tip was still `a7c82389` at 04:50:00
  and `235143bc` is not its ancestor. The page now names the branch where the
  commit was actually made and records the 04:50:13 reset separately.
- [F-PANEL53-2-VERDICT-OWED-1-2 metrics](metrics/f-panel53-2-verdict-owed-1-2-2026-12-10.md)
  — one run `727160`, one close instant: both `locus-46.log` and
  `locus-46.rds` carry mtime 04:48:35.186942225, so `04:48:36` is that mtime
  rounded up and `04:48:39` is the first `ps` poll without the PID (3.813 s
  later); the 8.5 s wall-time gap is 4.687 s of R startup and package load
  after the 01:14:42 reference plus that poll lag. Both records now name
  04:48:35.187 and label the two derived numbers.
- [F-PANEL53-3 metrics](metrics/f-panel53-3-2026-12-10.md) — the 24
  `no primer set cleared the arms gates` rows of the 2026-12-09 record are the
  package fallback of that evening, not a driver verdict: `design_arms_marker()`
  returned `NULL` with a message on 24 of 24 loci (23 inner, 1 outer), the
  `3c36ad12` wrapper wrote the generic string 24 of 24 because its `tryCatch()`
  did not listen, and `6b44f6f7` added the capture 15 min 52 s after the RDS.
- [F-PANEL53-3-ATTR metrics](metrics/f-panel53-3-attr-2026-12-10.md) — the
  attribution in the `F-PANEL53-3` summary is wrong twice: the writer was the
  package (`3c36ad12:R/panel_primers.R:105`, taken while a message was present
  24/24), not the driver, which has no generic string at all; and the old generic
  column does not overstate arms-gate failures — both records name the same 24
  loci (23 inner, 1 outer). The summary's "2 tetra" is a miscount: 3 tetra rows
  came from old budget rows.
- [F-PANEL53-3-ATTR-1 metrics](metrics/f-panel53-3-attr-1-2026-12-10.md) — the
  `F-PANEL53-3-ATTR` attribution is confirmed by instrumenting the wrapper itself:
  the `3c36ad12` body still wrote the generic string 24 of 24, and an outer
  `withCallingHandlers()` recorded a message on 24 of 24 (23 inner, 1 outer) while
  its `tryCatch(error = ...)` ignored it; `HEAD` returns that message 24 of 24,
  and the driver still has no string for it.
- [F-PANEL53-5 metrics](metrics/f-panel53-5-2026-12-10.md) — §2 of
  `t-panel-primers-2026-12-09.md` still headlines the 22/31/0 driver-budget
  table and names the superseded `n = 52` split as the measurement; the
  53-shard collect re-run from the tree records gives 26 designed / 27 failed /
  0 no_sequence on `n = 53`, and both places in the report now name that number
  first while 22/31/0 stays a historical table marked `superseded`.
- [F-PANEL53-5 stale measurement](metrics/f-panel53-5-stale-measurement-2026-12-10.md)
  — pointer issued for the task's named deliverable path; the measurement and
  evidence live in `metrics/f-panel53-5-2026-12-10.md`.
- [F-PANEL53-F2-PREMISE metrics](metrics/f-panel53-f2-premise-2026-12-10.md)
  — the `T-PANEL-PRIMERS-F2` premise is false: all three tetra-failed loci are
  `failed` on their own gate (1778.0 s, 1818.5 s and row 46 at 12828.5 s), no
  designed locus exceeds 318.6 s, and `R/marker_arms.R:310` emits the tetra
  reason before any budget term, so a 2000 s budget returns the 1818.5 s locus
  `failed`, not `designed`.
- [F-F2-PREMISE-FALSE metrics](metrics/f-f2-premise-false-2026-12-10.md) — the
  same falsity re-measured on `origin/main` `cd667f3d` before `F2` runs: the
  three tetra rows fail at 1778.0 / 1818.5 / 12828.5 s, no designed locus
  exceeds 318.6 s, `formals(select_flanking_pair)` has 10 arguments and none is
  time, and the corrected `F2` acceptance (2000 s budget: 1818.5 s locus
  `failed` with its tetra reason, row 46 cut as `timeout`) is recorded in
  `ROADMAP.md`; the 181.3 s margin is named as the test's machine-speed risk.
- [F-F2-PREMISE-FALSE-1 metrics](metrics/f-f2-premise-false-1-2026-12-10.md) —
  the same falsity re-measured on the merged `origin/main` `7b73e9b5`: both
  `productivity_g_per_plant:L01` rows are `failed` on their own tetra gate
  (1778.0 and 1818.5 s), the collect is `26 / 27` with 18616.6 s, designed max
  is 318.6 s, and neither the ten formals nor the two function bodies carry a
  time term, so a budget can only relabel the verdict `timeout`.
- [F-F2-PREMISE-FALSE-2 metrics](metrics/f-f2-premise-false-2-2026-12-10.md) —
  the corrected `F2` acceptance reached `ROADMAP.md` (`72189228`, `019a6d51`)
  but not the prompt that dispatches `F2`; the live `T-PANEL-PRIMERS-F2` prompt
  was rewritten on 2026-12-10 to assert the verdict at the selection level and
  cut row 46 with a 4000 s budget, while the executable test stays owed because
  `R/` has no per-locus budget and `select_flanking_pair()` has no time argument;
  a caller-level `timeout 2000` run reproduced both `failed` verdicts (1818.1
  and 1834.3 s) and cut row 46 at 2001 s.
- [F-F2-PREMISE-FALSE-4 metrics](metrics/f-f2-premise-false-4-2026-12-10.md) —
  the `2000 s` wall-clock acceptance is removed from `ROADMAP.md`, not merely
  recorded: item 4 and the corrected blockquote now carry the prompt's `4000 s`
  budget (row 46 3.2x over it, the 1818.5 s locus at 0.455 with 2.2x headroom,
  slowest designed 318.6 s), because 1818.5 x 1.10 = 2000.4 s breaks the old
  181.3 s (9%) margin on a machine 10% slower; `F-F2-PREMISE-FALSE-3` stays
  retired because this artefact delivers its clause.
- [F-F2-ROADMAP-2000S metrics](metrics/f-f2-roadmap-2000s-2026-12-10.md) — the
  finding that `ROADMAP.md` still published the `2000 s` acceptance is closed on
  the merged `main` (`12ba039b`): the corrected blockquote and the live
  `T-PANEL-PRIMERS-F2` prompt carry the same `4000 s` wording and neither
  publishes `a test with a 2000 s budget returns ... as failed`; margins are
  12828.5 / 4000 = 3.2x, 1818.5 / 4000 = 0.455 (2.2x headroom), slowest designed
  318.6 s.
- [F-F2-ROADMAP-2000S-1 metrics](metrics/f-f2-roadmap-2000s-1-2026-12-10.md) —
  the agreement is measured on `origin/main` (`bdbae112`) instead of restated:
  4/4 acceptance clauses match between the 494-byte roadmap blockquote and the
  404-byte prompt assertion text, the blockquote has zero `2000` occurrences and
  the prompt's two are prohibitions, and the blockquote is byte-identical to
  `12ba039b` (sha256 `237e0891aa54a9c5`); the one asymmetry is the extra
  `all:productivity_g_per_plant:L01` (1778.0 s) gate clause, which the prompt
  keeps in its premise, not in item 4.

- [F-F2-TEST-OWED metrics](metrics/f-f2-test-owed-2026-12-10.md) — the
  executable `F2` test is still owed to `T-PANEL-PRIMERS-F2`: `R/` has no
  `max_seconds_per_locus`, `select_flanking_pair()` has ten formals and no time
  one, the panel status vocabulary is `designed` / `failed` / `no_sequence`
  with no `timeout`, per-locus `elapsed` is measured only after the call, and
  `design_as_primers()` rejects a budget argument with `unused argument`, so a
  test cannot assert that a budget cuts row 46.

- [T-PANEL-PRIMERS-F2 metrics](metrics/t-panel-primers-f2-2026-12-10.md) — the
  outer-pair genome screen is memoised and rejected by group, so row 46 makes
  6 screens instead of 384 and the 53-locus run drops to 1654.5 s;
  `max_seconds_per_locus` (default `21600 s`) charges the nominal grid cost
  before the work, and a `4000 s` budget records row 46 as `timeout`.

- [PANEL-CHEMISTRY-LADDER metrics](metrics/panel-chemistry-ladder-2026-12-10.md) —
  `panel_design_primers()` runs every locus through the whole chemistry ladder:
  fail-fast is the seam default (no caller override, walk capped at 8), a
  physical sanity gate refuses a Tm/GC/homopolymer-invalid primer before any
  genome screen, and `failed` means every scheme and the LD proxy returned
  nothing.

- [F-F2-MEMOISE metrics](metrics/f-f2-memoise-2026-12-10.md) — row 46's
  `384`-candidate grid is keyed by the outer pair: `confirm()` memoises
  `pair_screen_ok()`, the seam drops all 64 candidates of a rejected pair, and
  the recorded `12828.5 s` (64 repeats of 6 screens) becomes `145.14 s` with
  `4` distinct screens.

- [F-LADDER-FAILFAST-CALLERS metrics](metrics/f-ladder-failfast-callers-2026-12-10.md) —
  fail-fast is the seam's policy, not a caller's flag: `skip_on_failure` is
  gone from `select_flanking_pair()` and `select_with_ladder()`,
  `max_alternatives` is clamped to `KASP_CONFIRM_WALK = 8L` (`Inf` is not a
  value), and the four overriding call sites are deleted.

- [F-LADDER-NO-SANITY-GATE metrics](metrics/f-ladder-no-sanity-gate-2026-12-10.md) —
  the physical primer gate (`length` 15–35, `Tm` 35–75 °C, `GC` 0.15–0.85,
  `max_run 4`) runs before the scheme window and before any genome screen,
  costs zero screens, and names itself in the message, in `res$sanity_gate`
  and in the panel `reason`.

- [F-LADDER-BUDGET-STATUS metrics](metrics/f-ladder-budget-status-2026-12-10.md) —
  a locus that crosses `max_seconds_per_locus` is `budget_exceeded` with
  reason `crossed max_seconds_per_locus (N s)`, never `timeout` and never
  `failed`; `failed` requires every scheme's verdict and (with a callset) no
  LD proxy at `ld_min`.

- [F-LADDER-LD-PROXY metrics](metrics/f-ladder-ld-proxy-2026-12-10.md) —
  an exhausted locus is retried on a callset variant at `r2 >= 0.8`,
  measured from `panel_dosage()`; the assay records `proxy`, `ld_r2` and
  `ld_distance`, and a lead the callset does not carry has no proxy.

- [F-LADDER-MAX-SECONDS-LEAK metrics](metrics/f-ladder-max-seconds-leak-2026-12-10.md) —
  `marker_design_at()` forwards only the arguments a designer declares, so
  the ARMS-only `max_seconds` no longer reaches `lax` and kills it with
  `unused argument (max_seconds = 600)`.

- [F-LADDER-SCREEN-CACHE metrics](metrics/f-ladder-screen-cache-2026-12-10.md) —
  `pair_screen_ok()` memoises in `genome$cache` per
  `(family, forward, reverse, target)`, so a pair screened by one scheme or
  locus is free to the next caller; the row-46 panel run falls from `54.24 s`
  and 1 screen to `7.36 s` and 0 screens after a fresh HRM pass.

- [F-F2-BUDGET metrics](metrics/f-f2-budget-2026-12-10.md) —
  `max_seconds_per_locus` is charged as `nrow(cand) * ARMS_SCREEN_SECONDS`
  (`384 × 40 = 15360 s`) on the first rejected screen, before payment: a
  `4000 s` budget cuts the grid in `3.07 s` with 0 screens, the default
  `21600 s` leaves designed loci alone, and the early cut is `failed` with
  the projection reason (`budget_exceeded` stays the elapsed-hours status).

- [F-F2-TOTAL metrics](metrics/f-f2-total-2026-12-10.md) — the 53-locus run
  stays at `26 designed / 27 failed / 0 timeout` and falls from `18616.6 s`
  to `1654.5 s`; row 46 is `206.4 s` and 6 screens, and the chemistry ladder
  on the same input is `48 / 5` in `2331.7 s`, both below `6000 s`.

- [T-FIXTURE-STRESS metrics](metrics/t-fixture-stress-2026-12-10.md) — the
  53-locus set is a fixture for large-genome debugging, not the programme
  panel: `48 designed / 5 failed / 0 no_sequence` in `1865.8 s`, 50 screens,
  346 ladder verdicts (a designed locus stops in 4–15, a failed one has all
  18), 11 physical-gate refusals at 0 screens, and 0 LD proxies because the
  handoff carries no haplotypes; the tables regenerate byte for byte from
  three committed CSVs.

- [T-ZV185-READONLY metrics](metrics/t-zv185-readonly-2026-12-10.md) — the
  operator decision: the RPA anchor score stays a separate read-only output,
  never a gate (ADR 0227); `marker_criteria()` keeps its 212 rows and ten
  columns and no anchor criterion is added.

- [PANEL-COST-NOT-REACTION-AWARE metrics](metrics/panel-cost-not-reaction-aware-2026-12-10.md) —
  `optimize_panel(reaction_cost = 1)` reports `n_reactions` and
  `cost_components`, so a 19-pot cross-dimer plan on the same 22 assays costs
  `107` (88 + 19) against a 6-pot structural plan's `94` (88 + 6).

- [PANEL-L02-INNER-PRIMER metrics](metrics/panel-l02-inner-primer-2026-12-10.md) —
  the 27 failures are counted per gate (`26 designed / 23 no_inner_primer /
  3 no_tetra_set / 1 no_outer_pair / 0 no_sequence`) instead of read out of 27
  `reason` strings; `no_sequence` is reserved for a locus the fixture has no
  sequence for.

- [F-BUDGET-VOCAB metrics](metrics/f-budget-vocab-2026-12-10.md) —
  `design_as_primers()` holds the per-locus deadline itself and raises
  `marker_locus_timeout`; `design_as_primers(..., max_seconds_per_locus = 1)`
  aborts in `2.12 s` instead of `unused argument`, and the unbounded and
  `600 s` calls both return the same 182 rows.

- [L02-1 metrics](metrics/l02-1-2026-12-10.md) — every panel row carries a
  machine-readable `reason_code` and the result carries `reason_counts`; the
  53 collected shards split `26 / 23 / 3 / 1 / 0`, summing to 53.

- [L02-2 metrics](metrics/l02-2-2026-12-10.md) — status `no_sequence` splits
  into code `no_sequence` (`unknown sequence <chrom>`) and `short_flank`
  (`flank N outside <chrom>`), so a locus whose fixture exists is not a data
  gap; the 53-shard collection yields 0 `no_sequence`.

- [FBUD-1 metrics](metrics/fbud-1-2026-12-10.md) — the per-locus budget is a
  deadline inside `design_as_primers()` (512-pair slices), not a measurement
  after the call: `1 s` raises `marker_locus_timeout` in `1.68 s`, while
  unbounded and `600 s` return the same 182 rows.

- [FBUD-2 metrics](metrics/fbud-2-2026-12-10.md) — `timeout` is its own status:
  a `1 s` budget on the arms fixture yields `status=timeout` with the designer's
  message and finite `elapsed = 3.1 s`, and `counts` reads
  `0 designed / 0 failed / 1 timeout / 0 no_sequence`.

- [T-CURRENT-WORK-GATE metrics](metrics/t-current-work-gate-2026-12-10.md) —
  `dev/check-docs.R` now fails when an open `ROADMAP.md` id is missing from
  `AGENTS.md` §Current work (or the reverse): mutation A prints
  `T-FIXTURE.1 is open in ROADMAP.md but not listed`, mutation B prints
  `T-FIXTURE.2 is listed in AGENTS.md but not open`, and the empty queue gives
  `ok AGENTS.md §Current work lists the 0 open ROADMAP row(s)`.

- [T4-213-STALE metrics](metrics/t4-213-stale-2026-12-10.md) — the
  presentation-claims audit names 212 criteria (2026-12-12) with the command that
  prints it: 213 was the count at `0bd993e9`, and three commits on 2026-12-05/06
  added `as:gate:gate_as_selfcomp`, `as:tier:tier0`, `pair:tier:tier0`; a test
  parses the document and asserts its count equals `nrow(marker_criteria())`.

- [NT02-CLOSE-F2 metrics](metrics/nt02-close-f2-2026-12-10.md) — the
  `### 51 Omsk loci` section is 51 rows `| locus | verdict | wall, s |`
  checked row-by-row against `t-pcr-gate-perf-2026-12-08.csv` (4 `fail`,
  8 `pass`, 4 `unknown`, 35 `warn`, 3030.7 s), and the placeholder marker no
  longer appears anywhere under `docs/` or `R/`.

- [REGION-TARGETS metrics](metrics/region-targets-2026-12-12.md) — the
  multi-chromosome system, the multi-range region, the Rht-B1 wheat system table
  and the profile: 18 s R CPU in `kasp_design_impl` (dplyr and S4), the rest in
  BLAST; the batched final screen moves the run from 402 s to 387 s.

- [EXACT-SPEED metrics](metrics/exact-speed-2026-12-12.md) — the three search
  caps become `Inf` and are replaced by exact prunes; the wheat `kasp,caps` run
  goes 422.9 s -> 304.6 s with the same 1 046 AS placements and 360 COM
  candidates, 60 -> 5 seed screens, and one recorded `blastn` report-limit
  saturation on the seed tie-break.

- [Case archive metrics](metrics/case-archive-2026-12-13.md) — five complete
  literature cases (Bhoite 2023 wheat and the TAIR10 oracle locus) carry the
  paper's claim, the published trio in silico and the redesigned system; the
  agreement table names `published_primers` when the arms cannot separate the
  alleles.  Three cases cannot run: two are partial and name the missing field,
  one is abstract-only and is listed, never run (ADR 0231).

- [Phase F evidence](metrics/af-evidence-2026-12-13.md) — the cohort
  differential against `8a05eaa8`/`a15dd231`, the per-system counters, the
  invariants over every chemistry, the eleven pre-existing test failures and
  their per-file baseline, and the wheat profile's dominant sub-stage.

## Architecture decisions

- [adr/README](adr/README.md) — the decision records, and the full triage table
  for the 2026-11-26 tool list.
- [ADR 0001](adr/0001-llm-mt-and-agent-tooling-out-of-scope.md) — LLM, machine
  translation and agent tooling is out of scope (18 tools rejected).
- [ADR 0002](adr/0002-targets-stays-dev-only.md) — `targets` stays a dev-only
  freshness holder, not a package dependency.
- [ADR 0003](adr/0003-duckdb-deferred.md) — DuckDB/`duckplyr` is deferred until
  an aggregation is measured.
- [ADR 0004](adr/0004-mcp-ci-and-cross-project-tooling.md) — the MCP server
  stays one R file; no Python client, no published JSON Schema.
- [ADR 0005](adr/0005-index-backed-genome-access.md) — genome access is an
  index-backed strategy with declared capabilities.
- [ADR 0006](adr/0006-panel-pipeline.md) — the panel pipeline is an
  orchestrator with falsifiable seams.
- [ADR 0007](adr/0007-module-seams-and-mcp-contract.md) — module seams
  (contracts, registries, splits) and the MCP runtime contract.
- [ADR 0008](adr/0008-user-scenarios-as-contract.md) — user scenarios J1–J7
  are the executable contract.
- [ADR 0009](adr/0009-panel-orchestrator-contract.md) — the panel orchestrator:
  GWAS, LD, haplotypes, chemistry, artefact.
- [ADR 0010](adr/0010-index-strategy-at-scale.md) — the index strategy at
  scale: shards, builds and a memory budget.
- [ADR 0011](adr/0011-release-artefact-and-mcp-contract.md) — the release
  artefact and the MCP contract are the product.
- [ADR 0012](adr/0012-autonomy-and-self-repair.md) — autonomy and self-repair:
  a blocker never stops the programme.
- [ADR 0013](adr/0013-metrics-gate-is-not-a-green-delta.md) — the metrics
  report is not a green delta; a p95 gate compares comparable samples only.
- [ADR 0014](adr/0014-benchmark-baseline-is-keyed-by-runner-class.md) — a
  timing baseline is keyed by runner class, not by hostname.
- [ADR 0015](adr/0015-a-record-resolves-only-its-own-directory.md) — a
  persisted record names only the files inside its own directory.
- [ADR 0016](adr/0016-one-vcf-admission-rule.md) — the two VCF readers share
  one admission rule, so a symbolic allele cannot become a fake `N`.
- [ADR 0017](adr/0017-a-raw-identifier-is-admitted-before-normalisation.md) —
  a raw identifier is admitted before `ath_chrom()` can rename it, so an
  empty chromosome cannot become a plausible contig.
- [ADR 0018](adr/0018-one-allele-and-position-rule-for-three-vcf-readers.md) —
  all three VCF readers admit the same alleles and refuse the same positions,
  so a depth table and a variant table join on one key.
- [ADR 0019](adr/0019-an-absent-allele-is-not-a-base.md) — a missing or empty
  REF/ALT is the absent state, dropped by the same rule before
  normalisation, so an empty field cannot become a base-R error or an empty
  allele.
- [ADR 0020](adr/0020-a-gt-that-names-a-missing-allele-is-not-a-call.md) — a
  `GT` naming an allele the record does not have is `NA`; the `AD` fallback
  answers only for an absent or no-call `GT`.
- [ADR 0021](adr/0021-one-path-and-one-header-rule-for-three-vcf-readers.md) —
  all three VCF readers name a bad path the same way and find the `#CHROM`
  line by scanning, not by a 1000-line cap.
- [ADR 0022](adr/0022-a-fasta-base-outside-the-alphabet-is-refused-by-every-reader.md) —
  a FASTA base outside the DNA/IUPAC alphabet is a named refusal in the
  transcript reader too, not a silently shortened sequence.
- [ADR 0023](adr/0023-a-refusal-that-a-retry-cannot-fix-carries-a-class.md) —
  a refusal a retry cannot fix (bad alphabet) carries a condition class, so a
  reader that refetches a broken cache does not retry the unfixable case.
- [ADR 0024](adr/0024-a-replay-compares-only-the-records-own-verdicts.md) —
  a replay compares only the record's own verdicts; a record with no
  `replay.csv` is refused when replayed with a trusted `solved`, instead of
  passing on the caller's own solve.
- [ADR 0025](adr/0025-a-record-member-is-resolved-not-only-named.md) — every
  member a record names (sidecar, outcomes, targets, crate descriptor, copied
  file) is resolved under the record's real root before it is opened; a
  symlink out is a named refusal, not a read of the neighbour's file.
- [ADR 0026](adr/0026-an-artefacts-id-is-the-hash-of-what-it-stores.md) — an
  artefact's id is the hash of the JSON it stores and is recomputed on read; a
  manifest edited after it was written is refused instead of replayed.
- [ADR 0027](adr/0027-a-record-directory-holds-one-design.md) — writing a
  design into a directory replaces the whole record, including `solved.rds`,
  so a rewritten manifest never replays the design it replaced.
- [ADR 0028](adr/0028-a-vcf-writer-emits-only-records-its-readers-admit.md) —
  `write_variants_vcf()` refuses a row its three readers would drop or
  reinterpret (symbolic/absent allele, POS outside the integer range, a tab in
  a field, a non-ACGTN allele, a non-representable depth), so a written VCF
  reads back as written.
- [ADR 0029](adr/0029-an-output-writer-creates-its-files-not-writes-through-a-link.md)
  — `write_marker_results()` and `export_primers()` declare every file they
  create and refuse to write through a link, the same rule and message as the
  record writers (ADR 0025 point 5), so an output set is never written outside
  its directory.
- [ADR 0030](adr/0030-a-derived-path-component-is-a-declared-name.md) —
  every path component a writer derives is a declared name: the outcomes
  handover refuses a link at `crates` or at a crate's pseudonym before the first
  crate exists, not only at the files inside it.
- [ADR 0031](adr/0031-a-named-root-is-normalised-before-a-sibling-is-derived.md)
  — the handover normalises `dir` before deriving `<dir>-identity.csv` from it;
  a trailing separator used to move the identity map inside the handover, where
  it would travel with the pseudonymised crates.
- [ADR 0032](adr/0032-the-corpus-exclusion-check-reads-the-resolved-directory.md)
  — the handover decides "outside the scanned corpus root" on `fs::path_real()`
  after creating `dir`, so a link at `dir` whose target is inside the corpus is
  refused instead of writing crates the next scan reads back.
- [ADR 0033](adr/0033-a-cache-and-a-rendered-file-are-declared-names.md) — a
  cache entry and a rendered medium are declared names too: `ensembl_gene()`,
  `ensembl_variants()`, `tair10_download()`, `marker_ensdb()` and
  `assemble_gif()` refuse a link at the name they are about to write.
- [ADR 0034](adr/0034-an-index-build-declares-every-file-it-writes.md) — a genome
  index is a declared set of names too: the bowtie, BLAST and FM builders refuse
  a link at any file the engine creates, and a linked `.1.ebwt`/`.nsq`/`.files`
  is not counted as a finished index.
- [ADR 0035](adr/0035-a-guard-refuses-a-name-a-hit-test-only-reports-one.md) —
  the writer gate's guard list names only calls that refuse a name; a cache hit
  test reports and is not a guard, and the write scanner matches the imported
  call form as well as the namespaced one.
- [ADR 0036](adr/0036-a-nested-closure-is-a-writer-of-its-own.md) — a closure
  inside a function is its own writer: the guard must be in the closure that
  writes, and a primitive built as text is not a write.
- [ADR 0037](adr/0037-the-write-vocabulary-names-every-primitive.md) — the write
  vocabulary names every primitive that creates a file: `writeXStringSet()` is
  a writer, and the self-test proves the list cannot silently shrink.
- [ADR 0038](adr/0038-a-depth-the-writer-refuses-is-not-a-depth-the-reader-reports.md) —
  the `AD` fallback admits only non-negative whole counts within integer range;
  a depth the writer refuses is `NA`, not a dosage outside `0`/`1`/`2`/`NA`.
- [ADR 0039](adr/0039-a-negative-depth-carries-no-confidence.md) — the depth
  term of `variant_confidence()` is floored at zero, so `weight` stays in
  `[0, 1]` and a negative `DP` weighs nothing rather than less than nothing.
- [ADR 0040](adr/0040-a-validator-enforces-the-unit-the-contract-names.md) —
  the metrics validator enforces the unit the contract names: integer fields
  are whole numbers, and `gpu_util` is a fraction in `[0, 1]`, not a
  percentage.
- [ADR 0041](adr/0041-a-genotype-is-its-allele-multiset.md) — a biallelic
  genotype is classified by its allele multiset, so `1/0` and `1|0` get the
  same `het` class, weight and depth-gate verdict as `0/1`.
- [ADR 0042](adr/0042-a-threshold-is-a-count-not-a-number-to-truncate.md) — a
  sample-size threshold is validated as a whole number before the cast, so
  `min_lines = 4.9` no longer passes a four-line panel.
- [ADR 0043](adr/0043-a-panel-gives-one-call-per-line-and-target.md) — a panel
  carries one call per line and target; two different calls are refused
  instead of resolved by file order.
- [ADR 0044](adr/0044-a-count-has-one-definition.md) — one
  `is_whole_number()` predicate backs `min_lines`, `max_markers`,
  `spacer_len` and `min_evidence`, so `Inf` reaches each gate's own message.
- [ADR 0045](adr/0045-a-position-is-a-whole-number-before-the-cast.md) — a
  `pos` is checked before `as.integer()`, so a panel row at 250.9 no longer
  scores the target at 250.
- [ADR 0046](adr/0046-a-design-key-names-every-input-the-design-reads.md) — a
  design key names `alt2` and `strand`, so two rows at one locus are no longer
  answered by one design.
- [ADR 0047](adr/0047-a-search-radius-is-a-whole-number-before-the-cast.md) — a
  `max_mismatch` or `k` is checked before `as.integer()`, so `1.9` no longer
  scans radius 1 and `Inf` no longer reaches a base R error.
- [ADR 0048](adr/0048-a-base-pair-threshold-is-a-whole-number-before-the-cast.md) — a
  `min_dist`, `min_gap` or `flank` is checked before `as.integer()`, so `5.9`
  no longer lowers a resolvable-gap floor to 5.
- [ADR 0049](adr/0049-a-worker-count-is-a-whole-number-before-the-cast.md) — a
  `threads`, `nthreads` or `cores` is one positive whole number before the cast,
  so `0.5` no longer becomes 0 workers and `Inf` no longer reaches an engine as
  `NA`.
- [ADR 0050](adr/0050-a-genomic-interval-is-whole-before-the-read.md) — a
  `start` or `end` is checked before `as.integer()`, so `2.9` no longer reads
  from base 2, `NA` no longer reads from base 1 on one backend and fails on the
  other, and a reversed interval gets the package message.
- [ADR 0051](adr/0051-a-nucleotide-length-is-whole-before-the-design-grid.md) — a
  guide spacer or target-site length is one or more positive whole numbers of
  nucleotides, so `20.9` no longer designs a 20 nt guide or a 20-position
  weight ladder, and `NA` no longer reaches a base R `if`.
- [ADR 0052](adr/0052-a-palindrome-count-is-whole-before-the-scan.md) — the arm
  length, loop length and mismatch budget of `has_palindrome()` are whole
  before `findPalindromes()`, so `max_mismatch = 1.9` no longer loosens the
  answer and `NA` no longer raises Biostrings' message.
- [ADR 0053](adr/0053-a-sample-selector-names-a-row-it-does-not-round.md) —
  `read_variant_depth(sample = )` refuses a fractional index instead of reading
  the VCF row below it.
- [ADR 0054](adr/0054-a-stabilising-mismatch-is-a-whole-distance-inside-the-primer.md) —
  `design_as_primers()` checks `lengths` and `stab_ats` before the grid, so
  `2.9` no longer places the mismatch at 3 and labels it -2, `0.5` no longer
  replaces the 3'-terminal allele base, and a position past the 5' end no
  longer prepends a base.
- [ADR 0055](adr/0055-a-common-primer-search-names-whole-lengths-gaps-and-anchor.md) —
  `design_common_primers()` checks `snp_i`, `lengths` and `gaps` before the
  grid, so `lengths = 20.9` no longer records `len` 20.9 for a 20 nt primer
  and `snp_i = 80.9` no longer reports start 100.9.
- [ADR 0056](adr/0056-the-shared-primer-grid-names-whole-lengths.md) —
  `primer_candidates()` checks `lengths` before the grid, so
  `design_hrm_marker(lengths = 20.9)` no longer records `product` 86.9 for a
  20 nt pair, and every designer that passes its `lengths` through the grid
  inherits the refusal.
- [ADR 0057](adr/0057-a-lamp-length-is-checked-before-the-swallowed-grid.md) —
  `design_lamp_marker()` checks `arm_lengths` and `outer_lengths` at the
  entry, so a fraction is refused by name instead of being swallowed by
  `safe_candidates()` and reported as "No LAMP primer set passed".
- [ADR 0058](adr/0058-a-repeat-scan-names-whole-units-and-copies.md) —
  `repeat_regex()` checks `units` and `min_copies` before it builds the
  back-reference, so `find_repeats(min_copies = 2.9)` no longer accepts a
  2-copy repeat, `0.5` no longer reaches a stringi interval error, and
  `design_ssr_marker()` refuses a fractional repeat by name.
- [ADR 0059](adr/0059-an-as-primer-anchor-is-whole-before-the-window.md) —
  `design_as_primers()` checks `v_start`, `variant_offset` and a `linked`
  offset before it builds the template, so a fraction is refused by name
  instead of truncating into a different molecule.
- [ADR 0060](adr/0060-a-target-window-names-its-whole-locus.md) —
  `snp_template()` names `pos` before it cuts the window, and
  `strand_gc_hint()` names `pos` and `flank`, so every single-locus designer
  refuses a fraction instead of building for a different SNP.
- [ADR 0061](adr/0061-a-target-pick-names-its-whole-tuning-counts.md) —
  `pick_target_snp()` names `clean_3p`, `specificity_candidates` and
  `max_tries` before the ranking scan, so a fraction no longer truncates a
  guard band or reaches dplyr`s own "`n` must be a round number".
- [ADR 0062](adr/0062-a-target-screen-names-its-whole-window-and-budget.md) —
  `screen_snp_targets()` names `lengths`, `clean_3p` and `hotzone` before the
  placement grid, so a fraction no longer shifts the window into a `start`/`end`
  error and `hotzone = 7.9` no longer tolerates one variant fewer.
- [ADR 0063](adr/0063-a-palindrome-scan-names-the-same-counts-as-its-fast-sibling.md) —
  `find_palindromes()` names `min_armlength`, `max_looplength` and
  `max_mismatch` with the same bounds as `has_palindrome()`, so the two entry
  points to one Biostrings scan answer a fraction the same way.
- [ADR 0064](adr/0064-a-terminal-window-is-whole-before-it-is-cut.md) —
  `terminal_dg()` names `n` before `substr()`, so `n = 5.9` no longer anneals
  a 6-mer and returns its dG under a 5-mer label.
- [ADR 0065](adr/0065-two-pool-limits-are-whole-base-pair-counts.md) —
  `primer_set_compatibility()` names `min_cross_run` and `max_selfcomp` as
  whole bp counts, so `min_cross_run = 6.5` no longer lets a 6 bp cross dimer
  pass a threshold the caller set above 6.
- [ADR 0066](adr/0066-an-off-target-seed-length-is-whole-before-it-becomes-an-index.md) —
  `offtarget_profile()` names `seed_len` before `mismatch_weights()`, so `Inf`
  no longer seeds the whole primer and `-1` no longer grows the weight vector
  past the oligo.
- [ADR 0067](adr/0067-a-frame-rate-is-positive-and-a-hold-is-whole.md) — an
  `fps` is one positive finite number and `hold` one non-negative whole count
  before the GIF is stitched, so `0` no longer gives `-delay Inf`.
- [ADR 0068](adr/0068-a-position-column-is-whole-in-its-spelling.md) — a
  character position is judged by its spelling and `as_variant_row()` checks
  its selector and its chosen row before the cast, so `2801.5` cannot become
  2801.
- [ADR 0069](adr/0069-a-genbank-location-is-read-whole-or-refused.md) — every
  boundary of a GenBank feature location is a whole positive number before the
  cast, so `100.5..120` is refused by the location, not shortened to
  `100..120`.
- [ADR 0070](adr/0070-a-selector-is-resolved-outside-the-data-mask.md) — the
  VCF chromosome selector is resolved before `dplyr::filter()`, so a bare name
  cannot read the data column and turn the filter into a no-op.
- [ADR 0071](adr/0071-a-region-bound-is-a-coordinate-before-the-cast.md) — a
  data-frame/list region bound is judged by its spelling before
  `as.integer()`, so `10.5` is refused instead of read as 10.
- [ADR 0072](adr/0072-a-feature-chromosome-is-one-name.md) — a feature
  chromosome selector is one non-empty name compared with the column, so a
  vector or `NA` cannot recycle into a different row set.
- [ADR 0073](adr/0073-a-diagnostic-mask-position-is-whole-in-its-spelling.md) —
  a diagnostic-mask position is judged by its spelling before `as.integer()`,
  so `10.9` is refused instead of flagging base 10.
- [ADR 0074](adr/0074-a-gt-allele-index-is-whole-in-its-spelling.md) — a GT
  allele token must be digits before the cast, so `1.5/1` is an absent call,
  not a hom-alt genotype.
- [ADR 0075](adr/0075-a-fixed-input-position-is-whole-before-the-cast.md) — a
  fixed SNP and a chunk table check `pos` by its spelling before
  `as.integer()`, so `10.9` and `-5` are refused, not shifted.
- [ADR 0076](adr/0076-a-panel-variant-table-position-is-whole-in-its-spelling.md) —
  a panel variant table is checked at its seam, so `20.9` cannot answer for the
  haplotype variant at 20.

## Operator decisions

- [decisions/README](decisions/README.md) — dated operator decisions that close
  a queue item with a measurement or a policy.
- [Decision 0001](decisions/0001-16gb-fixpur.md) — a 16 Gb fixpur is a disk job
  on per-chromosome shards (measured peak RSS), not a 21.5 GB RAM job.
- [Decision 0002](decisions/0002-ci-strict-gate.md) — CI fails when a linter, a
  test runner or the test files are absent; the release leg runs the local gate.
- [Decision 0003](decisions/0003-real-soybean-locus-crate.md) — the crate
  fixture uses four public soybean loci (PMC13610494, GmHapMap LD/MAF) instead
  of the private GWAS tables, and stays in Wm82.a2.v1 coordinates.
- [Validation panel 2026-11-30](decisions/2026-11-30-validation-panel.md) — the
  101 digital loci are hypotheses: the panel stratifies them into designable,
  held-for-T1 and not-designable, fixes the sample size and controls, and
  separates what is reproducible now from what needs a laboratory.
- [KASP design ceiling 2026-12-01](decisions/2026-12-01-kasp-design-ceiling.md) —
  random GmHapMap SNPs cap at 38.3% under six profiles; the 80–90% target moves
  to a designability-screened panel and no specificity gate is lowered.
- [Doomed locus in the panel example 2026-12-10](decisions/2026-12-10-doomed-locus-in-panel-example.md) —
  the AGP10 one-base indel stays as the negative example; the shipped KASP
  proxy at 19,802 bp / r2 = 0.989 is the rescue, and 213 is unchanged.

## Docs and artifacts layer

- [docs/INDEX](INDEX.md) — this page.
- [docs/decision-audit](decision-audit.md) — where each threshold's number comes
  from (`source` and the `CRITERION_EVIDENCE` rung), and where a cross-scheme
  invariant deliberately does not hold (ZW0.1, Z11.1).
- [docs/artifacts.yml](artifacts.yml) — the artifact manifest (source of truth).
  Committed artifacts only: the logo, the two README decision trees, the 20
  per-chemistry decision SVGs in `vignettes/figures` and the 20 vignette gallery
  SVGs. The `.txt` twins of the decision SVGs are committed too; only the
  `vignettes/figures/*.png` rasters are generated locally and ignored.
- [docs/generated/artifacts.md](generated/artifacts.md) — the generated artifact
  graph; one heading per artifact with links to the artifact, its generator,
  its code and the docs that consume it.
- [docs/generated/graphify-health.md](generated/graphify-health.md) — the code
  graph's health and what it does not prove; regenerated by
  `dev/graphify-health.R --write` from the local `graphify-out/graph.json`.

Refresh and check the manifest after changing a figure, its generator or the
engine it reads:

```sh
Rscript dev/artifacts.R --write    # hashes + docs/generated/artifacts.md
Rscript dev/check-artifacts.R      # stale/orphan gate (exit 1)
Rscript dev/check-docs.R           # orphans, links, include_graphics, backlinks
Rscript dev/graphify-health.R --check   # code-graph invariants (skips without a graph)
```
- [ADR 0077](adr/0077-a-locus-row-and-its-range-bridge-are-whole-in-their-spelling.md) —
  the shared locus row and the exported `GRanges` bridge judge `pos` before the
  cast, so `10.9` and `-5` are refused, not designed or ranged.
- [ADR 0078](adr/0078-a-plotted-feature-interval-is-whole-in-its-spelling.md) —
  the feature table behind a plotted annotation judges `start`/`end` before the
  cast, so `10.9` and `-5` are refused, not drawn a base off.
- [ADR 0079](adr/0079-the-cast-gate-judges-an-interval-too.md) — the cast gate
  judges `start`/`end` like `pos`, so an unguarded interval cast fails the
  check instead of waiting for an audit.
- [ADR 0080](adr/0080-the-gate-checks-the-days-run-metrics.md) — the internal
  gate validates the current day's run metrics, so a row with a prose id fails
  on the day it lands instead of a later manual report.
- [ADR 0081](adr/0081-a-threshold-is-whole-in-its-spelling-before-the-cast.md) —
  a base-pair/copy threshold is judged whole before the cast, and the cast gate
  sees a direct `min_*`/`max_*` cast too.
- [ADR 0082](adr/0082-a-guard-covers-the-cast-it-names.md) — a guard covers the
  cast it names, so one checked column no longer blesses its neighbour's cast;
  `offtarget_profile()` judges both hit bounds.
- [ADR 0083](adr/0083-an-external-record-is-judged-before-its-cast.md) — the
  Ensembl getters judge `start`/`end`/`strand` from the cached record before
  the cast, so a fractional record is refused instead of truncated.
- [ADR 0084](adr/0084-annotation-is-asked-about-the-rows-the-caller-named.md) —
  `annotate_variants()` judges `pos` before `IRanges()` can truncate it and
  applies the documented `gene` bounds, not only the chromosome.
- [ADR 0085](adr/0085-the-geometry-helpers-judge-their-numbers.md) —
  `primer_interval()`, `as_3p_interval()` and `as_anchor()` judge the numbers
  they are built from, so a fractional length no longer yields a wider primer.
- [ADR 0086](adr/0086-a-frequency-is-a-proportion-before-it-weighs-anything.md) —
  a `pop_freq`, a MAF override and a haplotype share are judged as proportions
  before they weight anything, and an unknown weight counts one variant.
- [ADR 0087](adr/0087-a-frequency-ranks-nothing-until-it-is-a-proportion.md) —
  `pop_freq` is judged as a proportion before it ranks: a percent table no
  longer chooses the less common locus in the MAF tie-break.
- [ADR 0088](adr/0088-a-window-is-judged-before-it-filters.md) —
  a Tm or GC window is judged at the public entry: an `NA`, reversed or percent
  window names its argument instead of reporting "no primer set passed".
- [ADR 0089](adr/0089-a-ranking-target-is-one-number-before-it-ranks.md) —
  a preferred Tm (`target_tm`, `as_tm_target`, `com_tm_target`) is one finite
  number before it ranks: `NA` no longer leaves the grid order posing as a
  ranking, and a pair is no longer recycled across the column.
- [ADR 0090](adr/0090-a-strand-is-one-of-two-names-before-it-places-a-primer.md) —
  a strand selector is `"+"` or `"-"` before it places a primer, so an unknown
  spelling can no longer design the minus-strand molecule under the caller's
  label.
- [ADR 0091](adr/0091-an-amplicon-window-is-a-window-before-it-filters.md) —
  the amplicon window (`min_product`/`max_product`, `min_amplicon`/`max_amplicon`)
  is one increasing pair before it filters: `NA` no longer dies inside `.PDict()`,
  a reversed pair no longer survives as its degenerate centre, and a pair is no
  longer recycled across the candidate column.
- [ADR 0092](adr/0092-a-band-gap-threshold-is-a-count-of-base-pairs-before-it-filters.md) —
  the CAPS/dCAPS `min_gap` is one non-negative whole number before it filters:
  `NA` no longer blanks every `resolvable` verdict, the string `"50"` no longer
  compares lexicographically and a vector is no longer recycled across enzymes.
- [ADR 0093](adr/0093-a-fold-window-is-judged-before-the-amplicon-is-folded.md) —
  the fold window (`min_single_stranded`, `max_length`) is judged before the
  amplicon is folded: an out-of-range fraction no longer turns every status into
  `warn`/`pass`, and `max_length` no longer reaches `sprintf()` as a string or a
  fraction.
- [ADR 0094](adr/0094-a-recipe-amount-is-judged-before-the-arithmetic.md) — every
  `kasp_mix_recipe()` amount is a positive number (a fraction of overfill, a
  whole well count) before the arithmetic: a negative or missing total no longer
  prints as a pipetting plan, and a fractional well count no longer becomes a
  different number of wells.
- [ADR 0095](adr/0095-both-dg-adapters-judge-salt-and-temperature.md) — both
  dG adapters judge `na` and `temp` as one finite number before the model: the
  pure-R adapter no longer keeps a pair's first value, turns `NA` into an `NA`
  dG or `"37"` into a base R arithmetic error, and the engine option no longer
  changes what is accepted.
- [ADR 0096](adr/0096-an-impossible-read-count-carries-no-confidence.md) — a
  pair of read counts that cannot be true (`alt_depth > depth`, a negative ALT
  count, an infinite depth) yields `NA` fraction and weight and no confident
  call, instead of a confident homozygote from impossible input.
- [ADR 0097](adr/0097-a-recombination-rate-is-one-number-before-it-ranks.md)
  — `marker_pareto()` judges `recombination` as one finite non-negative number
  before Haldane's conversion; a pair used to be multiplied row-wise into two
  different rates, and `NA`/`Inf` only failed later under the derived
  `linkage_risk` name.
- [ADR 0098](adr/0098-a-temperature-is-above-absolute-zero.md) — both dG
  engines and the `reaction_conditions()` constructor refuse a Celsius
  temperature at or below absolute zero by name; a negative temperature
  flipped the sign of `dH - T*dS` and read as a very stable duplex.
- [ADR 0099](adr/0099-a-salt-concentration-is-not-negative.md) — a negative
  `na` is refused by name in both dG engines (UNAFold printed `-2147480`
  kcal/mol), and `na = 0` returns `NA` everywhere instead of `+1.96` from one
  engine.
- [ADR 0100](adr/0100-an-annealing-temperature-is-one-number.md) —
  `pcr_efficiency()` refuses a vector, a string, `NA` or a below-zero-Celsius
  `temp` by name; a pair used to be recycled into two efficiencies and `-300`
  returned a plausible `0`.
- [ADR 0101](adr/0101-a-cap-is-a-count-or-inf.md) —
  `assemble_kasp_assay()` judges `clean_3p`, `max_footprint_variants`,
  `min_disc` and `specificity_candidates` at entry; `NA` used to disable the
  hard footprint cap silently and a vector reached base R's `if`.
- [ADR 0102](adr/0102-a-limit-is-a-two-number-window.md) — `asq_limits()`
  judges `amplicon`, `as_tm` and `com_tm` as two-number increasing windows;
  a one-number slot left an `NA` bound and every candidate silently failed.
- [ADR 0103](adr/0103-a-haplotype-window-is-one-whole-width.md) —
  `haplotype_groups()` judges `window` as one positive whole number before the
  template signature; `NA` made every group share `NA:NA:NA` and `0` left an
  empty signature, so distinct templates read as one group.
- [ADR 0104](adr/0104-an-fm-mismatch-budget-is-judged-before-the-mapper.md) —
  `specificity_fm()` judges `max_mismatches` before `check_installed()` and
  the mapper; a pair was recycled per primer inside C and `NA` named no
  argument.
- [ADR 0105](adr/0105-an-artefact-names-the-scenario-its-caller-states.md) —
  `marker_locus_crate(scenario = )` was never read and the panel re-stamped a
  fixed `"J3"`; the label now reaches the artefact, and `check_scenario()` is
  the single allow-list.
- [ADR 0106](adr/0106-an-argument-never-read-is-not-an-api.md) —
  `in_silico_pcr(pam = )` promised a PAM/PFS check and never read it; the
  argument is removed, and `specificity_verdict()` stays the only PAM entry.
- [ADR 0107](adr/0107-the-unread-formal-rule-is-a-checked-ledger.md) —
  the rule that closed `pam`, `tolerance` and two internal formals by hand is
  now `dev/check-formals.R` step `2b3b`: an unread formal fails unless the
  interface is justified in `dev/formals.yml`.
- [ADR 0108](adr/0108-a-drawn-nonce-leaves-the-callers-stream-alone.md) —
  the salt of `marker_export_outcomes()` advanced the caller's `.Random.seed`;
  a draw now preserves the stream, and `dev/check-rng.R` (step `2b3c`) holds
  every RNG use to the rule through `dev/rng.yml`.
- [ADR 0109](adr/0109-the-rng-roster-names-every-primitive.md) — the gate from
  0108 named eight primitives, so a bare `rgamma()` passed, and a bare
  `set.seed()` reset the stream the gate protects. The roster is now every
  primitive in `?Random` plus the seed setters, probed one by one on every run.

- [ADR 0110](adr/0110-a-dossier-position-is-whole-before-it-is-compared.md) —
  `locus_dossier_locus()` cast `bp` with `as.integer()` before judging it, so a
  fractional dossier position designed at the base below it and the record's
  self-disagreement check compared two truncations. Both recorded positions are
  now judged in their recorded form before the cast.

- [ADR 0111](adr/0111-the-cast-gate-names-bp.md) — the cast gate knew six
  spellings of a position and not `bp`, the field the ZV151 dossier uses; the
  roster now names it, with a self-test fixture so the row is exercised.

- [ADR 0112](adr/0112-a-dossier-chromosome-is-compared-with-its-association.md) —
  the dossier repeats the locus in `locus` and `associations[[1]]`; only `bp`
  was compared, so two chromosomes reached the genome lookup. Both names are
  now compared after a `Chr`-prefix normalisation.

- [ADR 0113](adr/0113-a-variant-row-chromosome-is-one-name.md) — the
  chromosome selector of `as_variant_row()` was compared with base recycling:
  a pair of names kept one arbitrary row. The rule ADR 0072 set for
  `marker_features()` now applies to the variant-row selector too.

- [ADR 0114](adr/0114-a-chunk-window-is-a-position-before-it-slices.md) — the
  `from`/`to` window of `marker_chunk()` reached `substr()` and `:` unwatched:
  `from = 350.5` gave a 201-base reference, a 200-column alignment and
  fractional variant positions. Both bounds are now whole before the slice.

- [ADR 0115](adr/0115-a-feature-interval-is-ordered-before-the-table-keeps-it.md) —
  `marker_features()` judged both bounds whole and positive but kept a row with
  `start > end`, so a GFF gene `2900..2801` came back with width `-99`. The
  inverted row is now refused by number, like the VCF and region readers.

- [ADR 0116](adr/0116-a-requested-region-is-judged-before-the-request.md) —
  `ensembl_variants()` judged the Ensembl response but not its own arguments:
  a fractional `start` asked the server for a region that does not exist and
  minted a cache key no whole-bound call can share. `chrom`, `start` and `end`
  are now judged before the request.

- [ADR 0117](adr/0117-a-site-class-judges-the-reference-allele.md) — a site
  class judged the ALT roster and took `ref` as given: a one-base deletion was
  reported as `biallelic`, and a lower-case REF was a different allele from its
  upper-case spelling. The REF is now judged before the roster is read.

- [ADR 0118](adr/0118-an-allele-roster-is-compared-without-case.md) —
  `marker_snp_alts()` compared REF and ALTs exactly, so an `alt2 = "A"` under
  `ref = "a"` entered the degenerate 3' code and the "ALT" primer also matched
  the reference. The roster and the REF are now compared without case.

- [ADR 0119](adr/0119-a-dead-code-audit-counts-calls-not-words.md) —
  `dev/audit-deps.R` counted words, so a function named only in a comment passed
  as live and "0 dead" read as a fact. A reference is now parsed code: comments
  are gone, a `glue`/`cli` brace is a call, vignette prose is not, and
  `--self-test` pins the rules.

- [ADR 0120](adr/0120-an-enzyme-cut-offset-is-whole-in-its-spelling.md) —
  `caps_fragments()` read a caller's `enzymes$cut` with `as.integer()`, so a cut
  of `1.5` made the same digest as `1`; `caps_enzyme_table()` now judges the
  offset, and `cut` is part of the cast gate.

- [ADR 0121](adr/0121-a-chromosome-name-that-was-not-given-is-not-a-chromosome.md) —
  `ath_chrom()` invented a contig for a name it was never given (`NA` came out
  as `"ChrNA"`, `""` as `"Chr"`) and read `"mt"`/`"MT"` case-sensitively, so every
  reader repeated its own guard and `ensembl_gene()` could return a gene on
  `"Chr"` or a silent zero-row table. A missing name is now `NA`, the alias
  lookup is case-blind, and the Ensembl getters refuse such a record.

- [ADR 0122](adr/0122-a-lower-case-sequence-is-the-same-sequence.md) —
  `repeat_regex()` was the one case-sensitive sequence pattern in the package:
  `has_repeat("acacac")` answered `FALSE` while `has_repeat("ACACAC")` answered
  `TRUE`, so a lower-case oligo passed the run/SSR screen untouched. The one
  builder now carries `(?i)`, and `has_run()`, `has_repeat()`, `find_repeats()`
  and `plot_ssr()` agree on case like every other sequence predicate.

- [ADR 0123](adr/0123-a-target-that-names-no-allele-is-refused.md) —
  `screen_snp_targets()` built its row set with `nchar(ref) == 1L`; `nchar(NA)`
  is `NA`, `which()` drops it, and a variant table with a missing `ref`/`alt`
  came back as a silent 0 × 0 tibble — "no SNP here" for a table it never read.
  The table is now judged before the genome request (position, chromosome,
  allele) with the row named, and `genome_seq()` names an unknown sequence for
  a bare `DNAStringSet` too.

- [ADR 0124](adr/0124-a-lower-case-oligo-melts-at-the-same-temperature.md) —
  `primer_tm()` handed its sequence to `TmCalculator`, which cleans bases
  case-sensitively: the lower-case spelling of one molecule answered `NA`
  ("fewer than two A/C/G/T/I bases remained") where the upper case answered
  58.48 °C. The boundary now upper-cases, as every other sequence boundary does;
  the dG paths were already case-blind.

- [ADR 0125](adr/0125-a-value-outside-the-allowed-set-is-refused.md) —
  `primer_interval()` read "not `+`" as minus, so `"x"`, `""` or `NA` silently
  built the other strand's window; `genome_length()` looked a name up with
  `[[`, which is `length 0` for a bare `DNAStringSet` and a subscript error for
  a `marker_genome`, so `snp_template()` refused a coordinate instead of naming
  the missing sequence. Both boundaries now name the value they could not read.

- [ADR 0126](adr/0126-a-target-strand-outside-the-set-is-refused.md) —
  `marker_targets(strand = )` stored any value, and `normalise_locus_strand()`
  read "not `-`" as plus: `"minus"`, `"x"`, `""` or `NA` designed the
  plus-strand alleles under a label that said otherwise. The plan check and the
  orientation step now refuse the first such row, naming it.

- [ADR 0127](adr/0127-a-registered-scheme-is-resolved-in-the-registry.md) —
  `scheme_conditions()` and `specificity_policy()` read only static tables, so a
  scheme registered with `marker_technology(base = "rpa")` got the 60 °C PCR
  window, no informational-Tm flag and no "crowding" term while the registry
  said `rpa`, and its own policy could not be fetched by its own id. Both
  fallbacks now read the registry family; built-in ids and the documented
  PCR-style fallback for an unknown id are unchanged. Amended 2026-11-29: that
  fallback answered `"lampp"` with the 60 C PCR window, so a LAMP typo ran every
  dG and dimer screen 5 C below its chemistry; an id in no table and no
  registry is now refused by name, while the registered family `kasp` keeps the
  PCR window it needs (ZV254)

- [ADR 0128](adr/0128-a-character-outside-the-tm-alphabet-is-refused.md) —
  `TmCalculator` keeps only `A`/`C`/`G`/`T`/`I` and silently drops the rest, so
  `primer_tm("ACGT1ACGTAC")` answered the Tm of `ACGTACGTAC` (22.06) and an
  RNA base, an IUPAC degeneracy or `NA` scored a molecule nobody named (the
  last one through an IRanges error). The boundary now refuses any character
  outside the alphabet and names the oligo and the character; `I` and the
  documented `NA` for an empty string are unchanged.
- [ADR 0129](adr/0129-a-haplotype-frequency-is-a-proportion-in-its-spelling.md) —
  `normalise_haplotypes()` cast `freq` with `as.numeric()` and kept `NA` as
  "unmeasured", so a share written as a percentage (`"60%"`, `"0,6"`) read as
  not measured and a factor column read its level code (`factor("0.4")` became
  1, a 100 % haplotype). The reader now judges the cell with
  `bad_proportion()` and refuses it by row; `NA` stays unmeasured and the
  numeric cases keep their messages.
- [ADR 0130](adr/0130-a-coverage-ratio-needs-every-weight.md) —
  `marker_population_checks()` summed `hits$freq` with `na.rm = TRUE` on both
  sides of the `hap covered` ratio, so an unmeasured haplotype left the
  denominator: one measured 5 % binder beside two unmeasured non-binders read
  "100%" and `ok`, while `panel_footprint_dropout()` answered `NA` for the same
  marker. An unknown share or binding now makes the coverage `"-"`, which the
  gate grades `unknown`, never a pass.
- [ADR 0131](adr/0131-a-partial-sum-is-not-a-total.md) —
  `marker_attach_haplotypes()` and `marker_alt_alleles()` summed the ALT
  carriers' frequencies with `na.rm = TRUE`, so a partially measured allele
  reported the measured part as its frequency: one carrier at 6 % beside an
  unmeasured one printed `ALT freq 6% ok`, and the gate's "unknown frequency"
  branch could never fire because the value was never `NA`. Both sums now
  refuse to drop a carrier; an ALT frequency is `"-"` (gate: `unknown`) until
  every carrier is measured, and a monomorphic target still sums to `0`.
- [ADR 0132](adr/0132-an-unknown-frequency-is-answered-not-crashed.md) —
  `informativeness_haplotypes()` summed every haplotype's share and then tested
  `if (total > 0)`, so a legitimate unmeasured share (`freq = NA`, accepted by
  the reader since ADR 0129) met `if (NA > 0)` and the whole scoring call died
  with `missing value where TRUE/FALSE needed`, losing the measurable targets
  with it. Without every weight the scorer now answers `no_data` with `NA`
  numbers and a reason that names the unmeasured share; a fully measured table
  is unchanged.
- [ADR 0133](adr/0133-a-tm-gap-needs-every-measurement.md) —
  `marker_generic_checks()` built `probe Tm - primer Tm (C)` as
  `min(probes$tm, na.rm = TRUE) - max(primer_tm, na.rm = TRUE)`, so an
  unmeasured probe left the minimum: one measured probe at 67 C beside an
  unmeasured one read 5.7 C and graded `pass`, and an all-unmeasured pair
  returned `Inf` with a base-R warning. The row is now `unknown` until every
  probe and primer has a finite Tm; a fully measured pair is unchanged.
- [ADR 0134](adr/0134-a-value-that-was-not-given-is-refused.md) —
  `write_marker_results()`, `export_primers()` and `marker_primer_table()` built
  the output base name and the ordered oligo rows by interpolating a record with
  `glue()`/`paste0()`, which render a missing field as the literal `NA`: two
  unnamed designs shared `marker_NA_*.csv` (the second silently overwrote the
  first) and a missing `as_alt` became an orderable primer of sequence `NA`,
  length 2. Each field written into an output is now checked by `given_field()`
  and refused by name; a fully named record is byte-for-byte unchanged.
- [ADR 0135](adr/0135-an-unknown-base-in-the-anchor-window-is-not-a-match.md) —
  `rpa_anchor_score()` built its mismatch set with `t[idx] %in% c("A", "C", "G",
  "T")`, so an unknown template or primer base (`N`, empty) left the set and was
  counted as a match: `ACGTACGTNN` scored `penalty 0`, `basis "exact"`. A base
  outside A/C/G/T in the anchor window now makes the penalty `NA` with
  `basis "unknown base in the anchor window"`; a measured anchor scores as
  before. The score has no production consumer yet (ZV185).
- [ADR 0136](adr/0136-a-file-with-no-records-still-has-its-columns.md) —
  `read_variant_depth()` documented seven columns, but on a 0-record VCF
  `unlist(str_split(character(0), ","))` is `NULL` and a `NULL` column is no
  column: `alt` vanished, came back last and the reader warned "Unknown or
  uninitialised column" twice. Both paths now build `alt` as a 0-length
  character column, so positional selection means the same on every input.
- [ADR 0137](adr/0137-a-file-that-names-no-record-is-refused.md) —
  `read_genbank()` on a 0-byte `.gbk` answered 0 rows and `read_transcripts()` /
  `read_genome_fasta()` answered a 0-sequence set, so a truncated download read
  as "this genome has nothing", several steps downstream. All three now refuse
  by name (`no 'LOCUS' line`, `names no sequence`); a `LOCUS` record with no
  feature still answers 0 rows.
- [ADR 0138](adr/0138-a-build-that-wrote-no-files-is-not-a-built-index.md) —
  `Rsubread::buildindex()` returns `NULL`/`TRUE` and prints "successfully built"
  after writing only its log (a full `/tmp` does this), and
  `Rsubread::align()` then dies in `.stop_quietly()` with no message at all.
  `marker_fm_index()` and `specificity_fm()` now check `<basename>.files` and
  refuse by name, with the log path and the likely cause in the sentence.
- [ADR 0139](adr/0139-a-path-that-does-not-exist-is-not-the-directory-above-it.md) —
  `marker_artefact_read()` decided "directory or manifest" with `fs::is_dir()`,
  which is `FALSE` for a path that is not there; the reader then looked for
  `artefact.json` in the parent and, when the parent was an artefact, answered
  that record under the mistyped path — no error. A path that does not exist is
  now refused by name.
- [ADR 0140](adr/0140-a-scan-with-no-hit-still-has-its-columns.md) —
  `hit_tables_per_chrom()` restated the hit table's schema only when
  `purrr::list_rbind()` returned `NULL`, but it drops the per-chromosome `NULL`s
  and answers a 0-column table, so a primer that hit nothing lost all eleven
  columns (`$penalty` was `NULL`). The schema is now restated whenever the
  bound result has no rows, matching `exact_hit_table()`.
- [ADR 0141](adr/0141-a-pool-with-no-primer-still-has-its-columns.md) —
  `primer_set_compatibility()` named the pool with
  `paste0("p", seq_along(primers))`; for an empty pool `seq_along()` is
  `integer(0)` while `paste0()` recycles to `"p"`, so every empty pool failed
  with `'names' attribute [1] must be the same length as the vector [0]`.
  An empty pool now answers the documented 0-row, 6-column table, like the
  empty scan of ADR 0140 and the 0-record VCF of ADR 0136.
- [ADR 0142](adr/0142-a-lower-case-oligo-is-the-same-oligo-to-the-run-screen.md) —
  `complementary_run()` compared the caller's spelling of the first oligo with
  the upper-case reverse complement Biostrings returns, so a lower-case pair
  found no complementarity at all: `primer_set_compatibility()` on a 20-mer and
  its reverse complement read `run 0` / `pass TRUE` while `dg` said `-18.6`.
  Both sides are now read in one case, including the 3'-fold test in
  `duplex_selfcomp()`.
- [ADR 0143](adr/0143-a-pool-entry-that-was-not-given-is-refused-by-its-name.md) —
  nothing between `unlist()` and the pairwise loop judged what a pool entry was:
  `NA` failed inside `purrr::map2_int()` without naming the argument, and a blank
  string came back as a clean row (`run 0`, `dg NA`, `pass TRUE`), so a value lost
  to a join read as a clean screen. A non-character pool and a blank/`NA` entry
  are now refused before the quadratic screen, the entry by the pool label the
  report would have printed.
- [ADR 0144](adr/0144-a-pool-entry-the-engine-cannot-read-is-refused-by-its-name.md) —
  ADR 0143 left the alphabet to the engine, assuming an unmatched character is
  merely non-complementary; measured, a character outside the engine's alphabet
  stops the screen inside `Biostrings::DNAString()` (`key 49 (char '1') not in
  lookup table`), naming neither the function nor the entry, while
  `tube_compatibility()` screens the same pool after mapping marks to `N`. Each
  entry is now judged by the engine's own constructor, before the pairwise loop,
  and refused by its pool name.
- [ADR 0145](adr/0145-a-manifest-that-holds-no-record-is-refused-by-its-path.md) —
  `artefact_manifest()` passed `artefact.json` straight to `jsonlite`, so an
  empty file answered `premature EOF` and a truncated one `invalid char in json
  text`, naming neither the artefact nor the file. One shared reader
  (`read_json_record()`) refuses an empty or unparsable record by its path and
  keeps the parser error as `parent`.
- [ADR 0146](adr/0146-a-crates-metadata-document-is-refused-by-its-path-too.md) —
  the same defect one function away: `marker_import_rocrate()` parsed its
  descriptor unguarded, so an empty crate metadata file answered `premature EOF`
  without naming the crate. It now reads through the same `read_json_record()`
  rule, and a document that parses but is not an RO-Crate 1.1 keeps its schema
  refusal.
- [ADR 0147](adr/0147-every-reader-of-a-written-json-record-names-its-path.md) —
  after ADR 0145/0146 three readers still parsed raw text: the locus dossier,
  the `.json` corpus and a crate's outcomes metadata. An empty or truncated file
  answered `premature EOF` with no path. All three now read through
  `read_json_record()`.
- [ADR 0148](adr/0148-a-feature-table-that-names-no-feature-line-is-refused-by-its-path.md) —
  `marker_features()` handed an empty or comment-only GFF3 to
  `utils::read.delim()`, which answered `no lines available in input` with no
  path; a whitespace-only file got a message naming `path`, not the file. A file
  that names neither a format nor a feature line is now refused by its path, and
  a declared `##gff-version 3` with no feature answers 0 rows, as ADR 0137 does
  for a GenBank record with no feature.
- [ADR 0149](adr/0149-a-parallel-backend-that-is-not-one-is-refused-by-its-argument-name.md) —
  a wrong `BPPARAM` reached `BiocParallel::bplapply()` and answered with an S4
  dispatch error naming neither the function nor the argument. `bp_lapply()` now
  refuses a value that is neither a `BiocParallelParam` nor a list of them,
  naming `BPPARAM` and its class, for every entry point that takes a backend.
- [ADR 0150](adr/0150-a-record-that-is-not-one-is-refused-by-its-argument-name.md) —
  `write_marker_results()`, `export_primers()` and `marker_primer_table()` took
  a gene symbol where the record belongs and failed at a base `$` access
  (`$ operator is invalid for atomic vectors`). One
  `check_assay_gene(assay, gene)` judges both arguments and names the one the
  caller must fix.
- [ADR 0151](adr/0151-a-checks-input-that-is-not-an-assay-is-refused-by-its-argument-name.md) —
  `marker_design_checks()` and `marker_risk()` read `assay$evaluation` and
  `assay$scheme` before judging the container: a number failed at a base `$`
  access, and a `data.frame` answered a plausible NA verdict. One
  `check_assay_record()` refuses a non-list by argument name and class.
- [ADR 0152](adr/0152-an-empty-dropout-table-keeps-its-documented-columns.md) —
  `design_sanger_marker()` documents `$allele_dropout` with seven columns, but
  three empty paths answered a 0x0 tibble: a reader of `$risk`, or
  `purrr::map_dfr()`, got `NULL` or a missing-column error. One
  `sanger_dropout_empty()` names the shape.
- [ADR 0153](adr/0153-a-screen-that-keeps-no-row-still-answers-its-columns.md) —
  `screen_snp_targets()` and `find_dcaps_enzymes()` document their columns but
  answered a 0x0 tibble when a scan kept no row (indel-only table, empty table,
  non-substitution allele, no candidate site). One empty-shape helper per
  function restates the schema; `$verdict` and `$resolvable` no longer read
  `NULL`.
- [ADR 0154](adr/0154-a-wobble-guard-is-defeated-by-the-test-it-feeds.md) —
  `wobble_mismatch()` returned `NA_character_` from its own guard and fed it to
  `%in%`, which answers `FALSE`; `N`, `R`, `""` and a multi-base string did the
  same. The pair now judges both alleles with `match()` and answers `NA`,
  matching `marker_mismatch_severity()` on the same input.
- [ADR 0155](adr/0155-a-weak-terminal-flag-that-cannot-name-its-class.md) —
  `design_as_primers()`'s `weak_terminal` tested a pair of the REF primer's 3'
  base with the REF allele, of which only `T:T` was reachable, and never read
  `alt`. The pair is now the physical primer:template base on each strand
  (`minimal` plus the `{G,T}`/`{A,C}` wobble), so the documented weak classes are
  reachable and the flag moves with `alt`.
- [ADR 0156](adr/0156-a-template-the-tm-boundary-cannot-read-is-not-a-candidate-primer.md) —
  `primer_candidates()` handed every window to `primer_tm()`, so one reference
  gap (`N`) in a 500 bp flank aborted `design_sanger_marker()` with a grid row
  number (`Oligo 1424 has \`N\``), and `safe_candidates()` read the same abort as
  an empty candidate set. A window outside the boundary's alphabet is now
  dropped by the shared grid and the scan continues.
- [ADR 0157](adr/0157-a-run-is-counted-in-any-case-and-an-unknown-anchor-is-not-zero.md) —

  `terminal_run()` matched `ACGT` case-sensitively, so a primer read from a
  soft-masked template with a 3-base 3' run was counted as 0 and ranked above a
  clean primer; a 3' base that names no base (`N`, an inosine) was also counted
  as 0. The count now folds case and answers `NA` for an unknown anchor.
- [ADR 0158](adr/0158-a-lower-case-primer-is-measured-not-filtered-out.md) —
  a lower-case primer is the same primer in the criterion table too
- [ADR 0159](adr/0159-a-homopolymer-run-is-counted-in-any-case.md) —
  the homopolymer primitive folds case, and a sequence with nothing to count
  answers `unknown` instead of `-Inf`
- [ADR 0160](adr/0160-a-drawn-base-is-read-in-the-case-it-was-written-in.md) —
  the plot layer folds case before it complements a base or tests it, so a
  lower-case oligo draws, pairs and clamps like its upper-case twin; the
  drawing keeps the spelling the caller gave it
- [ADR 0161](adr/0161-a-lower-case-pair-still-gets-its-near-pass.md) —
  a lower-case pair is not a degenerate pair: the near pass and its warning read
  the base content, not the spelling, and `dev/check-case.R` keeps every literal
  `ACGT` predicate registered or folded
- [ADR 0162](adr/0162-a-base-set-is-a-set-whatever-it-is-called.md) —
  the case gate resolves a base set held in a constant and names the set
  operations; the first run found a LAMP target whose lower-case ALT became a
  lower-case 3' clamp, so the designer now folds the target's alleles once
- [ADR 0163](adr/0163-a-chunk-variant-is-judged-by-the-reference-it-names.md) —
  a chunk table is judged by the reference it names: an allele outside `ACGTN`,
  or a `ref` the reference does not spell at that position, is refused with the
  row number, and the MAF join key is folded like any other base
- [ADR 0164](adr/0164-a-claim-about-the-build-is-measured.md) —
  the base-R behaviour list in `AGENTS.md` is a roster: each quoted claim is
  re-measured by `dev/check-idioms.R`, and five of the five members were wrong
  as written when re-measured
- [ADR 0165](adr/0165-a-helper-no-body-names-is-removed-or-registered.md) —
  a top-level helper no body names is removed or registered in `dev/dead.yml`
  with a reason; the first scan found two copies of a rule (`two_pass()`,
  `failure_columns()`) and three helpers a test or a reader keeps alive
- [ADR 0166](adr/0166-an-engine-availability-question-has-one-answer.md) —
  an engine availability flag is computed by one probe and read, never
  restated: `blast_available()` feeds the registry and both branches of
  `specificity_backend()`, and the regression test asserts identity, not value
- [ADR 0167](adr/0167-an-index-of-records-is-checked-in-both-directions.md) —
  `dev/check-docs.R` checks the ADR index in both directions: a row names one
  record and a record has one row, so a record committed without its row is red
  in the same commit
- [ADR 0168](adr/0168-a-log-the-days-numbers-come-from-is-read-whole-or-refused.md) —
  the self-repair log is read whole or refused: `dev/metrics.R --check` names a
  row it cannot split by line and cell count, so the day's blockers/hour, MTTR
  and auto-resolved share are computed from every row, not the readable ones
- [ADR 0169](adr/0169-a-dated-report-counts-the-log-as-of-its-own-day.md) —
  a dated report counts the log as of its own day: `repair_stats(up_to = date)`
  stops at the report's date, and `--check` re-renders the committed report and
  refuses it byte for byte when its own JSONL no longer says the same
- [ADR 0170](adr/0170-a-writer-with-no-records-writes-no-record.md) —
  a writer with no records writes no record: `write_variants_vcf()` emits only
  its three header lines for a zero-row table, because `paste()` over a
  zero-length column otherwise wrote one blank record its own reader refused
- [ADR 0171](adr/0171-a-gate-that-matches-a-spelling-matches-its-whitespace.md) —
  a gate that matches a spelling matches its whitespace: the empty-schema gate
  matches `tibble::tibble(\s*)` with `perl = TRUE`, so a spaced or line-split
  0 × 0 answer is the same answer, and its self-test now probes all three
  spellings a formatter can write
- [ADR 0172](adr/0172-a-comment-is-not-a-call-site.md) —
  a comment is not a call site: the dead-code gate drops comments before it
  counts mentions (keeping `#` inside a string literal), so prose cannot pass
  for a caller; the five helpers only their tests read are registered with a
  reason, and the ZV224 premise about `two_pass_schemes()` is named as prose
- [ADR 0173](adr/0173-an-identical-body-is-a-declared-pair.md) —
  an identical body is a declared pair, not a rule written twice: the dependency
  audit's identical-body class was printed by a script no gate ran; `--strict`
  now fails on a group `dev/deps-duplicates.yml` does not declare and on a stale
  declaration, and step 2b3i runs it, so the four measured dispatch/registry
  pairs are stated with their reason
- [ADR 0174](adr/0174-a-check-script-is-run-by-the-gate.md) —
  a file named `check-` is run by the gate, or it is not a check: all 18
  `dev/check-*.R` scripts were reached and nothing enforced it, so step 2b3j
  reads `dev/check.R` itself and fails on a check script named only in a
  comment or not at all; the twelve unreferenced `dev/` benches and
  measurements are out of scope by name. The step also compares the two maps of
  its own steps the file carries — the head and the banners — after the head was
  found listing `2e` twice and never naming `2b2`, `2c` or `2d`
- [ADR 0175](adr/0175-an-unspecified-base-has-no-dg.md) —
  an unspecified base has no dG: `oligo_dg()` accepted `N` and UNAFold printed
  a number for it, ~0 for all-`N` — the best fold any sequence can have — so a
  degenerate primer passed every dimer/hairpin gate, while `primer_tm()`
  refused the alphabet and the internal dG engine already answered `NA`; the
  adapter now answers `NA` too (one session warning), with the measured
  per-base table in the ADR
- [ADR 0176](adr/0176-a-crate-states-the-target-it-designed.md) —
  a crate states the target it designed: the soybean window fixture recorded
  its first base one past its true assembly coordinate and the crate never
  applied the offset, so an assembly-coordinate dossier designed one base away
  from the allele and the pair scan found no product; the offset is recorded
  and applied in both directions, discrimination travels with the policy's own
  band, a failed lead is replaced by a dossier candidate at `r2 >= 0.8`, and
  the crate writes and validates `claims.tsv` (requested vs designed target,
  `target_source`, linkage)
- [ADR 0177](adr/0177-a-base-set-predicate-is-read-as-a-call.md) —
  a base-set predicate is read as a call, not as one spelling of it: the case
  gate required the substring `ACGT` in a regex class, exactly two arguments in
  `match()`, and the set on the right of `%in%`, so `[ATGC]`,
  `match(x, BASES, nomatch = 0L)` and `c("A","C","G","T") %in% x` were
  invisible, while `ignore.case = TRUE` and `fixed = T` were read as the
  opposite of what they say; four axes fixed, the self-test names both
  spellings, and the live scan stays at 18 functions / 19 predicates
- [ADR 0178](adr/0178-a-position-is-whole-before-every-cast.md) —
  a position is whole before every cast, not only the one spelled
  `as.integer()`: the cast gate named `as.integer()` alone, so `trunc(x$pos)`,
  `floor(x$start)`, `ceiling(x$end)` and `round(x$pos)` slipped through
  unguarded; the gate now treats all five heads as a cast when the argument is
  a position value (a mention inside arithmetic is still not a cast, so
  `round(bp / 1e6 * n)` stays quiet), and the self-test names each spelling
- [ADR 0179](adr/0179-a-writer-that-grows-a-reports-data-rerenders-the-report.md) —
  a writer that grows a report's data rerenders the report: `dev/repair.R`
  appended the journal row and the timed metric row but left
  `dev/runlogs/metrics-<date>.md` at the previous shift's numbers, so
  `metrics.R --check` (which compares the committed report with a render of the
  data) went red on a repair that was logged correctly; the same run now
  rerenders the report after the append and fails if a comparable cell is above
  its baseline
- [ADR 0180](adr/0180-a-flag-is-read-as-a-value-not-as-the-text-true.md) —
  a flag is read as a value, not as the text `TRUE`: the missing-value gate
  compared the deparsed `na.rm` argument with `"TRUE"`, so `sum(x, na.rm = T)`
  and `mean(x, na.rm = 1)` dropped a missing value unseen; `flag_true()` reads
  the three spellings R reads as true and rejects the string `"TRUE"`, and the
  self-test names each one
- [ADR 0181](adr/0181-a-bind-of-nothing-is-the-other-spelling-of-a-0x0-answer.md) —
  a bind of nothing is the other spelling of a 0x0 answer: `list_rbind()` of an
  empty or all-`NULL` list is a table, not `NULL`, so `artefact_checks()` wrote
  a headerless `checks.csv` the manifest named, `pcr_products_from_hits()` lost
  its 14 product columns, and `haplotype_variants()` answered a linked table
  with no `target` column; the empty-schema gate reads the bind spelling and
  `nrow()`, not `is.null()`, is the fallback
- [ADR 0182](adr/0182-a-gate-that-counts-the-days-blockers-asks-for-the-days-row.md) —
  a gate that counts the day's blockers asks for the day's row: a fix committed
  by hand skips `dev/repair.R`, so `blockers/hour` and MTTR counted a log
  without that blocker; step `2b3k` requires a journal row dated the newest
  `fix(`/`docs(roadmap` commit's own UTC day, and the dated set comes from
  `repair_stats()$days`
- [ADR 0183](adr/0183-a-gate-that-cites-a-test-reads-every-spelling-of-the-name.md) —
  a gate that cites a test reads every spelling of the name: `zw1_citation_exists()`
  matched only `test_that("name"`, so a header with a space after the parenthesis,
  a `testthat::` qualifier, single quotes, a wrapped line or an escaped quote
  answered "does not exist"; `zw1_test_names()` reads the whole file in every
  spelling and the suite asserts the six names
- [ADR 0184](adr/0184-a-journal-hour-names-its-offset-or-it-is-not-an-instant.md) —
  a journal hour names its offset, or it is not an instant: every row was a bare
  `YYYY-MM-DD HH:MM` while the file held two clocks (+180 to -0.8 minutes from
  the commits the rows name), and nothing parsed the hour; the reader instants
  only `...Z`, `dev/repair.R` writes `...Z`, the header stops claiming UTC, and
  the row naming the newest shift is checked against that commit's `%ct`
- [ADR 0185](adr/0185-a-name-filter-refuses-a-name-it-does-not-know.md) —
  a name filter refuses a name it does not know: `marker_example(type)` filtered
  with `%in%`, so `"snp"`, `"SNPp"`, `NA`, `character(0)` and `1` answered a
  tibble 0x10 indistinguishable from a real empty answer, and the lower-case
  spelling was the one `vignettes/reading-results.Rmd` taught; the guard reads
  the table's own `type` column, refuses an unknown, `NA`, empty or non-character
  name with the list of types, and the vignette spells `"SNP"`
- [ADR 0186](adr/0186-a-legend-colour-that-means-failure-is-the-failure-colour.md) —
  a legend colour that means failure is the failure colour: `decision_palette()`
  drew the failing edge in `#B45409` and the relaxed edge in `#B45309` (RGB
  distance 1 of 765), so the legend's two opposite entries looked the same and
  only the dash told them apart, while the `violated` border was red; the failing
  edge is now `#B91C1C`, the failure colour, and three assertions read the
  palette (hex form, fail equals violated, no two edge swatches share a value)
- [ADR 0187](adr/0187-a-style-palette-owns-every-colour-the-figure-prints.md) —
  a style palette owns every colour the figure prints: `decision_style(palette =)`
  printed seven literals no palette key owned (band border, unknown-kind fill,
  subtitle, caption, legend swatch stroke, "hard gate" stroke, `pal_colour()`
  fallback) and `svg_legend()` printed the legend's label ink, so a sentinel
  palette still left `#78716C`, `#1C1917` and `#44403C` in the drawing; keys
  `muted` and `rule` were added, every other site reads an existing key with the
  same value, and a sentinel render asserts no default colour survives
- [ADR 0188](adr/0188-an-unknown-scheme-id-is-a-typo-not-a-design-failure.md) —
  an unknown scheme id is a typo, not a design failure: `marker_design_at()` read
  `scheme_designer()`'s `NULL` as "this chemistry has no locus designer", so
  `design_markers(scheme = "bogus"/"HRM"/""/NA/vector)` answered `ok = FALSE` for
  every locus (a verdict about the locus) and the summary drops the message;
  the `NULL` branch now asks `marker_scheme()`, `check_scheme_id()` holds the
  one-scalar shape rule for both the validator and the seam, and the batch judges
  `design` before the loop, while `"primer"` keeps its documented `NULL`
- [ADR 0189](adr/0189-an-unknown-exclusion-is-a-typo-too.md) — an unknown
  exclusion is a typo too: `marker_tech(exclude = "hrh")` dropped nothing and
  said nothing, because `plan_schemes()` judges only what survives the
  `setdiff()`, while `costs` and `priors` in the same call already name unknown
  ids; `marker_tech()` now judges `schemes` and `exclude` against
  `marker_schemes()$scheme` before the layer is built
- [ADR 0190](adr/0190-a-template-carries-code-the-gates-cannot-see.md) — a
  template carries code the gates cannot see: `glue`/`cli` evaluate the R inside
  `{...}`, and to the syntax tree every gate reads, that R is a string constant,
  so a planted `as.integer(x$pos)`, `na.rm = TRUE` and base-set predicate inside
  templates left `check-casts`, `check-missing` and `check-case` all answering
  `ok`; `dev/template-code.R` parses the braced spans of a template head's
  string arguments, `check-casts` judges them with the code beside them, and the
  24 `codetools` "assigned but may not be used" findings are the same blindness,
  and `dev/check-unused.R` (ZV252) turns that tool into a gate: it subtracts the
  names a body reads in its templates and requires a `dev/unused.yml` row for
  anything left

- [ADR 0191](adr/0191-a-ledger-entry-must-still-be-about-something.md) — a
  ledger entry must still be about something: `check-handrolled.R` judged only
  the hit side, so a `justified` row naming a deleted function, or one that no
  longer matched any heuristic, left the gate answering `ok` — and the
  `supersedes` edge it feeds claimed a replacement that replaced nothing;
  `justified`/`todo` rows must name a function in `R/`, a `justified` row must
  still match a heuristic, a `replaced` row must name its replacement, and the
  scanner runs a synthetic self-test (ZV253)
- [ADR 0192](adr/0192-a-write-is-a-call-with-a-destination.md) — a write is a
  call with a destination: `check-writers.R` named writers by verb only, so a
  docx draft written through `print(doc, target = path)` had no ledger entry; a
  call is now a writer when its head is a roster primitive or when it carries
  the destination argument that head is written with (ZV255)
- [ADR 0193](adr/0193-a-default-argument-is-a-draw-site.md) — a default argument
  is a draw site: `check-rng.R` scanned the body only, while
  `function(n = sample.int(10L, 1L))` draws in the caller's stream on every
  call; the gate now reads the whole definition, and the self-test names a
  default draw and a default wrapped in `with_seed()` (ZV257)
- [ADR 0194](adr/0194-a-default-argument-is-code-the-gates-read.md) — a default
  argument is code the gates read: `check-casts`, `check-missing` and
  `check-case` read the body only, so a cast, an NA drop or a base predicate in
  a default ran unread; a unit is now the whole definition, `unit_code()` reads
  a default before the body, and a body guard cannot cover one; the writer gate
  reads the same code (ZV258, ZV259)
- [ADR 0195](adr/0195-a-bare-tibble-is-a-call-not-the-text-of-a-comment.md) — a
  bare tibble is a call, not the text of a comment: `check-empty-schema.R`
  grepped block text for `tibble::tibble()`, so a body comment and a message
  naming the 0x0 answer demanded a ledger row while a default argument with the
  same answer was unread; the gate now parses the block and walks the tree
  (ZV260)
- [ADR 0196](adr/0196-an-engine-the-path-still-finds-is-not-hidden.md) — an
  engine the `PATH` still finds is not hidden: the no-engine example gate hid
  `oligoarrayaux_paths()` while the dG helper falls back to `Sys.which()`, so
  with `.tools/bin` on `PATH` a probe example reached the engine and passed;
  the gate now takes that directory off `PATH`, fails on the
  `OligoArrayAux` warning and clears the once-per-session hint per example
  (ZV261, ZV262)
- [ADR 0197](adr/0197-a-gate-that-reads-a-registry-parses-its-directives.md) — a
  gate that reads a registry parses its directives, not their spelling: seven
  dev gates matched `NAMESPACE` lines with their own regexes, so `export (bar)`
  was missed and a wrapped directive became `export(`; one
  `dev/namespace-read.R` now parses the file for all of them, and
  `check-user-api.R` self-tests every spelling (ZV263)
- [ADR 0198](adr/0198-a-journal-day-is-the-utc-day-of-its-instant.md) — a
  journal day is the UTC day of the instant it names: the shift gate read the
  commit day with `--date=format-local`, and `repair.R` filed its metric under
  `Sys.Date()`, so on a host east of UTC a correct journal reddened and a 22:40Z
  repair landed in tomorrow's file; all three readers now derive the day from
  the UTC instant, and the gate measures that under UTC+14 (ZV266)
- [ADR 0199](adr/0199-a-green-gate-names-the-artifact-it-read.md) — a green gate
  names the artifact it read, not the day it looked at: the shift gate read the
  newest sixty commits and printed `ok newest shift NA` when the newest shift
  was older than that, and accepted any row dated the commit's day rather than a
  row naming the commit; it now reads the whole history and needs the row that
  names the shift (ZV267, ZV268)
- [ADR 0200](adr/0200-a-gate-that-judges-a-unit-uses-the-shared-registry.md) — a
  gate that judges a unit uses the shared registry, not its own copy: the
  formals gate kept a private `collect_units()` that filed
  `"+.marker_plan" <- function` as `<anonymous>` after the shared reader had
  learned the quoted spelling, so a future unread formal there would be a key
  no ledger entry could name; the gate now sources `dev/template-code.R` and
  keeps its top-level scope by filtering the shared `parent/child` names (ZV269)
- [ADR 0201](adr/0201-a-tolerated-exception-is-a-roster.md) — a tolerated
  exception is a roster and is checked in both directions: the example gate read
  its `tolerated` names only when an example reached the engine, so a name whose
  example was fixed, renamed or removed stayed green and the closing count could
  not fall; a stale name now fails by name, and the test is a pure function with
  a self-test (ZV270)

- [ADR 0202](adr/0202-an-unevaluated-check-is-not-a-failure.md) — a check that
  was not evaluated is not a failure: `marker_risk()` read the stored `pass`
  column, where the constructor writes `FALSE` for unknown, so a partial or
  legacy evaluation named unevaluated criteria as failed and answered `high`
  while `evaluation_verdict()` said `unknown`; it now reads the shared row
  status, reports `unknown` separately, and answers `unknown` when nothing
  failed but something was not tested (ZV271)

- [ADR 0203](adr/0203-a-lower-case-pattern-is-looked-up-in-its-own-case.md) — a
  pattern is looked up in the case it was written in: `mismatch_profile()` keyed
  the pattern against the upper-case IUPAC table, so a lower-case pattern became
  all-`NA` and every near hit scored as a perfect one on the plus strand while
  the minus strand folded it; the lookup now folds case, the caller's spelling is
  unchanged (ZV272)

- [ADR 0204](adr/0204-a-gate-that-read-none-of-its-subject-is-not-green.md) — a
  gate that read none of its subject is not green: every rule in
  `zw1_ledger_violations()` is a statement about the registered ids, so an empty
  registry satisfied all of them and `dev/check-criteria.R` exited 0 with "0
  registered"; an empty registry is now named, and the gate self-tests its three
  rules against synthetic ledgers (ZV273)

- [ADR 0205](adr/0205-a-summary-of-an-evaluation-reads-the-row-status.md) — a
  summary of an evaluation reads the row status, not the `pass` column: the
  constructor stores an unevaluated row as `pass = FALSE`, so
  `design_kasp_markers()` counted it as a failure and `plot_checks()` drew a
  legacy `NA` row red, while `marker_print_duplex()` printed `ok` for an
  unevaluated gate; all three now resolve rows through
  `evaluation_row_status()`, and the batch row gains `n_unknown` and the verdict
  value `unknown` (ZV274)

- [ADR 0206](adr/0206-a-warning-names-a-failure-not-an-unevaluated-check.md) — a
  warning names a failure, not an unevaluated check: the constructor stores an
  `unknown` row as `pass = FALSE`, so `assemble_kasp_assay()` warned that the
  chosen assay fails the in-silico PCR and off-target screens when neither was
  measured, and `design_search_frames()` listed the row under `failing:` or
  said `ready to order` despite it; both now resolve the row status, warn/name
  only real failures and report `not evaluated:` separately (ZV275)

- [ADR 0207](adr/0207-an-explanation-reads-the-row-status.md) — an explanation
  reads the row status, and names a column it did not get: `marker_explain()` is
  exported and accepts a check table, but read `chk$status` directly, so a legacy
  `pass`-only table gave `character(0)` and the row subscript threw
  `Can't subset rows with keep`, after warning about an uninitialised column; a
  table without `detail` also warned once per row. The view now resolves the
  status through `evaluation_row_status()` and declares `observed`, `limit` and
  `detail` as `NA` when absent (ZV276)

- [ADR 0208](adr/0208-a-shift-is-named-by-its-verb-not-by-its-scope.md) — a
  shift is named by its verb, not by its scope: `dev/check-repair-row.R` read a
  shift subject as a prefix `fix(` or `docs(roadmap`, so 17 commits spelling a
  fix as a bare `fix:` were never asked for a journal row and 7
  `docs(roadmap,news):` commits passed by luck. The rule now accepts an optional
  scope and breaking marker, and the gate's self-test names every spelling and
  every non-shift (`fixup!`, `fixture(`) (ZV277)

- [ADR 0209](adr/0209-a-journal-cell-names-a-commit-whatever-markdown-wraps-it.md)
  — a journal cell names a commit, whatever markdown wraps it: the gate compared
  the raw cell to a SHA, and 49 rows write the id as a code span (`` `abc1234` ``),
  so their shift was reported unlogged; `log_commit()` in `dev/metrics.R` strips
  backticks and angle brackets once for both the gate and the published metric
  (ZV278)

- [ADR 0210](adr/0210-a-commit-is-named-by-an-abbreviation-of-its-id.md) — a
  commit is named by an abbreviation of its id: the gate compared the journal
  cell with `git log %h` exactly, but 129 of 199 rows write seven hex digits
  while `%h` grows to eight here, so a row that named its commit was refused
  with "no log row names it"; `names_commit()` accepts a prefix of at least
  seven characters and the self-test refuses a five-digit cell (ZV279)

- [ADR 0211](adr/0211-a-character-default-names-an-argument-only-where-an-accessor-reads-it.md) —
  a character default names an argument only where an accessor reads it: the
  MCP parity gate added every `is.character` default to the read set, so a
  literal `kind = "primer"` would be demanded in the schema, and it read a
  helper's body only, so an accessor in a default was invisible; the gate now
  reads units through `dev/template-code.R` and keeps a default only when its
  formal is an accessor key (ZV280)

- [ADR 0212](adr/0212-the-hand-roll-ledger-reads-the-shared-unit-names.md) — the
  hand-roll ledger reads the shared unit names: its private reader required a
  bare symbol, so a quoted binding's hand-roll never reached the ledger and a
  correct `justified` row on it was called absent; the reader is now
  `r_definitions()` with the gate's top-level scope filter (ZV281)

- [ADR 0213](adr/0213-a-constant-set-is-named-by-the-name-the-assignment-binds.md) —
  a constant set is named by the name the assignment binds: both readers in
  `dev/check-case.R` required a bare symbol, so `"BASES" <- c("A","C","G","T")`
  never entered the map and `x %in% BASES` went unjudged; `bound_name()` reads
  a quoted and a bare binding alike (ZV282)

- [ADR 0214](adr/0214-a-gate-that-judges-a-unit-reads-the-shared-registry.md) —
  a gate that judges a unit reads the shared registry: `dev/check-empty-schema.R`
  found its subject with a private line regex, so `"quoted" <- function`, a
  definition split after `<-` and `name = function` were invisible and could
  answer a 0x0 table with the gate green; the gate now judges
  `r_definitions()` from `dev/template-code.R` and the self-test plants each
  spelling (ZV283)

- [ADR 0215](adr/0215-a-dead-code-ledger-reads-definitions-from-the-registry.md) —
  a dead-code ledger reads definitions from the registry, callers from text:
  `dev/check-dead.R` found its definitions with the same private line regex, so
  a quoted, split or `=` binding never became a unit and the gate under-reported
  dead helpers; the roster now comes from `r_definitions()`, while callers stay
  a textual count, and `mentions()` escapes the whole name a quoted operator
  binding may carry (ZV284)

- [ADR 0216](adr/0216-a-declared-roster-of-reductions-is-judged-in-both-directions.md) —
  a declared roster of reductions is judged in both directions:
  `dev/check-missing.R` judged only the call heads in `reduce_primitive`, so a
  `range(x, na.rm = TRUE)` in `R/` dropped a missing value invisibly; the walk
  now reports a head outside the roster as a finding of its own, `rlang::exec()`
  stays the one written exemption, and the pass line states the outside count
  (ZV285)

- [ADR 0217](adr/0217-a-gate-that-cannot-read-its-subject-fails.md) —
  a gate that cannot read its subject fails; it does not skip: ten ledger gates
  exited 0 when `yaml` was missing, so the gate was green while judging no
  ledger; each now stops with the reason, and the gate-script ledger refuses a
  script that still carries a skip message (ZV286)

- [ADR 0218](adr/0218-a-negative-control-runs-on-a-copy.md) —
  a negative control runs on a copy, and the fix is read back from `HEAD`: the
  probe that proved the ZV286 skip guard was reverted with
  `git checkout dev/check-rng.R`, which also reverted that file's own repair, so
  the commit named nine gates and the tenth still skipped; the new ledger step
  caught it on the next run (ZV287)
- [ADR 0219](adr/0219-a-writer-roster-names-the-whole-family-and-judges-outsiders.md) —
  a writer roster names the whole family, and a writer outside it is a finding:
  `write_primitive` named three of the eight readr writers, so the live
  `readr::write_tsv()` in `R/marker_locus_crate.R` was invisible; the gate now
  also reports a writer-shaped head that is neither on the roster nor defined in
  `R/` (ZV288)
- [ADR 0220](adr/0220-marker-crate-contract.md) — the marker crate: a GWAS
  locus table and a dossier become one reproducible RO-Crate; `marker_crate()`
  selects one candidate per locus, designs the panel and records the run,
  selection and specificity scan.
- [ADR 0221](adr/0221-genome-fetch-and-targeted-phasing.md) — a genome is
  fetched by registry entry with a sha256 check, and phasing runs on a targeted
  local slice instead of the whole genome.
- [ADR 0222](adr/0222-a-degenerate-oligo-melts-at-the-mean-of-its-members.md) —
  a degenerate oligo melts at the mean of its members: `primer_tm()` reads the
  IUPAC codes through `Biostrings::IUPAC_CODE_MAP` and averages the concrete
  molecules a physical primer mixture contains, so a multi-allelic ALT primer
  has a Tm; ADR 0128 keeps refusing digits, RNA and `NA`
- [ADR 0223](adr/0223-the-as-stage-gates-its-own-primers-self-complementarity.md) —
  the AS stage gates its own primer's self-complementarity: a hard
  `gate_as_selfcomp` reads `duplex_selfcomp()` on both candidate primers at
  `DUPLEX_MAX_SELFCOMP` (5 bp), so the designer cannot return an AS primer its
  own joint-pool check rejects
- [ADR 0224](adr/0224-trap-layers-in-the-plan-grammar.md) — homolog traps are
  two layers of the plan grammar: `marker_traps()` and `marker_trap_policy()`
  join `marker_plan() +`, the old `design_kasp_markers(traps =)` call is a
  wrapper, and a default plan is unchanged
- [ADR 0225](adr/0225-public-api-is-the-plan-grammar.md) — the public API is
  the plan grammar: `user_facing = TRUE` is the boundary, registry designers
  and orchestrators become internal, and every public export has at most eight
  arguments
- [ADR 0226](adr/0226-target-scoped-traps-and-linkage.md) — traps are
  target-scoped, and the linkage fallback checks the linked target's own traps
- [ADR 0227](adr/0227-rpa-anchor-score-stays-read-only.md) — the RPA anchor
  score stays a separate read-only output; the weights rank, they do not gate
- [ADR 0228](adr/0228-discrimination-is-a-contrast-over-an-avoid-set.md) — discrimination is a contrast over an avoid set: the objective scores the target ALT against an off set (REF, other alleles, homologs), so a 3'-model score cannot read 1.0 while the arms amplify every allele.
- [ADR 0229](adr/0229-design-system.md) — a marker system is one entry over
  alleles, chemistries, context and traps: a per-allele plan is reconciled into
  one system, `marker_tech(task=)` narrows the ladder, and `design_system` is
  the MCP shape (proposed).
- [ADR 0230](adr/0230-a-system-searches-every-declared-range.md) — a system
- [ADR 0231](adr/0231-literature-cases-are-a-validation-contour.md) — a published marker is a case: genome, region, alleles and the paper's claim are re-run as an object with two independent verdicts.
- [2026-12-13 evidence conversion](plans/2026-12-13-evidence-conversion.md) — 226 ledger test rows: keep only checks that call package code; delete paper arithmetic, convert the rest to golden assays, parameter provenance, cases and tolerance tests.
- [2026-12-13 A-F rebuild plan](plans/2026-12-13-af-rebuild.md) — primer value, plan gates, one genome screen, per-chemistry predicates, deletion (no shims), evidence and release readiness.
- [ADR 0232](adr/0232-primer-is-a-value-gates-are-the-plan.md) — a primer is a value, gates live in the plan ordered by cost, and the genome screen runs once per system.
- [ADR 0233](adr/0233-delete-instead-of-deprecate.md) — a symbol replaced by the grammar is deleted in the same commit; a no-ghost gate proves no shim survived.
  searches every declared range and every chromosome it names: one row is one
  site, a region is a set of intervals, `ref == alt` rows are not targets, and
  an empty region is a named refusal.
- [ADR 0234](adr/0234-every-chemistry-reads-the-layer.md) — every chemistry
  reads the avoid set, the traps and the haplotypes through its own readout
  (`scheme_avoid_mode()`), so a single-scheme plan is screened, never refused.
- [ADR 0235](adr/0235-a-range-read-answers-the-whole-genome.md) — a range read
- [ADR 0236](adr/0236-eleven-layers-one-direction.md) — eleven layers with one-way flow; traps/avoid are adverse-set builders, linkage and informativeness are selection inputs, and an input with no reader is a gate failure.
  answers the whole genome the same way at 1, 5 and 50 Mb: the off-target hits
  and in-silico PCR products are compared byte for byte.
- [ADR 0237](adr/0237-sequence-features-constraints-palette.md) — sequence features are classes, cover/exclude/separate is the grammar, the lab enzyme palette is an input layer, and a positive constraint is refused at routing rather than filtered after the design.
- [ADR 0238](adr/0238-worked-examples-marker-figures-real-arabidopsis-data.md) — worked examples and vignette marker figures use real cached Arabidopsis TAIR10 data (gene models/exons, variant alleles, real-allele haplotypes, TAIR10 trap loci, full chromosome ideogram), one shared plot row order, and semantic tests rather than hash-only approval.
- [ADR 0239](adr/0239-layered-kasp-3prime-mismatch-evidence.md) — the single AS 3' mismatch row keeps Kwok's qualitative class where published and adds physical primer/template context plus a DECIPHER Taq-aware 12-pair model (all pairs incl. C:A/G:T; model-only stays advisory), with Ayyadevara 2000 pending and whole-assay empirical context.
- [Layer-screen memory, 2026-12-14](metrics/layer-screen-mem-2026-12-14.md) — one profiled wheat run: memory fields, design_screens, matrices and the two follow-ups.
