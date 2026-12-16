# Plan — Arabidopsis worked examples (20 genes, cache-only), 2026-12-15

- Status: tracking document. Phase A (MCP tools and vignette documentation) and
  Phases B/C below are complete.
- Scope: runnable examples over real Arabidopsis thaliana TAIR10 / 1001
  Genomes variation from the per-user cache, using the shared plan grammar,
  `design_system()`, readout/adverse layers and generic plotting.
- Non-goals: no network fetch, no committed sequence/cache payload, no
  per-chemistry workarounds, no fabricated variant windows.

## Goal

Demonstrate the package on 20 named Arabidopsis genes and the scenario matrix
below, exercising the same public entry points (`marker_plan()`,
`marker_targets()`, `marker_context()`, `marker_tech()`, `marker_traps()`,
`marker_trap_policy()`, `marker_solve()`, `design_system()`) that users run.
Every scenario executes against cached data and records its verdict or cause
honestly. Compact results go to the ignored path `dev/out/ath-examples/`.

## Cache contract

`ensembl_gene()` reads `arabidopsis_thaliana_<GENE>.json` and
`ensembl_variants()` reads `arabidopsis_thaliana_var_<chrom>:<start>-<end>.json`
from `marker_cache_dir()` (`/root/.cache/R/tidymarkers` on the server). The
TAIR10 genome is `Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz`. The cache is
warm for all 20 gene records and their gene +/- 2000 bp variant windows, plus
the region windows `Chr4:230000-300000`, `Chr5:3150000-3220000`,
`Chr4:1500000-1560000`, and `Chr4:1250000-1290000` (and the existing cached
windows used by the test suite). The server has no Ensembl network egress:
loaders must use the cached arguments and fail clearly if a needed cache file is
missing. Later proper fixtures will replace cache-only examples; until then no
cache data or generated RDS/PNG is committed.

`ensembl_variants()` returns `id`, `chrom`, `pos`, `ref_genome` (an allele
vector: reference first, then one or more ALT strings), and `consequence`. The
example loader normalises this into a clean table with `ref`, `alt`, optional
`alt2`/`alts`, variant class (`snp`, `mnp`, `insertion`, `deletion`), and
consequence metadata. No haplotype/frequency table is present in the cached
1001 Genomes JSON; allele frequencies are unavailable, so frequency handling is
shown only where a real cached field supplies one (and otherwise reported as
unavailable, not invented).

## 20-gene table

| Gene | Symbol | Chrom | Start | End | Strand | Cached window | Status |
| --- | --- | --- | ---: | ---: | ---: | --- | --- |
| AT1G13440 | GAPC2 | Chr1 | 4608077 | 4610878 | -1 | 4606077-4612878 | pass (KASP, 4606549 T>C) |
| AT1G50010 | TUA2 | Chr1 | 18517586 | 18520000 | +1 | 18515586-18522000 | pass (KASP, 18515588 G>A) |
| AT3G10390 | FLD | Chr3 | 3229060 | 3232531 | +1 | 3227060-3234531 | pass (KASP, 3227083 C>A) |
| AT3G18780 | ACT2 | Chr3 | 6474710 | 6477204 | -1 | 6472710-6479204 | pass (KASP, 6475771 C>T) |
| AT4G00650 | FRI | Chr4 | 268901 | 271503 | -1 | 266901-273503 | pass (KASP, 266920 C>T) |
| AT4G05320 | UBQ10 | Chr4 | 2717977 | 2720308 | +1 | 2715977-2722308 | pass (KASP, 2715995 G>T) |
| AT5G10140 | FLC | Chr5 | 3173382 | 3179448 | -1 | 3171382-3181448 | pass (KASP, 3171565 T>G) |
| AT5G60390 | EF-Tu | Chr5 | 24288596 | 24291020 | +1 | 24286596-24293020 | pass (KASP, 24286636 G>T) |
| AT1G69120 | AP1 | Chr1 | 25982294 | 25986349 | +1 | 25980294-25988349 | pass (KASP, 25980389 G>C) |
| AT4G18960 | AG | Chr4 | 10382856 | 10388539 | +1 | 10380856-10390539 | pass (KASP, 10383929 T>C) |
| AT2G17950 | WUS | Chr2 | 7808871 | 7810811 | +1 | 7806871-7812811 | pass (KASP, 7809160 G>C) |
| AT1G65480 | FT | Chr1 | 24331373 | 24333999 | +1 | 24329373-24335999 | pass (KASP, 24331404 G>A) |
| AT4G20370 | TSF | Chr4 | 11000771 | 11003010 | +1 | 10998771-11005010 | pass (KASP, 11001034 C>T) |
| AT2G45660 | SOC1 (AGL20) | Chr2 | 18807505 | 18811125 | +1 | 18805505-18813125 | pass (KASP, 18805542 G>T) |
| AT2G18790 | PHYB | Chr2 | 8139756 | 8144461 | +1 | 8137756-8146461 | pass (KASP, 8137756 C>G) |
| AT1G04400 | CRY2 | Chr1 | 1185512 | 1188696 | +1 | 1183512-1190696 | pass (KASP, 1183577 G>A) |
| AT1G22770 | GI | Chr1 | 8061751 | 8067790 | +1 | 8059751-8069790 | pass (KASP, 8062401 G>A) |
| AT4G08150 | KNAT1 | Chr4 | 5147699 | 5151159 | +1 | 5145699-5153159 | pass (KASP, 5148008 A>G) |
| AT1G01040 | DCL1 | Chr1 | 23121 | 31227 | +1 | 21121-33227 | pass (KASP, 23542 A>G) |
| AT5G15800 | SEP1 | Chr5 | 5151334 | 5154253 | +1 | 5149334-5156253 | pass (KASP, 5149824 G>C) |

The multi-chemistry scenario uses FLC, DCL1 and FRI (the three longest genes in
this table are DCL1 8107 bp, FLC 6067 bp and GI 6040 bp); every gene has at
least one cached SNP/indel target.

## Scenario matrix

- [x] **B2 — runnable example loader/script.** `dev/ath-examples.R` loads the
  20 cached genes/windows, builds the clean variant table and reusable scenario
  functions, fails clearly on a missing cache file, writes compact results to
  `dev/out/ath-examples/`, and is exercised by cache-gated tests.
- [x] **C1 — multiallelic with many haplotypes.** `dev/ath-examples.R c1`
  executes `marker_solve()` on cached `AT1G13440:4606832 A>G` with `alt2=T`
  and a constructed haplotype table (4 haplotypes, 8 rows, 4 groups, 2 linked
  ALT haplotypes, 3 linked positions); phasing is constructed from real cached
  alleles and `freq = NA` (unmeasured), never invented.
- [x] **C2 — homologs in genome / traps.** `dev/ath-examples.R c2` searches
  TAIR10 for exact cross-locus 18-mer seeds from the cached ACT2 target window
  (`Chr3:6476210` `TACATGTTCACCACAACA`, `Chr3:6476510` `GTGCTCAGTGGTGGAACC`;
  both strands, self interval `Chr3:6472710-6479204` excluded). Three real
  cross-locus hits become 201 bp TAIR10 trap windows (`marker_traps()`):
  H1 `Chr1:18217204-18217404`, H2 `Chr2:15780794-15780994`, H3
  `Chr3:3859180-3859380`. Each window starts 100 bp before the 18-mer seed
  start (`[seed_pos - 100, seed_pos + 100]`, 201 bp; anchored on the seed
  start, not the seed midpoint), and the trap table carries a `method`
  attribute naming the exact 18-mer `Biostrings::matchPattern(fixed = TRUE)`
  scan; the package's shared trap-provenance strings remain unchanged so the
  wheat golden RDS stays identical. `marker_trap_policy()`
  `reject`/`penalise`/`report` and target-scoped trap sets are exercised via
  `marker_solve()` and `design_system(traps=, policy=)`; limits: exact 18-mer
  seeds miss divergent paralogs, the trap window is only 101 bp downstream of
  the seed start, and only H1 triggers at 1 mismatch.
- [x] **C3 — indels.** `dev/ath-examples.R c3` anchors cached Ensembl gap
  records to TAIR10 bases (`REF = anchor + deleted span`, `ALT = anchor` for a
  deletion; `REF = anchor`, `ALT = anchor + inserted bases` for an insertion),
  verifies REF against the genome, and designs one cached insertion and one
  cached deletion through the plan grammar (`kasp`, then `indel_size`).
- [x] **C4 — dense SNPs / linked variants.** `dev/ath-examples.R c4` selects
  the densest cached SNP window (`AT4G20370`, 922 real SNPs), builds the full
  real variant table with consequences and `pop_freq = NA` (unavailable),
  constructs shared linked haplotypes from real cached alleles, records depth
  as unavailable (`NULL`; cache has no depth track; no synthetic depth table)
  and uses a cached avoid row, then runs KASP: linked positions
  `11000831;11001007;11001011`, 2 baked, 1 skipped (`11000831`, outside the
  150 bp template), verdict `pass`.
- [x] **C5 — whole locus as a region.** `dev/ath-examples.R c5` loads the exact
  cached 70 kb windows `Chr4:230000-300000` and `Chr5:3150000-3220000`:
  6874/4949 cached rows, 6219/4364 eligible ACGT targets via `region_targets()`
  over both intervals; gap rows (`-` allele) are excluded from the ACGT target
  count. It selects two real cached missense SNP targets per region
  deterministically (`ath_c5_pick`) and records depth as unavailable (`NULL`;
  cache has no depth track; no synthetic depth table), so the executed design
  is bounded to four explicit real targets. `marker_solve()` designs each real
  target with the cached variants and constructed real-allele haplotypes
  (freq NA, labelled as constructed phasing); `design_system()` on
  `Chr5:3150019 A>T` with the Chr5 cached variant context reports the system
  rows; region targets remain enumerated through the region layer.
- [ ] **C6 — multi-chemistry on complex genes.** Run `design_system()` across
  multiple chemistries for FLC, DCL1 and FRI; report per-chemistry verdicts and
  causes.
- [x] **C6 — multi-chemistry on complex genes.** `dev/ath-examples.R c6` runs
  all 17 `marker_schemes()$scheme` chemistries through `design_system()` on one
  real cached coding missense SNP per gene: FLC `AT5G10140:3171565 T>G`
  (`ENSVATH03042629`), DCL1 `AT1G01040:23547 C>A` (`ENSVATH04500351`), FRI
  `AT4G00650:266939 A>C` (`tmp_4_266939_A_C`), REFs verified against TAIR10.
  Per gene x chemistry `ok`, system `verdict`, `marker_verdict`, `cause`,
  `discrimination`, arms and allele matrices are written; depth/frequency are
  not invented. The scenario avoids passing a `cores` knob through
  `design_system()` (not a layer change) and records the pre-existing KASP
  warning honestly; no package layer logic was changed for this example.
- [ ] **C7 — extras.** MNP, transition/transversion, degenerate ALT primer,
  multi-locus/panel, dimer compatibility and generic plots/ideogram (figures in
  ignored `dev/out/ath-examples/`).
- [ ] **All 20 genes.** Each gene has at least one executed design with its
  verdict or cause recorded in the matrix below.
- [ ] **Evidence row.** Record fresh command output, runtime and verdict counts
  from `dev/ath-examples.R`; gate green; whole-RDS diff rc=0; KASP figures
  unchanged.
- [x] **C7 — extras.** `dev/ath-examples.R c7` exercises a real cached MNP
  (FRI `AT4G00650:269187 AT>GT`, `variant_type = MNP`, verdict fail cause
  `as: No AS primer survived even the relaxed constraints.`), transition
  (ACT2 `AT3G18780:6476691 A>G`, KASP pass), transversion (FLC
  `AT5G10140:3171565 T>G`, KASP pass), and a real degenerate ALT site (GAPC2
  `AT1G13440:4606832 A>G/T`, site class `degenerate`, code `K`, KASP pass;
  `as_alt_degen = GTTCAACGATCAAAACACTCGATK`). Multi-locus panel (transition +
  transversion, KASP) designs 2/2 targets, one-pot 2 groups / 2 assays /
  0 unassigned (amplicons 139/133, Tm 60.76/59.72); pairwise dimer
  compatibility gives 21/21 passing rows and `marker_tubes()` 3/3 passing
  pairs; generic `plot(marker, genome = genome)` writes two 57 KB figures in
  ignored `dev/out/ath-examples/` (`c7_transition_plot.png`,
  `c7_degenerate_plot.png`). Generic plots use the real cached marker data and are
  checked for readability in the gallery work.
- [x] **All 20 genes.** `dev/ath-examples.R all20` selects one real cached
  biallelic coding SNP per gene, verifies REF against TAIR10, and executes a
  KASP `marker_solve()` for all 20 genes in parallel (5 cores): 20/20 pass,
  0 fail, 167 s wall; each gene/target/verdict is in the table above (all
  passed, so causes are `NA`) and the full rows including cause are in
  `dev/out/ath-examples/all20_genes.csv`.
- [x] **Evidence row.** Fresh evidence recorded below; `Rscript dev/check.R`
  ends `all checks passed`; whole-RDS diff rc=0; KASP PNG md5 unchanged.

## Per-gene / scenario results

To be filled as scenarios land. Columns: gene, scenario, target, call
(`design_system` / plan grammar), chemistry(ies), verdict(s), cause if failed,
runtime.

- **C1 evidence (fresh, `Rscript dev/ath-examples.R c1`):** RC=0, 6.2 s;
  `AT1G13440:4606832 A>G`, KASP, verdict `fail`, cause `as: No AS primer
  survived even the relaxed constraints.`, haplotypes 4 (8 rows), groups 4,
  alt haplotypes 2, linked positions 3; frequency note: `unmeasured (NA;
  constructed phasing from real cached alleles)`. Output:
  `dev/out/ath-examples/c1_multiallelic.csv`, `c1_haplotypes.csv`.
- **C3 evidence (fresh, `Rscript dev/ath-examples.R c3`):** RC=0, 29.8 s;
  insertion `AT1G13440:4607418 A>AGCAT` (`indel_size` verdict `pass`, cause
  `NA`, 9.0 s); deletion `AT1G13440:4606562 GGAAGAA>G` (KASP verdict `fail`,
  cause `as: No AS primer survived even the relaxed constraints.`, 3.0 s).
  Anchored conversion verifies REF against TAIR10; candidate table has 92
  cached coding/frameshift ins/del rows (`dev/out/ath-examples/c3_indels.csv`,
  `c3_candidate_indels.csv`, both ignored). `Rscript dev/test.R
  'ath-examples'` → pass 53 / fail 0.
- **C4 evidence (fresh, `Rscript dev/ath-examples.R c4`):** RC=0, 38.1 s;
  `AT4G20370:11001034 C>T`, KASP verdict `pass`, cause `NA`, real SNP window
  rows 922, `pop_freq = NA` (cache lacks frequencies), haplotypes 3, linked
  positions `11000831;11001007;11001011`, baked 2, skipped 1; depth
  unavailable (`NULL`; cache lacks depth track, no synthetic depth table).
  Outputs:
  `dev/out/ath-examples/c4_dense_linked.csv`, `c4_haplotypes.csv`,
  `c4_variants.csv` (all ignored).
- **C2 evidence (fresh, `Rscript dev/ath-examples.R c2`):** RC=0; baseline
  KASP design `AT3G18780:6476218 C>T` (cached ACT2 SNP, REF verified against
  TAIR10) 22.6 s, verdict `pass`. `homolog_trap_hits()` at `max_mismatch = 1`
  finds 3 primer hits, all on H1 (`Chr1`): AS_ref `18217312-18217335` (-, 1
  mismatch), COM `18217236-18217257` (+, 1 mismatch), AS_alt gapped indel at
  gap 110 (no bind); H2/H3 0 hits. Plan policies: `reject` verdict `fail`,
  cause `homolog trap: AS_ref hits homolog H1 (1 mismatch); COM hits homolog
  H1 (1 mismatch); trap_scope = plan` (0.3 s); `penalise` verdict `warn`, ok
  TRUE (0.1 s); `report` verdict `pass`, ok TRUE, trap hits recorded (0.1 s).
  `design_system(traps=, policy=)` per policy: `reject` alt row fail/trap
  cause (19.5 s), `penalise` alt row ok TRUE with `marker_verdict = warn`
  (69.8 s), `report` alt row ok TRUE with `marker_verdict = pass` (63.3 s);
  system-table `verdict` comes from `evaluation_verdict()` and is `fail` even
  when `ok` TRUE (recorded beside `marker_verdict`). Target-scoped
  (labels): T1 own set `trap_scope = target`, fail; T2 empty set
  `trap_scope = empty`, verdict `unknown`, cause `declared set is empty (0
  copies); not screened`; with only T1 declared, T2 `trap_scope = unchecked`,
  verdict `pass`; first scoped solve 33.9 s, cached second 0.1 s. Outputs:
  `dev/out/ath-examples/c2_traps.csv`, `c2_seed_hits.csv`, `c2_trap_hits.csv`,
  `c2_policies.csv`, `c2_design_system.csv`, `c2_target_scoped.csv` (ignored).
- **C5 evidence (reworked, pending fresh rerun):** region targets Chr4 6219 /
  Chr5 4364 (cached rows 6874/4949); four real selected targets; depth
  unavailable (`NULL`; cache has no depth track); constructed haplotypes from
  real cached alleles (freq NA); outputs `c5_region_summary.csv`,
  `c5_region_designs.csv`, `c5_design_system.csv`, `c5_region_results.csv`
  (ignored).
- **C6 evidence (fresh, `Rscript dev/ath-examples.R c6`):** RC=0;
  `Rscript dev/test.R 'ath-examples'` → pass 109 / fail 0; root-rule fix tests
  Targets:
  FLC `AT5G10140:3171565 T>G`, DCL1 `AT1G01040:23547 C>A`, FRI
  `AT4G00650:266939 A>C` (all real cached missense SNPs, REF checked against
  TAIR10). Chemistries 17 per gene, 34 system rows per gene (102 rows total).
  Designs returned (`ok = TRUE`/alt): FLC 3 (`kasp`, `asq`, `caps`; 14 fail),
  DCL1 3 (`kasp`, `asq`, `snapshot`; 14 fail), FRI 2 (`kasp`, `snapshot`; 15
  fail). System `verdict` from `evaluation_verdict()` is `unknown` for
  KASP/CAPS/snapshot designs and `fail` for FLC ASQ while `ok` stays TRUE and
  `marker_verdict` is `pass`; FLC ASQ now records its evaluation failure
  cause (`evaluation fail: AS GC = 0.3714 vs [0.4, 0.6]; off-target
  seed-mismatch sites (n) = 1 vs <= 0`) rather than `NA`; causes are recorded
  for every failed scheme (e.g.
  `arms`: no outer/tetra-primer set; `sanger`: `marker_screened_out:
  amplicon_window answered fail (FALSE)`; `ssr`: no repeat;
  `indel_size`: not an InDel size polymorphism; `primer`/`duplex`: designer
  returned no marker object; `hrm`/`castpcr`/`dpcr`: no fragment vector /
  primer pair; `taqman`: no hydrolysis probe). Per-gene runtime 203.6 s / 189.1
  s / 179.3 s (3 genes run in parallel on 3 cores). No layer changes are made for this example; the fresh run records the
  pre-existing KASP warning and all 17 chemistries/causes. Outputs:
  `dev/out/ath-examples/c6_system.csv`, `c6_summary.csv`, `c6_matrices.csv`,
  `c6_arms.csv`, `c6_matrix_notes.csv` (ignored).
- **C7 evidence (fresh, `Rscript dev/ath-examples.R c7`):** RC=0; solve
  165.6 s for 4 real cached targets, panel 15.4 s (cached); FRI MNP
  `AT4G00650:269187 AT>GT` fail (`as: No AS primer survived even the relaxed
  constraints.`); ACT2 transition `AT3G18780:6476691 A>G` pass KASP
  (discrimination 0.9947); FLC transversion `AT5G10140:3171565 T>G` pass KASP
  (0.6328); GAPC2 degenerate `AT1G13440:4606832 A>G/T` pass KASP (0.5702,
  site class `degenerate`, code `K`, alt primer ends `K`). Panel 2/2 targets
  designed (KASP, footprints 139/133), one-pot 2 groups / 2 assays / 0
  unassigned; `primer_set_compatibility()` 21 rows all pass; `marker_tubes()`
  3 pairs all pass (15 cross pairs each, worst run 5); 2 generic marker plots
  written (57,371 / 57,787 bytes). Outputs:
  `dev/out/ath-examples/c7_targets.csv`, `c7_primers.csv`, `c7_tubes.csv`,
  `c7_dimer.csv`, `c7_panel.csv`, `c7_panel_pots.csv`, `c7_figures.csv`,
  `c7_transition_plot.png`, `c7_degenerate_plot.png` (ignored).
- **All-20 evidence (fresh, `Rscript dev/ath-examples.R all20`):** RC=0;
  `all20:20genes20ok0fail; runtime167s` on 5 cores; all 20 genes KASP pass,
  cause `NA`; per-gene rows in the 20-gene table and
  `dev/out/ath-examples/all20_genes.csv` (ignored).
- **Final evidence row (fresh after red-team fixes):** `Rscript dev/test.R
  'ath-examples'` → pass 195 / fail 0 / warn 0; `'chain'` → pass 37 / fail 0;
  `'plot-methods|silent-drops'` → pass 89 / fail 0 (3 pre-existing stub
  warnings); `'plots'` → pass 363 / fail 0 (2 pre-existing warnings);
  `Rscript dev/check.R` → `all checks passed`; `Rscript dev/rht-system.R`
  regenerated `dev/out/rht-b1p-kasp.png` with `md5sum` →
  `6fcb3505bee4df53d8477700ad66e06d`; `Rscript dev/rht-diff.R
  dev/out/rht-system.rds` → rc=0 (`whole RDS identical to golden except
  allowlisted runtime fields`). Run totals: C2 solve 22.6 s (policies
  0.3/0.1/0.1 s); C5 158.8 s solve + 151.1 s system; C6
  211.8/182.2/184.1 s per gene (17 chemistries each); C7 165.6 s solve +
  15.4 s panel; all20 167 s for 20/20 genes.
- **B2 evidence (fresh):** `Rscript dev/ath-examples.R` → `ath-examples: 20
  genes, 96 candidate targets -> dev/out/ath-examples`; `Rscript
  dev/test.R 'ath-examples'` → `pass 17 / fail 0 / error 0 / warn 0 / skip 0`;
  `Rscript dev/check.R` → `all checks passed`; whole-RDS diff rc=0; KASP PNG
  md5 `6fcb3505bee4df53d8477700ad66e06d`. The loader is cache-only and stops
  with `missing cached ...` before any getter read.

## Red-team review

- Criteria: every claim is reproducible from the command recorded; no scenario
  silently substitutes synthetic data; no layer logic is changed merely to
  bless an example; cache-only outputs stay ignored; KASP/RDS invariants remain
  clean; the red team opens/renders every vignette figure against the ADR 0238
  checklist (real exons/symbols, real-allele haplotypes, real trap loci, full
  seven-sequence ideogram, primer-above-amplicon order, short labels, readable
  letters, real selected markers only).
