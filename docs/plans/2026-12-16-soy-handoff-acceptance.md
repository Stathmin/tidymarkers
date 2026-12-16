# Soybean GWASILIY handoff acceptance (plan-native layer)

Date: 2026-12-16 · Status: implemented (schema `tidymarkers/handoff-acceptance@3`,
analysis version `haplotype-context-signature@3`); limited 2-locus smoke passed
and full 81-locus run paused for review · Scope: 81 field loci exported by
GWASILIY; the 159 digital Merovingen dossiers stay an explicit not-yet-accepted
gap.

## Public interfaces and entry point

The exported layer in `R/marker_handoff.R` (input admission in
`R/marker_handoff_inputs.R`, output/count tables in
`R/marker_handoff_output.R`, context-signature compression in
`R/marker_haplotype_context.R`) exposes:

```r
marker_handoff_accept(
  handoff, population, genome,
  out_dir = tempfile("handoff-accept"), created = NULL, flank = 150L,
  tech = list(), traps = list()
)
```

`tech` carries [marker_tech()] options (`schemes`, `task`, `exclude`, `costs`,
`priors`, `max_seconds_per_locus` default 20 s) and `traps` carries homolog-trap
options (`policy`, `method`, `min_identity`, `flank`).  The entry script
`dev/soy-handoff-accept.R` selects the allowed chemistries from
`--schemes kasp,caps` (or `--schemes=kasp,caps`), `TIDYMARKERS_SOY_SCHEMES`,
or `TIDYMARKERS_SOY_CONFIG` (JSON with `schemes`), in that precedence order,
falling back to `kasp,caps,arms,hrm`; the chosen set is passed as
`tech = list(schemes = ..., task = "codominant")` with explicit
`traps = list(policy = "penalise")`.  The script verifies the full real input
counts before designing (81 GWAS rows, 67 unique positions, 12 shared
positions/26 alias rows, 2 blocked, 81 KASP rows, 732 candidates, 81 dossiers,
686 context rows, 76,428 haplotypes, 22,800 sample-map rows) and refuses a
partial fixture unless `--smoke` or `TIDYMARKERS_SOY_SMOKE=1` is explicit.  The
public layer seams
are `marker_screen_policy(defer = TRUE)` (plan layer deferring specificity and
the seed screen to one pooled screen), `marker_screen_system(designs, genome,
BPPARAM = NULL)` (one pooled whole-primer screen over products/off-targets) and
`marker_crate_candidates(plan)` (public candidate ranking used by
`marker_crate()`).  The acceptance layer calls no `tidymarkers:::` internals and
no deprecated wrapper.

Selection policy: `allow_linked_targets = TRUE`, `ld_min = 0.9`,
`maf_min = 0.2`; below-threshold candidates carry the crate selection cause
(`status_ld`, `status_maf`).

## What enters

The producer contract is read by exact name (nothing renamed):

| Material | Exact path | Rows / names | SHA-256 |
| --- | --- | --- | --- |
| GWAS loci | `<handoff>/marker_crate/gwas-loci.tsv` | 81 field loci, 67 unique `chrom:pos`, 12 shared positions (26 alias rows) | `c42f0c279e767317a3b7dc83b8b10700a4e934b0f2dd3f583a358e5f12ebb356` |
| Dossier rows | `<handoff>/marker_crate/dossier.tsv` | 938 rows over 81 loci | `9e49236da47aeddfd4203a0792363d78dd12e8c2e97bb9f366578fb8f17e8be2` |
| Candidates | `<handoff>/marker_crate/candidates.tsv` | 732 measured-LD rows over 79 loci | `3c07d7a5d3411a3ab4867b8d5da992b130eef158bea47c38743ef1b559e57d19` |
| Candidate frequencies/LD | `<handoff>/marker_crate/candidate-frequencies.tsv` | 732 rows | `e4e70cf76a3d8c70b07fbd7e65168ff0a0a1c4aef26ace5e7546e6a86013b69e` |
| Lead frequencies | `<handoff>/marker_crate/lead-frequencies.tsv` | 81 rows | `0d49c0642e84ec44f0fbb73559da9034096c114abdce96506bfac6c46d0e455f` |
| Blocked loci | `<handoff>/marker_crate/blocked-loci.tsv` | 2: `shared:yield_c_per_ha:L05`, `shared:yield_c_per_ha:L11` | `4998876d6a5f9f7eb0fb60d4f21e9ac0bd6d53a7275c555027394ba01411978f` |
| KASP export | `<handoff>/exports/tidymarkers/kasp-candidates.tsv` | 81 rows, `tidymarkers/g-kasp-export@1` | `9ceb8b0a66615d881909fa82b38787d938563e4d937a4f3bd6c8cc633d95669f` |
| v1 dossiers | `<handoff>/exports/tidymarkers/dossiers/*.json` | 81 `gwas-locus-dossier-v1` | per-file hashes in `export-record.json` (`7ce914d247671dfca0c9f8124e04109f60530807246e9b5055fb56ed991611b7`) |
| Context variants | `<population>/context-snps.tsv` | 686 variants (67 target + 619 context-only, 50 kb) | `1fcc2ca56474da33a9a1545ae9569f436e8f9c6cef8c12759608b8c372d2af87` |
| Haplotypes | `<population>/population-haplotypes.csv` | 76,429 lines = header + 76,428 rows, 600 samples / 1,200 haplotypes, 5,714 phased haplotypes | `60ba6b493c83f062cdee0602a3734727732a01ae8dc3407751f084954fca2b6d` |
| Sample -> haplotype map | `<population>/population-sample-haplotypes.tsv` | 22,800 rows = 600 real VCF samples x 2 haplotype indices x 19 chromosomes; columns `sample,haplotype_index,chrom,haplotype`; `chr<chrom>_H0000` = all-REF signature | `0d87f839ebcdf574e9b59d782b4857df01dc26077c5f2b4d6f726f053e5791b2` |
| Population provenance | `<population>/population-provenance.json` | `gwasiliy-tidymarkers-population-v1`, build `Wm82.a4.v1`; `haplotypes.sample_map` and `outputs.population_sample_haplotypes` plus real sample IDs | `39d5174105dd374b0f3e8f8f6841cb24b5c0573520a5a48f1e098d48de817034` |

The producer directory is `/root/development/GWASILIY/results/handoff/marker-crate/run`
and population directory `/root/development/GWASILIY/data/processed/tidymarkers`.
The phased VCF is never opened; a poisoned fixture VCF proves non-reparse.
Existing `population-haplotypes.csv` and `context-snps.tsv` names/columns/hashes
are unchanged by the sample-map extension.

## Acceptance rules and analysis-level context compression

Global gates refuse the handoff on wrong build (`Wm82.a4.v1`), taxid (`3847`),
crop (`soybean`), missing/extra dossier, disagrees on `index_snp`/REF/ALT/
chrom/bp/trait, KASP/GWAS disagreement, context/haplotype sidecar disagreement,
`export-record.json` counts, or conflicting shared aliases.  The sample map is
validated: real sample IDs, two indices per sample per chromosome, every
haplotype in the table represented (all-REF `_H0000` allowed), and map-derived
chromosome frequencies equal the haplotype table.  Per original locus name:
REF mismatch is `failed` (`ref_mismatch`); producer-blocked loci stay `blocked`
with the stored reason; design/selection/trap/screen failures are `failed` with
cause; shared positions (12 groups, 26 alias rows) are designed once and copied
to all aliases.

Analysis-level haplotype compression (`haplotype_context_compress()` in
`R/marker_haplotype_context.R`) is generic and chemistry-independent:

- context window: target +/- `context_window_bp` from provenance (50,000 bp),
  documented as `window_start..window_end`, target base included; variants
  outside that window never split a group;
- each unique context signature becomes one group carrying the full `signature`
  (`pos:ref>alt` for the target and every context variant), a deterministic
  short label `signature_id` (`S01`, `S02`, ... ordered by frequency then
  signature; zero-padded and collision-free beyond 99), the full per-variant
  table `signature_variants` (`pos`, `ref`, `alt`, `class`, `ref_len`,
  `alt_len`, `length_delta`, `change`), `chrom`, representative haplotype,
  `target_allele`, AS primer label (when the chemistry has one), summed `freq`
  (validated to sum to 1 when measured; `NA` for an unmeasured cohort; no
  invented frequency), `n_haplotypes`, `n_sample_haplotypes`, `n_samples`,
  `member_haplotypes` and `member_samples` (real sample IDs from the mapping).
  The marker also stores `haplotype_signature_map`; exported
  `haplotype_signature_lookup()` round-trips short label <-> full signature and
  exposes the full `pos/ref/alt/class` variants, so the RDS/object carries both
  the compact label and every full allele detail. `haplotype-groups.csv` adds
  `signature_id` and `signature_variants` while keeping the full `signature`;
- the compressed long table is used in the design plan context (instead of
  210/1521-row arbitrary haplotypes), while `$haplotypes_full` and the sample
  map stay on the marker/cache and full member/sample lists are written under
  the ignored output directory (`haplotype-groups.csv`,
  `haplotype-group-samples.csv`);
- display/plot uses at most 8 rows: the top groups by frequency/signature plus
  a clearly labelled `other (N signatures)` remainder; small already-unique
  tables (4 rht haplotypes, no explicit group table) keep the historical path so
  the wheat KASP figure stays byte-identical. Compressed row labels are compact
  (`S01 G AS_alt 0.35 n=247`) instead of embedding the long multi-SNP string;
  the caption points to `marker$haplotype_signature_map` /
  `haplotype_signature_lookup()`. The context-variant strip and haplotype
  matrix use evenly spaced categorical columns ordered by genomic position,
  labelled compactly by offset and allele (`-145 bp G>T`, `target C>A`,
  `+15.3 kb G>T`), not a shared genomic x-scale with the local primer map.
  Each displayed row draws all context-window alleles it carries with distinct
  shape/fill classes for SNP, insertion, deletion, MNP and complex variants;
  the target column is highlighted with a dashed line and red mark. Variants
  outside the window never split or draw. The local primer/amplicon panel keeps
  its own framed local x-axis (`local scale: chrom:start-end bp (not aligned to
  context columns)`), the two context panels use a distinct blue frame/header,
  and the plot carries `attr(p, "tidymarkers_x_scopes")` with local genomic
  range vs `context_categorical` window; no screen-vertical alignment between
  the two scales is implied. The real soybean callset/context tables are
  SNP-only (57,322 `king.bcf` records, 686 context records and 76,428
  haplotype rows are all single-base SNPs); insertion/deletion/MNP/complex
  signatures and marks are covered by fixtures.
- chromosome display order: `chromosome_levels()` / `chromosome_factor()` /
  `chromosome_order()` in `R/marker_genome.R` give locale-independent natural
  order (pure numeric `1,2,...,20`, then `Chr1..Chr10` naturally, named/
  organellar `ChrC, ChrM, X`, then non-numeric scaffolds naturally; wheat
  `chr1A..chr7D,chrUn` preserved). The ideogram facet is built from these
  factor levels, so cached soybean plots show `1,2,...,20` instead of
  `1,10,11,...,2,20`; stored bars/RDS keep their original order for the
  golden rht diff.

Surrounding context variants are not dropped: `context-snps.tsv` alleles plus
measured `candidate-frequencies.tsv` MAF/LD enter `marker_context()` and the
marker's `$variants`, are drawn on the variant/context-SNP panel of `plot(m)`
(marker-level `context-variants` strip for the wider window), and are written to
`context-variants.csv` with `consequence` (`target`, `linked_candidate`,
`context`), `in_window`, `distance_bp`, `pop_freq`, `maf`, `ld_r2`.
Audit for L13: the +/-50 kb window contains exactly 4 real SNPs `1576270 A>C`,
`1579104 T>C` (linked candidates), target `1611724 A>G`, `1612797 T>C`
(linked candidate).  The producer `context-snps.tsv`/phased VCF do not contain
`1611720` or `1611746` on chr17 (only 22 chr17 context variants across all
chr17 target windows; the phased VCF has only 1611724 and 1612797 near this
locus), so none are invented.

Plot/chain fix: `screens` is a first-class chain entry represented by
`plot.marker` (and registered for print); `plot(m)` works on accepted handoff
markers with the pooled screen record.  Haplotype panels use compressed display
rows; the Wm82 ideogram gets adaptive height for numeric 20-chromosome names
and trap panels keep readable scale; wheat golden RDS and KASP PNG invariant
are unchanged.

Chemistry: default co-dominant set `kasp`, `caps`, `arms`, `hrm` (from
`marker_schemes_for("codominant")$scheme`) ordered by `marker_costs()`
(`kasp=1, duplex=2, hrm=3, arms=4, caps=5, ...`), with `tech` overrides
(`schemes`, `task`, `exclude`, `costs`, `priors`, `max_seconds_per_locus`).
Traps: one **pooled** `competitive_homologs_pool()` query covers every unique
active target window (target +/- 250 bp; one BLAST+ query against the cached
Wm82 database, one minimap2 pass for a FASTA genome, k-mer fallback for an
in-memory genome), parsed once and split back into target-scoped
`homolog_set`s with the same method/min-identity provenance (raw parsed hits
are in `raw_hits`; `competitive_homologs()` uses the same execute/parse
helpers). The pooled raw + sets + per-locus summaries are cached at
`marker_cache_dir()/soy-handoff/<signature>/checkpoint/traps-pooled.rds`
signature over targets/windows/method/min_identity/flank/max_homologs/build;
per-locus `traps-*.rds` files remain for compatibility and resume emits
`cached=true`. No-hit loci get an honest empty set. Default trap policy is
**`penalise`** (`reject`/`report` still selectable): a trap hit becomes a
warn marker, `trap_warn = TRUE`, and is accepted when the assay otherwise
clears; `reject` still fails it explicitly. The handoff tries later ranked
candidates for a trap-free marker when one exists and keeps the first
penalised fallback if none does.  Off-targets: one pooled
BLAST+ `marker_screen_system()` pass with exact/body/seed sites, in-silico PCR
products, tolerant products, verdict/severity/warnings.

HRM semantics (audit of L05): HRM is a melt chemistry with two flanking
primers and no AS primer by design, so `primer` stays `NA` for HRM; its
`primer_role = "flanking_amplicon"`, `flanking_primers` carries
`forward=...;reverse=...`, `readout_class = "melt"` and `readout_simulated =
FALSE` with note `melting curve not modelled (needs a uMELT/PolyMelt-class
model)`.  Acceptance does not silently accept HRM: it requires the
`family_hrm_resolvable` evaluation row to be `pass`, and records
`discrimination_criterion`, `discrimination_observed`, `discrimination_limit`,
`discrimination_status` and `discrimination_detail`; a missing/failed row is
`failed` with cause `hrm_discrimination_not_established`.  L05's audit:
G/T bimorphism, observed dTm mean 0.5187 C (limit >= 0.5 C class mean), detail
`G/T: resolvable; dTm min 0.37 C, mean 0.52 C; measured (LightCycler 96, JSBBS
2018)`, pass; therefore accepted with recorded evidence, not as an
allele-specific KASP assay. HRM remains the cost-3 fallback in the default
`kasp,caps,arms,hrm` ladder with this explicit gate; it is not treated as an
AS assay. KASP readout fields similarly record AS primer role/readout class
and `discrimination` criterion when present.

Incremental/resume: per-position design and trap RDS checkpoints plus atomic
acceptance rows in `marker_cache_dir()/soy-handoff/<signature>/` and `out_dir`;
signature includes schema `@2`, analysis version
`haplotype-context-signature@2`, input hashes, paths, created, flank, chemistry
and trap settings — stale `@1`/`@2` checkpoints cannot be reused.

## Tests

`tests/testthat/test-handoff-accept.R` covers fixture handoff parsing, shared
aliases/blocked, wrong build/taxid/crop/missing dossier, REF mismatch, design
failure continuations, cache resume/signature invalidation, poisoned VCF,
BLAST+ marker-genome path stripping bowtie, alternative chemistry/costs,
traps reject/report + cache reuse, off-target columns, sample-map requirement
and refusal, 210-haplotype context compression with summed frequencies/sample
membership, 8-row plot compression, real context variants/marker layers,
`screens` chain plot success and context-SNP strip.  Cache-gated integration
asserts 81 names/67 positions/12 shared/2 blocked and one BLAST+ screen.

## Run results

### Stale full run (diagnostic only)

The earlier fresh 81-locus run under schema `@1` in `dev/out/soy-handoff` and
`marker_cache_dir()/soy-handoff/734f93...` (3 accepted, 76 failed, 2 blocked,
792.52 s) is kept as stale diagnostic only: it predates sample-map validation,
analysis-level compression and per-locus variants, and its cache signature is
invalidated by schema `@2` + analysis version.  Do not reuse it.

### Limited smoke (schema `@3`, allowed after review pre-checks)

A contract-valid 2-locus slice (`all:yield_c_per_ha:L05`, `all:yield_c_per_ha:L13`)
over the real population/sample-map tables:

- 2 accepted, 0 failed, 0 blocked; 2 unique positions; designs 2/0;
  schemes `hrm=1, kasp=1`; one pooled BLAST+ screen (40 unique primers);
  runtime **18.99 s**;
- traps: pooled query `targets=2 hits=16 method=blast`, 4 copies, 0 hits,
  0 rejected, 1 empty; off-target exact/body/seed
  1/0/0, 2 products; context-variants/haplotype-groups/sample-map rows
  46/77/2400 (2,400 = 2 loci x 600 samples x 2 haplotypes);
- L13 marker: 22 per-locus context variants on chr17 (4 in +/-50 kb window:
  three linked candidates + target), 14 unique signature groups from 210
  original haplotypes, sums 1.0; display 8 rows = 7 groups + `other (7
  signatures)`.  Example top group: signature
  `1611724:A>G;1579104>T>C;1612797>T>C`, `target_allele=G`, `primer=AS_alt`,
  summed frequency `0.348333333329`, `n_haplotypes=42`,
  `n_sample_haplotypes=418`, `n_samples=247`; L05 HRM accepted with
  `primer_role=flanking_amplicon`, `readout_class=melt`,
  `readout_simulated=FALSE`, `family_hrm_resolvable` observed `0.5187` pass;
  member samples include
  `SBS_115;SBS_121;SBS_123;...;SEM_1;SEM_10;...`;
- L05 marker (HRM): 63 unique signature groups, sums 0.999999999984; top group
  `47539383:G>T;47539524>C>A;47543203>C>T;47581657>T>A`, frequency `0.17167`,
  14 haplotypes / 206 sample-haplotypes / 117 samples;
- pooled trap smoke timing: **18.19 s** vs 18.99 s before pooling for these
  2 loci (-0.80 s, 2 -> 1 BLAST query; expected full-run win comes from 65
  blastn launches collapsing to one pooled query over all 65 windows);
- accepted L13 KASP picture rendered with plain `plot(m)` to
  `/tmp/opencode/l13-kasp-marker.png` (135,767 bytes, md5
  `e278c34dfb65ed2ecb46266514610f0e`); no wave/chain bypass; groups displayed
  as 8 rows (7 top + remainder), frequencies sum 1.

The full 81-locus run is paused pending user approval.

Full 81-locus kasp+caps run findings and generic fixes: the first run exposed
that BLAST pooled trap parsing kept unplaced-scaffold subjects outside the
genome `chrom_map` and failed at sequence fetch; `homolog_blast_parse()` and
`homolog_minimap2_parse()` now keep only genome chromosomes, with tests.  A
second run exposed that `crate_usable()` only rescued an ungraded
`AS 3' mismatch base pair` row when the verdict was `unknown`, while the
registry makes it `warn`; it now rescues both verdicts when the row is the
only non-pass check, with a test.  Screened markers that fail now also keep
their off-target/evaluation/readout fields in `acceptance.csv` (tested).

Short-label/context re-render from the frozen 81-locus checkpoint (no design
rerun, no selection change; plain `plot(m)` on the cached marker objects):

| Marker | Output PNG | md5 |
| --- | --- | --- |
| `all:yield_c_per_ha:L13` (accepted KASP) | `/tmp/opencode/soy-short-context/l13-kasp-short.png` | `aca9bc46cc54bce132a61141ba098415` |
| `all:protein_pct:L03` (warn KASP) | `/tmp/opencode/soy-short-context/protein-pct-l03-short.png` | `f44cdf7154a1fc48c4512495e3007be2` |
| `all:yield_c_per_ha:L03` (warn KASP) | `/tmp/opencode/soy-short-context/yield-l03-short.png` | `7f7d95667a83dc42db9e6553291bf07d` |
| `all:days_emergence_to_flowering_start:L04` (warn KASP) | `/tmp/opencode/soy-short-context/days-emergence-l04-short.png` | `8ca75166a2b91b624f5feb385909c70c` |

Example lookup on L13: `S01 -> 1611724:A>G;1579104>T>C;1612797>T>C`
(with variants `1611724:A>G[target]`, `1579104:T>C[SNP]`,
`1612797:T>C[SNP]`); L13 panel labels are `S01 G AS_alt 0.35 n=247`, ...,
8 rows total including `other (7 signatures) 0.04 n=34`. Complete maps and
lookup RDS sidecars for all four renders sit next to the PNGs
(`*-map.csv`, `*-lookup.rds`). All four cached soybean plots now show the
ideogram in numeric chromosome order `1,2,...,20`. `protein_pct:L03` has local
range `13602172-13602247` vs categorical context window `13552197-13652197`;
its COM footprint `13602221-13602247` contains 0 context variants, while the
far columns `+15.0/+15.1/+15.3/+15.4/+15.4 kb` are columns 7-11 of 11 in the
context panels, clearly separate from the local COM row.

## Gate and invariants

- `Rscript dev/check.R` -> `all checks passed` (after splitting
  `marker_handoff.R` and `marker_plots_map.R` below the 1200-line limit):
  roxygen sync, styler, lintr, all ledgers, check-wheat, figures sync,
  gallery 20/20, install smoke.
- Focused `Rscript dev/test.R handoff` -> 272 pass / 0 fail / 0 error / 0 warn
  / 1 skip (the cache-gated full-suite test); `Rscript dev/test.R haplotypes` ->
  91 pass; `plots` (includes `scheme-plots`) -> 446 pass; `chrom-order` -> 9
  pass.
- `Rscript dev/rht-system.R kasp,caps` rc=0; `Rscript dev/rht-diff.R
  dev/out/rht-system.rds` rc=0 (25 top-level fields identical); md5
  `dev/out/rht-b1p-kasp.png` = `6fcb3505bee4df53d8477700ad66e06d`.
- Accepted KASP L13 plot via plain `plot(m)`: `/tmp/opencode/l13-kasp-marker.png`
  = 135,767 bytes, md5 `e278c34dfb65ed2ecb46266514610f0e`.
- GWASILIY producer tests: `test-tidymarkers-population.R` 24 pass;
  `test-handoff-package.R` 394 pass; commit hook full suite 5,877 pass / 0 fail.
- Merovingen docs consistency still reports the pre-existing
  `docs/specs/integration-tests.md` `C-locus-lit` id error (present at HEAD);
  the new handoff spec is registered in `docs-inventory.md` and `llms.txt`.

## Remaining gaps

- The 159 `soya-digital-2026-12-01` Merovingen `gwas-locus-dossier-v2`
  dossiers are not exported and not accepted (explicit gap, not silently
  mixed in).
- Full 81-locus run must be re-run after approval with schema `@2`; the old
  `@1` output is stale diagnostic only.
- `1611720`/`1611746` do not exist in the producer context/VCF; 1612797 is the
  nearest real context SNP to L13 and is included in the analysis window.
- Wet calls/truth genotypes stay absent; performance is not claimed.
