# 0003 — The crate fixture uses public soybean loci, not the private GWAS tables

- Date: 2026-11-28
- Status: accepted
- Closes: the "real soybean locus crate" blocker for `marker_locus_crate()`

## Context

`marker_locus_crate()` v1 proved the contract on a synthetic seven-base
haplotype. The next step needs real loci, real candidate genes, real population
allele frequencies and real LD, without publishing breeder material.

`/root/development/GWASILIY/results/tables/gwas-loci.tsv` holds 15 computed
soybean loci, but its README forbids publishing the genotype, phenotype or
result tables outside that project. Those rows cannot enter this repository, not
even as a fixture.

The public alternative is a 2026 multi-season soybean GWAS:

- Plants 2026, DOI [10.3390/plants15182800](https://doi.org/10.3390/plants15182800),
  PMC13610494, "Multi-Season Multi-Model GWAS Prioritizes Stable Genomic Loci
  and Candidate Genes for Six Agronomic Traits in Soybean Under Conditions in
  Southeastern Kazakhstan".
- 252 accessions, six growing seasons (2018–2023), 2,019,772 SNPs.
- Table 2 gives 21 stable lead SNPs with chromosome, Wm82.a2.v1 position, QTL
  interval, p-value and PVE.
- Table S5 gives 112 prioritized candidate genes with Wm82.a2.v1 IDs,
  coordinates, gene symbols, descriptions and biological mechanisms.

The earlier candidate paper (PMC13030290, protein/oil/carbohydrate) was rejected
for this fixture: its exact lead SNPs are absent from the public GmHapMap panel,
so its leads have no comparable population LD. The Kazakhstan leads below are
present in GmHapMap at the exact Wm82.a2.v1 positions.

Population data comes from SoyBase, not from the paper's accessions:

- **GmHapMap** (Torkamaneh et al. 2021, DOI
  [10.1111/pbi.13466](https://doi.org/10.1111/pbi.13466)): 1,007 resequenced
  accessions, 14.9 M variants, unphased `GT` genotypes.
  `Wm82.gnm2.div.Torkamaneh_Laroche_2019.SNPdata.vcf.gz` is the source VCF.
- The reference bases were read from Ensembl Plants `glycine_max`
  `Glycine_max_v2.1` (GCA_000004515.4), the Wm82.a2.v1 coordinate system. Every
  selected REF allele was checked against the GmHapMap record and the genome
  slice before the fixture was accepted.

## Measurements

| locus | lead SNP | chr:pos | alleles | lead MAF | LD tag | tag r² | tag MAF | p | PVE |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| q.VER2.06-1 | S06_18429048 | Gm06:18,429,048 | C>T | 0.1087 | 18,428,226 A>C | 0.8565 | 0.0979 | 5.22e-38 | 5.99 |
| q.PH.19-2 | S19_48204814 | Gm19:48,204,814 | G>A | 0.3575 | 48,204,885 G>T | 0.9439 | 0.3488 | 5.99e-27 | 5.99 |
| q.NSP.09-1 | S09_1699098 | Gm09:1,699,098 | G>A | 0.2939 | 1,702,673 G>T | 0.9663 | 0.3105 | 1.29e-6 | 1.45 |
| q.TSW.19-1 | S19_37069082 | Gm19:37,069,082 | A>G | 0.3847 | 37,061,746 A>G | 0.9707 | 0.3859 | 3.55e-6 | 18.12 |

| item | value | source |
| --- | --- | --- |
| paper accessions | 252 | PMC13610494 |
| growing seasons | 6 (2018–2023) | PMC13610494 |
| SNPs in paper | 2,019,772 | PMC13610494 |
| loci used | 4 | PMC13610494 Table 2 |
| candidate genes used | 20 | PMC13610494 Table S5 |
| GmHapMap accessions | 1,007 | SoyBase `Torkamaneh_Laroche_2019` |
| LD estimator | pairwise r² from biallelic dosages | GmHapMap VCF |
| MAF estimator | `pmin(alt_freq, 1 - alt_freq)` | GmHapMap VCF |
| call-rate floor | 0.90 | fixture filter |
| MAF floor for tags | 0.05 | fixture filter |
| reference assembly | Wm82.a2.v1 | paper; Ensembl `Glycine_max_v2.1` bases |
| committed fixture genome | four locus slices, real sequence | Ensembl Plants REST |

Every committed number is derived from the files named above. The derivation
script is `dev/build-soybean-crate-fixture.R`; the fixture carries the source
URLs, regions and SHA-256 in
`tests/testthat/fixtures/scenarios/j8_soy_sources.tsv`.

## Decision

1. **Use four public loci, not the private table.** `q.VER2.06-1`,
   `q.PH.19-2`, `q.NSP.09-1` and `q.TSW.19-1` cover reproductive period,
   plant height, seeds per plant and thousand-seed weight. Each lead is
   genotyped in GmHapMap and each locus has a local LD tag with r² ≥ 0.85 and
   MAF ≥ 0.09. The first screened set was replaced after KASP design: the
   q.VER8.15 and q.NSP.10 leads could not be designed under the panel's
   constraints, while these four design as KASP assays.
2. **Stay in Wm82.a2.v1 coordinates.** The paper coordinates, the candidate-gene
   coordinates and the recorded `genome_build` all use that build. A slice whose
   base at a selected SNP disagrees with the GmHapMap REF allele aborts the
   fixture build; no lifted-over allele is relabelled.
3. **Candidate variants are real SNPs, not invented positions.** Each locus
   keeps its lead SNP and the best local LD tag from GmHapMap. LD is the
   pairwise r² of alt-allele dosages against the lead; MAF is the minor-allele
   frequency in the same 1,007-accession panel. Variants with call rate below
   0.90 or MAF below 0.05 are dropped.
4. **No synthetic haplotypes.** The GmHapMap VCF is unphased, and the crate's
   haplotype table models one variant per row, so it cannot represent a phased
   multi-SNP haplotype honestly. The LD tag carries the local haplotype context;
   the crate records `haplotypes = not_supplied` as a limitation.
5. **The dossier is a real literature dossier.** Rows are PMC13610494 Table S5
   genes with the paper's Wm82.a2.v1 IDs, coordinates, symbols, descriptions and
   biological mechanisms. Source is `Plants-2026`, version `PMC13610494`,
   retrieved 2026-11-28, confidence 0.90 (paper-prioritized candidates).
6. **Specificity is locus-scoped, and says so.** The committed index scans the
   four real slices, not all 20 soybean chromosomes. The crate limitation list
   and the test both record `specificity_scope = "locus_slices"`. A whole-genome
   index is an operator run against the full FASTA, not a committed fixture.
7. **No private material leaves GWASILIY.** No row, allele count or locus from
   that project is copied into this repository or into the fixture.

## Consequences

- The crate test can run offline, deterministically and byte-for-byte on real
  public sequence, real population frequencies and real literature genes.
- The fixture proves the contract; it does not prove whole-genome specificity,
  and it does not cover all 21 paper loci. Those remain operator runs.
- A later Wm82 assembly or annotation reopens this decision: coordinates and REF
  alleles must be re-derived, not relabelled.
