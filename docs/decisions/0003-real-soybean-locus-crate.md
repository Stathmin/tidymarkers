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

The public alternative is a 2026 soybean GWAS of 328 accessions genotyped with
SoySNP50K:

- Plants 2026, DOI [10.3390/plants15060924](https://doi.org/10.3390/plants15060924),
  PMC13030290, "Genome-Wide Identification of Candidate Loci Associated with the
  Regulation of the Protein, Oil, and Carbohydrate Content in Soybean".
- Table 2 gives the lead SNP, chromosome, alleles, Wm82.a2.v1 position,
  `-log10(P)` and MAF for protein, oil and carbohydrate.
- Table 3 gives the allele counts and trait means per lead SNP.
- Table 4 gives the candidate genes in each QTL interval with Wm82.a2.v1
  coordinates and annotations.
- Figure 4 and the text give the qProOil.4 haplotype sequences `AGGAGAG` /
  `GAAGAGA` and the qOilCarb.6 sequences `CCAGTCATCA` / `TTGACTCGTC`.

Population data comes from SoyBase, not from the paper's accessions:

- **GmHapMap** (Torkamaneh et al. 2021, DOI
  [10.1111/pbi.13466](https://doi.org/10.1111/pbi.13466)): 1,007 resequenced
  accessions, 14.9 M variants. The SoyBase data store publishes the VCF, the
  per-gene genotype table and the accession table.
- **SoySNP50K** (Song et al. 2015): 20,087 accessions on the same 42,508-SNP
  platform as the paper. The SoyBase `Wm82.gnm1.div.Song_Hyten_2015` collection
  publishes the VCF, HMP and allele counts.

The paper and both population resources use the Williams 82 **Wm82.a2.v1**
coordinate system (`Gmax_275_v2.0`); the SoyBase genome collection is
`Wm82.gnm1.FCtY`.

## Measurements

| item | value | source |
| --- | --- | --- |
| paper accessions | 328 | PMC13030290 |
| SoySNP50K accessions | 20,087 | SoyBase `Song_Hyten_2015` |
| GmHapMap accessions | 1,007 | SoyBase `Torkamaneh_Laroche_2019` |
| lead SNPs used | 4 | PMC13030290 Table 2 |
| candidate genes used | 9 | PMC13030290 Table 4 |
| reference assembly | Wm82.a2.v1 / Gmax_275_v2.0 | SoyBase `Wm82.gnm1.FCtY` |
| population build recorded | `Wm82.a2.v1` | crate `genome_build` |
| committed fixture genome | four locus slices, real sequence | SoyBase FASTA |
| LD estimator | pairwise r² from biallelic dosages | SoySNP50K VCF |
| MAF estimator | `pmin(alt_freq, 1 - alt_freq)` | SoySNP50K VCF |

Every committed number is derived from the files named above; the derivation
script is `dev/build-soybean-crate-fixture.R` and the fixture carries the source
hash in `tests/testthat/fixtures/scenarios/j8_soy_sources.tsv`.

## Decision

1. **Use four public loci, not the private table.** `qProOil.4`, `qOilCarb.6`,
   `qOil.8` and `qProOil.16` cover protein, oil and carbohydrate and include the
   two loci with published haplotype sequences. They are enough to exercise
   multi-locus selection, one-pot multiplexing and per-locus specificity without
   turning the fixture into a chromosome dump.
2. **Stay in Wm82.a2.v1.** Lead positions, gene coordinates, the genome slices
   and the genotype VCF all use that build. A lifted-over coordinate is not
   accepted: a locus whose REF allele disagrees with the slice aborts the
   fixture build.
3. **Candidate variants are real SNPs, not invented positions.** Each locus
   keeps its lead SNP and at least one polymorphic SoySNP50K SNP within the QTL
   interval. LD is the pairwise r² of alt-allele dosages against the lead; MAF is
   the minor-allele frequency in the same population. Variants with call rate
   below 0.90 or MAF below 0.05 are dropped.
4. **The dossier is a real literature dossier.** Rows are PMC13030290 Table 4
   genes with the paper's annotation and the paper citation. Confidence is 0.95
   for the five genes the paper highlights and 0.80 for the other interval
   genes. Source is `Plants-2026`, version `PMC13030290`, retrieved 2026-11-28.
   The two published haplotype sequences and their allele counts are recorded in
   the dossier notes. They are not expanded into synthetic per-variant
   haplotypes, because the crate's haplotype table models one variant per row
   and the paper does not give genomic positions for all seven or ten bases.
5. **Specificity is locus-scoped, and says so.** The committed index scans the
   four real slices, not all 20 soybean chromosomes. The crate limitation list
   and the test both record `specificity_scope = "locus_slices"`. A whole-genome
   index is an operator run against the full FASTA, not a committed fixture.
6. **No private material leaves GWASILIY.** No row, allele count or locus from
   that project is copied into this repository or into the fixture.

## Consequences

- The crate test can run offline, deterministically and byte-for-byte on real
  public sequence, real population frequencies and real literature genes.
- The fixture proves the contract; it does not prove whole-genome specificity,
  and it does not cover all ten paper loci. Those remain operator runs.
- A future Wm82.a4.v1 re-annotation reopens this decision: coordinates and REF
  alleles must be re-derived, not relabelled.
