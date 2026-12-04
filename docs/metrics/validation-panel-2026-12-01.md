# Digital validation panel — 101 programme GWAS loci

**Date:** 2026-12-01  
**Sprint:** T3 (validation panel), feature F-T2  
**Status:** digital design only; no wet-lab measurement  
**Denominator:** 101 claims (all retained; failures are reported, not dropped)

## Scope

This panel applies the digital half of
`docs/decisions/2026-11-30-validation-panel.md` to the programme's 101
digital GWAS loci.  Each locus is a hypothesis derived from sequence and
public LD/frequency tables, not a measured genotype.  The panel reports, per
locus: the selection decision, a KASP primer design where one exists, an
in-silico PCR check on both alleles, an off-target scan, statistical power
at the planned sample sizes, and the T2 claim provenance row.

Input table: `/root/development/GWASILIY/results/tables/digital-genotype/digital-loci.tsv`
(101 data rows, build `Wm82.a4.v1`).  The table is a derived programme
artefact and is not committed here; only the panel outputs are.

## Method

1. **Selection.**  The 101 claims map to
71 unique index variants
(30 claims repeat a lead SNP).  Candidates are ranked by GWAS p-value.
A claim is accepted as an independent Tier-A design unit only when its MAF
is >= 0.10 and it lies >= 3 Mb from every previously accepted locus on the
same chromosome.  A repeated index SNP is a known `r2 = 1` duplicate and is
counted once.  Other pairwise `r2 < 0.2` pruning was **not** possible: the
table ships no genotypes, so those cells are unverified rather than passed.
2. **Sequence.**  A 4 kb window centred on each index SNP was fetched from
NCBI `nuccore` with the a4 chromosome accession
(`NC_0382(36+chr).2`), and the base at the SNP was asserted equal to REF
before design.  Windows are cached outside the repository.
3. **Primers.**  KASP assays were designed with the exported
`assemble_kasp_assay()` under two profiles: package defaults (the Tier-A
gate) and `plant_m` (the T1c soybean profile, the Tier-B gate).  Design ran
in parallel over loci.  A designed assay records the genome-binding AS/COM
primers, the tailed ordering form, amplicon width and discrimination.
4. **In-silico PCR.**  For each designed assay the REF template and an ALT
template (the SNP base flipped) were amplified with the matching AS primer,
trying AS-as-forward and AS-as-reverse.  A working assay yields one product
on each matching allele; the AS pair is additionally checked for the allele
base at its 3' terminus.  Cross-allele amplification that is not blocked at
the 3' terminus is counted and flagged, not repaired.
5. **Off-target.**  All designed core primers were scanned against the
cached `Wm82.a2.v1` bowtie index (ADR decision 4 names a2 plus a second
cultivar for this scan).  `hits > 1` is a multi-hit primer.
6. **Power.**  Two-sided two-proportion power per locus from the table MAF,
with Bonferroni `alpha = 0.05/101 = 4.95e-4`, at 96 and 288 plants per
group and allele-frequency differences 0.15 and 0.20.
7. **Claims.**  `marker_crate()` was run once per designed locus, in
parallel, with the lead variant as its only candidate.  Its
`patent-markers.csv` is the API output that carries the T2 fields
`target_source`, `linked_from`, `linkage_r2`, `distance_bp`,
`search_ring_bp` and `linked_reason`.  The crate solver uses the package
default profile, so a locus whose assay needed `plant_m` has no crate row;
those rows keep the valid lead-row shape.  No linked target was supplied

## Selection

- Claims: **101**; unique index variants: **71**.
- Selection classes (ranking by p, 3 Mb spacing, MAF >= 0.10):

| class | loci |
| --- | --- |
| A | 32 |
| C-maf | 21 |
| dup | 24 |
| spacing | 24 |

`A` = independent, spaced and informative; `dup` = same index SNP as an
accepted claim; `spacing` = within 3 Mb of an accepted claim; `C-maf` =
MAF below 0.10.  The design tier below is separate: a locus can be
designable and still fail selection independence.

## Primer design

- Designed at package defaults: **46/101** (45.5%).
- Designed with `plant_m`: **83/101** (82.2%).
- Any designed assay: **86/101** (85.1%).
- Of the designed assays, **43** clear every own check and **43** still fail at least one (`evaluation$status == "fail"`); the tier is a design attempt, not a pass.
- Final panel tier: A **13**, B **40**, C **48**.

Dominant refusal reasons (first failure per undesigned locus):

| reason | loci |
| --- | --- |
| No common primer passed the filters./ℹ Widen `tm_range`/GC or increase `flank` in snp_template(). | 9 |
| No AS primer passed the GC/Tm filter. | 3 |
| No AS primer passed the homopolymer/SSR filter. | 2 |
| No candidate assay survived even the relaxed constraints. | 1 |

### Designed assays

| locus | trait | MAF | design tier | AS ref | AS alt | common | amplicon bp | discrimination | own checks |
|---|---|---|---|---|---|---|---|---|---|
| shared:PC10@intercept:L10 | PC10@intercept | 0.462 | A | CTGTCTCAGTGTTCTGACATTGAAGAG | CTGTCTCAGTGTTCTGACATTGAAGAT | AGTGTTGGAGAGCTCAAATGAACGG | 84.000 | 0.946 | fail |
| all:PC1@ilr1:L01 | PC1@ilr1 | 0.429 | A | GGTTAATGTCAAAGTCATCAGAAACAC | GGTTAATGTCAAAGTCATCAGAAACAG | TGGGAATTGGAGGCTTGGGAA | 120.000 | 0.958 | fail |
| all:PC5@ilr2:L02 | PC5@ilr2 | 0.392 | A | AACAATGATGTATGAAAGAAGCAGC | AACAATGATGTATGAAAGAAGCAGA | TGTCAGAAATTCGCCACCCTTTACT | 85.000 | 0.951 | fail |
| shared:PC6@slope:L02 | PC6@slope | 0.297 | A | AGCCTTAAGCAACATAAACACTACCTA | AGCCTTAAGCAACATAAACACTACCTT | ACAAGTACGTATGTTCAAGCTGCCA | 79.000 | 0.562 | fail |
| shared:PC1@ilr1:L03 | PC1@ilr1 | 0.272 | A | GTTGCAACCCAACCTTGGCTGT | GTTGCAACCCAACCTTGGCTGC | GAGTTAATGGCAATGTCCTGCACCC | 93.000 | 0.813 | fail |
| shared:PC1@ilr2:L02 | PC1@ilr2 | 0.191 | A | AGACAACCCTCTGTTTGAGCTGT | AGACAACCCTCTGTTTGAGCTGC | GGGCTTTGAGTCAGCTCTGCATAAT | 104.000 | 0.811 | pass |
| shared:PC10@intercept:L01 | PC10@intercept | 0.187 | A | GAGAGGACTACACGTCCTCACCATT | GAGAGGACTACACGTCCTCACCATC | GCCCTTTCAAGGCGAGGACATG | 80.000 | 0.965 | fail |
| all:PC2@slope:L04 | PC2@slope | 0.142 | A | AGGCAATGGGTAATTTGATAGCAGAA | AGGCAATGGGTAATTTGATAGCAGAT | TGTATGCTGTTGGAACCAAATCCAA | 102.000 | 0.593 | fail |
| shared:PC1@ilr1:L04 | PC1@ilr1 | 0.136 | A | TTTGTTTCCCTTTCGCAGCCTC | TTTGTTTCCCTTTCGCAGCCTT | CCGCTTTCAGATTCAGGGCACT | 93.000 | 0.965 | pass |
| all:PC6@ilr1:L02 | PC6@ilr1 | 0.115 | A | TGCACAACCATTTCATCATCCAACAAC | TGCACAACCATTTCATCATCCAACAAT | ACCAAACCAAACGGTATAGGCAACA | 91.000 | 0.631 | pass |
| shared:PC1@ilr1:L06 | PC1@ilr1 | 0.113 | A | GTGAGTGCTGGAGGTCTTGCTAAATAA | GTGAGTGCTGGAGGTCTTGCTAAATAG | GGCTATACACCTGCACCAGAACAAG | 69.000 | 0.874 | pass |
| shared:PC10@intercept:L05 | PC10@intercept | 0.108 | A | GTTCTACGGAGTACCTGTCACCTCA | GTTCTACGGAGTACCTGTCACCTCC | GGCGCAGTACTTCTTGATGAAAGCT | 79.000 | 0.824 | pass |
| shared:PC1@ilr1:L05 | PC1@ilr1 | 0.102 | A | GGCCTACAGCTCCCAGCAGC | GGCCTACAGCTCCCAGCAGA | CCACCAGAGTATCATGGGTTGGTCA | 81.000 | 0.615 | fail |
| all:PC2@slope:L02 | PC2@slope | 0.434 | B | AAGTGCTTGAACAAAATATGAGTTGGATTT | AAGTGCTTGAACAAAATATGAGTTGGATTA | AAGCTTGTGACGATGGGAGTTCAA | 145.000 | 0.998 | fail |
| all:PC2@slope:L03 | PC2@slope | 0.347 | B | GAACCCACCATGCAAAATGTCAAGGTC | GAACCCACCATGCAAAATGTCAAGGTT | TCAGGTCTGCCCACTGCACC | 116.000 | 0.967 | pass |
| all:PC9@ilr2:L01 | PC9@ilr2 | 0.334 | B | ATGACATTAATTCTAACAATGCAATGCGGT | ATGACATTAATTCTAACAATGCAATGCGGC | AGTCCGGCTGTGCATATGAAATGAC | 150.000 | 0.616 | pass |
| all:PC10@ilr1:L01 | PC10@ilr1 | 0.250 | B | GTTGTTATGTATTCTGCTATTTAAAGCAGT | GTTGTTATGTATTCTGCTATTTAAAGCAGC | AGGGACTTGGAAAGAGTATTTCTCT | 136.000 | 0.760 | fail |
| shared:PC10@ilr1:L01 | PC10@ilr1 | 0.250 | B | GTTGTTATGTATTCTGCTATTTAAAGCAGT | GTTGTTATGTATTCTGCTATTTAAAGCAGC | AGGGACTTGGAAAGAGTATTTCTCT | 136.000 | 0.760 | fail |
| shared:PC1@ilr1:L10 | PC1@ilr1 | 0.238 | B | TACAAACAGTAAATTCCAAGCTGT | TACAAACAGTAAATTCCAAGCTGC | TGCACTTGAATTTGGTTACAACTTG | 58.000 | 0.778 | pass |
| all:PC2@intercept:L02 | PC2@intercept | 0.222 | B | TAGCTCAGGGGTCTCTGAAATTTTAAAA | TAGCTCAGGGGTCTCTGAAATTTTAAAG | CCCATTTCAGTGAACACTCACATAG | 75.000 | 0.872 | fail |
| all:PC2@slope:L07 | PC2@slope | 0.222 | B | TAGCTCAGGGGTCTCTGAAATTTTAAAA | TAGCTCAGGGGTCTCTGAAATTTTAAAG | CCCATTTCAGTGAACACTCACATAG | 75.000 | 0.872 | fail |
| all:PC2@slope:L01 | PC2@slope | 0.221 | B | ACTCATGATCATGGGGTATTTGTATTGCAT | ACTCATGATCATGGGGTATTTGTATTGCAC | GTCCGCCGAATGCCATTTCCA | 135.000 | 0.625 | fail |
| all:PC10@ilr2:L02 | PC10@ilr2 | 0.217 | B | GGGTGACATCTTATTTTATTCGATTGCAGC | GGGTGACATCTTATTTTATTCGATTGCAGA | TCCATATGCTTGAGCTTTAGTCCCT | 83.000 | 0.995 | pass |
| shared:PC2@ilr2:L01 | PC2@ilr2 | 0.185 | B | AATATGATGTGGCTTAAATTGCAGGCAGA | AATATGATGTGGCTTAAATTGCAGGCAGC | ACTGGAAAGTGGCTTTCAGGCTGA | 62.000 | 0.996 | fail |
| all:PC2@slope:L08 | PC2@slope | 0.162 | B | CAAATTGAGGACTCCACGCTGA | CAAATTGAGGACTCCACGCTGC | AGGAAGTAATGCTTTGTTGCCAGAG | 139.000 | 0.992 | pass |
| shared:PC1@ilr1:L01 | PC1@ilr1 | 0.162 | B | CAAATTGAGGACTCCACGCTGA | CAAATTGAGGACTCCACGCTGC | AGGAAGTAATGCTTTGTTGCCAGAG | 139.000 | 0.992 | pass |
| all:PC14@ilr1:L01 | PC14@ilr1 | 0.155 | B | TGCATTAAAGTGAACAATACTTACCATCTG | TGCATTAAAGTGAACAATACTTACCATCTT | CTGCATATGCTGCCTCAGGTATTT | 88.000 | 0.968 | fail |
| shared:PC14@ilr1:L01 | PC14@ilr1 | 0.155 | B | TGCATTAAAGTGAACAATACTTACCATCTG | TGCATTAAAGTGAACAATACTTACCATCTT | CTGCATATGCTGCCTCAGGTATTT | 88.000 | 0.968 | fail |
| all:PC7@ilr1:L02 | PC7@ilr1 | 0.151 | B | GGTGTTGGGCCAACAGCTTCATCC | GGTGTTGGGCCAACAGCTTCATCT | ACAACCGTAAGACGCAAGACGCAAA | 121.000 | 0.633 | fail |
| shared:PC7@ilr1:L01 | PC7@ilr1 | 0.151 | B | GGTGTTGGGCCAACAGCTTCATCC | GGTGTTGGGCCAACAGCTTCATCT | ACAACCGTAAGACGCAAGACGCAAA | 121.000 | 0.633 | fail |
| all:PC11@ilr2:L01 | PC11@ilr2 | 0.148 | B | ATGCTCTTACCTAGATCAACCAGTCTTGTA | ATGCTCTTACCTAGATCAACCAGTCTTGTG | ACGAGAGTGTGACATTATGGGCCT | 137.000 | 0.973 | fail |
| shared:PC11@ilr2:L01 | PC11@ilr2 | 0.148 | B | ATGCTCTTACCTAGATCAACCAGTCTTGTA | ATGCTCTTACCTAGATCAACCAGTCTTGTG | ACGAGAGTGTGACATTATGGGCCT | 137.000 | 0.973 | fail |
| all:PC5@ilr2:L01 | PC5@ilr2 | 0.130 | B | AGCCCTTTGAGCCTGACACATGATTAATGT | AGCCCTTTGAGCCTGACACATGATTAATGC | GAGTTCAATCCTTGCTGCTCCCAGT | 124.000 | 0.813 | fail |
| shared:PC5@ilr2:L01 | PC5@ilr2 | 0.130 | B | AGCCCTTTGAGCCTGACACATGATTAATGT | AGCCCTTTGAGCCTGACACATGATTAATGC | GAGTTCAATCCTTGCTGCTCCCAGT | 124.000 | 0.813 | fail |
| all:PC13@ilr1:L01 | PC13@ilr1 | 0.120 | B | TAGGATCAAGTGCGTAGAAACTTGCAGC | TAGGATCAAGTGCGTAGAAACTTGCAGA | GATCACGGATGGGTGGTGTGCAAT | 129.000 | 0.996 | pass |
| all:PC1@ilr2:L01 | PC1@ilr2 | 0.119 | B | GAGCGCGACCGCTGGCATT | GAGCGCGACCGCTGGCATC | ACGAGCCTCTCGGTTTCCAATGT | 93.000 | 0.633 | fail |
| shared:PC1@ilr2:L01 | PC1@ilr2 | 0.119 | B | GAGCGCGACCGCTGGCATT | GAGCGCGACCGCTGGCATC | ACGAGCCTCTCGGTTTCCAATGT | 93.000 | 0.633 | fail |
| shared:PC10@intercept:L07 | PC10@intercept | 0.116 | B | GCAGAGGAAGAGGAAGATGCAGC | GCAGAGGAAGAGGAAGATGCAGT | ATCAATTGTTCAAAGGGACATGCCC | 121.000 | 0.812 | pass |
| all:PC4@ilr2:L01 | PC4@ilr2 | 0.094 | B | GACGCTGGTCGGAGTTTGGTTAACG | GACGCTGGTCGGAGTTTGGTTAACA | AGTCCCAAACGCTTCTTTCGCAAA | 141.000 | 0.634 | pass |
| shared:PC1@ilr1:L07 | PC1@ilr1 | 0.069 | B | TAGTGGTTGTCTACCACTTACATATTTT | TAGTGGTTGTCTACCACTTACATATTTC | AGGCACTGCAGCTACTGGATAG | 1559.000 | 0.890 | fail |
| all:PC16@ilr2:L01 | PC16@ilr2 | 0.067 | B | GTTATTTCAGAATGTGGTCTCCTATTTGAA | GTTATTTCAGAATGTGGTCTCCTATTTGAG | CCCTTCCTTCTTCTCCTCAATCGTG | 136.000 | 0.865 | pass |
| shared:PC16@ilr2:L01 | PC16@ilr2 | 0.067 | B | GTTATTTCAGAATGTGGTCTCCTATTTGAA | GTTATTTCAGAATGTGGTCTCCTATTTGAG | CCCTTCCTTCTTCTCCTCAATCGTG | 136.000 | 0.865 | pass |
| all:PC2@intercept:L01 | PC2@intercept | 0.065 | B | TGAGAAATGATTTCGAAGAATGGATTTCTG | TGAGAAATGATTTCGAAGAATGGATTTCTA | ACATAGACTGCATCATAACAGCACA | 138.000 | 0.615 | fail |
| all:PC2@slope:L06 | PC2@slope | 0.062 | B | CTTTCGCATTTTGAAGCATACAATGCAGT | CTTTCGCATTTTGAAGCATACAATGCAGC | ACCGAAAGCACTAATGTTTCCCTCT | 99.000 | 0.813 | fail |
| all:PC12@ilr1:L01 | PC12@ilr1 | 0.059 | B | ATCTCTGACTTGAAGGGAAATTAATACTTT | ATCTCTGACTTGAAGGGAAATTAATACTTG | GGACCCATCTTCAAACCAGTACCAC | 139.000 | 0.961 | pass |
| shared:PC12@ilr1:L01 | PC12@ilr1 | 0.059 | B | ATCTCTGACTTGAAGGGAAATTAATACTTT | ATCTCTGACTTGAAGGGAAATTAATACTTG | GGACCCATCTTCAAACCAGTACCAC | 139.000 | 0.961 | pass |
| all:PC4@ilr1:L01 | PC4@ilr1 | 0.059 | B | CTCACTCAAGGATTCATCAGGGAACTG | CTCACTCAAGGATTCATCAGGGAACTA | GCTCCACTCATTCAAAGGCAACAGT | 148.000 | 0.972 | pass |
| shared:PC4@ilr1:L01 | PC4@ilr1 | 0.059 | B | CTCACTCAAGGATTCATCAGGGAACTG | CTCACTCAAGGATTCATCAGGGAACTA | GCTCCACTCATTCAAAGGCAACAGT | 148.000 | 0.972 | pass |
| all:PC13@ilr2:L01 | PC13@ilr2 | 0.058 | B | CAGCTCTGTTATGTAAACTGATTTTGTAT | CAGCTCTGTTATGTAAACTGATTTTGTAG | CATCGTCATGAATGGCAATGAGC | 144.000 | 0.926 | pass |
| all:PC6@intercept:L01 | PC6@intercept | 0.056 | B | GAACGCGAAGATTTAAAATGGTAGGGTATC | GAACGCGAAGATTTAAAATGGTAGGGTATT | ACGCATCTTCTATGGCCATTTCAGT | 150.000 | 0.967 | fail |
| all:PC17@ilr1:L01 | PC17@ilr1 | 0.050 | B | ACTCTTCCTGACTATGCAGCTTCCACC | ACTCTTCCTGACTATGCAGCTTCCACT | GAAGCTCCTGGCTGAGAAGACGAA | 60.000 | 0.633 | pass |
| shared:PC10@intercept:L04 | PC10@intercept | 0.048 | B | CCTACCAATCGAGCTTTCATCAAGAAGTT | CCTACCAATCGAGCTTTCATCAAGAAGTA | GGTGGCGGTGCGTCTGTTG | 110.000 | 0.999 | pass |
| all:PC10@slope:L01 | PC10@slope | 0.046 | B | AATACCATAATAGGACGCTTAAATCAAAC | AATACCATAATAGGACGCTTAAATCAAAA | GCTATGCACATTTGTCTTGGGAAGT | 115.000 | 0.858 | pass |
| all:PC10@intercept:L02 | PC10@intercept | 0.462 | A | CTGTCTCAGTGTTCTGACATTGAAGAG | CTGTCTCAGTGTTCTGACATTGAAGAT | AGTGTTGGAGAGCTCAAATGAACGG | 84.000 | 0.946 | fail |
| all:PC10@ilr1:L03 | PC10@ilr1 | 0.333 | A | AACGCATGCAAAGTTGAATAAACGTCA | AACGCATGCAAAGTTGAATAAACGTCG | CACCAGCTCAGACTTTCAGACGC | 85.000 | 0.630 | fail |
| all:PC6@slope:L02 | PC6@slope | 0.297 | A | AGCCTTAAGCAACATAAACACTACCTA | AGCCTTAAGCAACATAAACACTACCTT | ACAAGTACGTATGTTCAAGCTGCCA | 79.000 | 0.562 | fail |
| all:PC6@ilr2:L02 | PC6@ilr2 | 0.277 | A | GAAGAAGATGGAGCTGGAACGA | GAAGAAGATGGAGCTGGAACGG | CAGCTGCTTCACCATCTTCCTCA | 89.000 | 0.927 | pass |
| shared:PC10@intercept:L03 | PC10@intercept | 0.223 | A | CTCGGGAGCAGATGGAGCAGC | CTCGGGAGCAGATGGAGCAGA | TCATCCCTCAAGCCACTGATCGTG | 85.000 | 0.995 | fail |
| all:PC6@slope:L01 | PC6@slope | 0.192 | A | CTTATCAAGAACGAGTGAAAGTGAAGC | CTTATCAAGAACGAGTGAAAGTGAAGA | AGACAAAGGCAAGGAATTGGTTGCT | 84.000 | 0.982 | pass |
| shared:PC6@slope:L01 | PC6@slope | 0.192 | A | CTTATCAAGAACGAGTGAAAGTGAAGC | CTTATCAAGAACGAGTGAAAGTGAAGA | AGACAAAGGCAAGGAATTGGTTGCT | 84.000 | 0.982 | pass |
| all:PC1@ilr2:L02 | PC1@ilr2 | 0.191 | A | AGACAACCCTCTGTTTGAGCTGT | AGACAACCCTCTGTTTGAGCTGC | GGGCTTTGAGTCAGCTCTGCATAAT | 104.000 | 0.811 | pass |
| all:PC1@ilr1:L02 | PC1@ilr1 | 0.136 | A | TTTGTTTCCCTTTCGCAGCCTC | TTTGTTTCCCTTTCGCAGCCTT | CCGCTTTCAGATTCAGGGCACT | 93.000 | 0.965 | pass |
| all:PC10@ilr1:L02 | PC10@ilr1 | 0.114 | A | TAGACATGACTATCTTTGCTCGTTGTG | TAGACATGACTATCTTTGCTCGTTGTT | TCACGCCTTGTTGAACGCCC | 86.000 | 0.973 | pass |
| shared:PC10@ilr1:L02 | PC10@ilr1 | 0.114 | A | TAGACATGACTATCTTTGCTCGTTGTG | TAGACATGACTATCTTTGCTCGTTGTT | TCACGCCTTGTTGAACGCCC | 86.000 | 0.973 | pass |
| all:PC8@intercept:L01 | PC8@intercept | 0.088 | A | TGAATGAACCGCCAGTGATAGAAGCTT | TGAATGAACCGCCAGTGATAGAAGCTG | CAAGTTGGCCACGTGAAACTGTGA | 68.000 | 0.974 | pass |
| all:PC9@slope:L01 | PC9@slope | 0.088 | A | TGAATGAACCGCCAGTGATAGAAGCTT | TGAATGAACCGCCAGTGATAGAAGCTG | CAAGTTGGCCACGTGAAACTGTGA | 68.000 | 0.974 | pass |
| shared:PC8@intercept:L01 | PC8@intercept | 0.088 | A | TGAATGAACCGCCAGTGATAGAAGCTT | TGAATGAACCGCCAGTGATAGAAGCTG | CAAGTTGGCCACGTGAAACTGTGA | 68.000 | 0.974 | pass |
| shared:PC9@slope:L01 | PC9@slope | 0.088 | A | TGAATGAACCGCCAGTGATAGAAGCTT | TGAATGAACCGCCAGTGATAGAAGCTG | CAAGTTGGCCACGTGAAACTGTGA | 68.000 | 0.974 | pass |
| all:PC2@ilr1:L01 | PC2@ilr1 | 0.081 | A | TTTCTAGTCACGAATATCTGATGCTGA | TTTCTAGTCACGAATATCTGATGCTGC | TGTACCTTGATGTTTGGGTGAGTCA | 108.000 | 0.989 | fail |
| all:PC1@slope:L01 | PC1@slope | 0.080 | A | TGCGCTAAAGTTATCCTTCCATGGAAA | TGCGCTAAAGTTATCCTTCCATGGAAG | CAGCCACTAAGCCTTCAATCTCTGG | 80.000 | 0.874 | fail |
| all:PC4@intercept:L01 | PC4@intercept | 0.080 | A | CCATCTACGTCATCATGAGATAATCCA | CCATCTACGTCATCATGAGATAATCCG | TCAGGGTGTTGGCAATACACTCAAA | 81.000 | 0.548 | fail |
| all:PC4@slope:L01 | PC4@slope | 0.080 | A | CCATCTACGTCATCATGAGATAATCCA | CCATCTACGTCATCATGAGATAATCCG | TCAGGGTGTTGGCAATACACTCAAA | 81.000 | 0.548 | fail |
| all:PC8@intercept:L02 | PC8@intercept | 0.080 | A | TCAGAAGTGATTTCGATTTGCCTATTC | TCAGAAGTGATTTCGATTTGCCTATTG | CCTCTTGACATCCTCAAGGCTAACA | 110.000 | 0.992 | fail |
| shared:PC1@slope:L01 | PC1@slope | 0.080 | A | TGCGCTAAAGTTATCCTTCCATGGAAA | TGCGCTAAAGTTATCCTTCCATGGAAG | CAGCCACTAAGCCTTCAATCTCTGG | 80.000 | 0.874 | fail |
| shared:PC8@intercept:L02 | PC8@intercept | 0.080 | A | TCAGAAGTGATTTCGATTTGCCTATTC | TCAGAAGTGATTTCGATTTGCCTATTG | CCTCTTGACATCCTCAAGGCTAACA | 110.000 | 0.992 | fail |
| all:PC10@intercept:L01 | PC10@intercept | 0.076 | A | AGACTGGACTTTGATTTCTGCCTTCTG | AGACTGGACTTTGATTTCTGCCTTCTT | TGACCAACTAGCCCTAAACAACACA | 88.000 | 0.632 | pass |
| shared:PC10@intercept:L08 | PC10@intercept | 0.076 | A | AGACTGGACTTTGATTTCTGCCTTCTG | AGACTGGACTTTGATTTCTGCCTTCTT | TGACCAACTAGCCCTAAACAACACA | 88.000 | 0.632 | pass |
| shared:PC10@intercept:L06 | PC10@intercept | 0.076 | A | TGTGCAGCCTAAGGCACCCA | TGTGCAGCCTAAGGCACCCC | CGGGCCAATTGTGTTCGGAGTTG | 67.000 | 0.825 | fail |
| all:PC4@slope:L02 | PC4@slope | 0.069 | A | GCTTGGTTCTTCAGTTGCAGACCTAGT | GCTTGGTTCTTCAGTTGCAGACCTAGA | TACATGGAGGAGAAGCACAAGGCG | 77.000 | 0.999 | pass |
| shared:PC6@slope:L03 | PC6@slope | 0.068 | A | AGCAGGGAAGGCTTTAAGTTCACAAC | AGCAGGGAAGGCTTTAAGTTCACAAA | GGTCCTTTGTTTGAGGAAGGTGCTC | 100.000 | 0.884 | pass |
| all:PC2@slope:L10 | PC2@slope | 0.065 | A | TTCATCCGACATTGAATGTGAGCTGAG | TTCATCCGACATTGAATGTGAGCTGAA | ACATTCCTGCCCGTTTGCCTTT | 87.000 | 0.874 | fail |
| all:PC3@ilr2:L01 | PC3@ilr2 | 0.053 | A | GATTTCGATTTCGGGAAGGACAATGAA | GATTTCGATTTCGGGAAGGACAATGAC | CCCGCCTTCTGGTACTCCTCAA | 86.000 | 0.884 | pass |
| shared:PC10@intercept:L02 | PC10@intercept | 0.053 | A | GATTTCGATTTCGGGAAGGACAATGAA | GATTTCGATTTCGGGAAGGACAATGAC | CCCGCCTTCTGGTACTCCTCAA | 86.000 | 0.884 | pass |
| shared:PC1@ilr1:L02 | PC1@ilr1 | 0.053 | A | GATTTCGATTTCGGGAAGGACAATGAA | GATTTCGATTTCGGGAAGGACAATGAC | CCCGCCTTCTGGTACTCCTCAA | 86.000 | 0.884 | pass |
| shared:PC3@ilr2:L01 | PC3@ilr2 | 0.053 | A | GATTTCGATTTCGGGAAGGACAATGAA | GATTTCGATTTCGGGAAGGACAATGAC | CCCGCCTTCTGGTACTCCTCAA | 86.000 | 0.884 | pass |
| shared:PC10@intercept:L09 | PC10@intercept | 0.046 | A | CATGTGTTACCAAGCATGTGGC | CATGTGTTACCAAGCATGTGGT | TTTCAAGGTGCAAACCAGTTACCTT | 111.000 | 0.801 | fail |

## In-silico PCR

- One product on each matching allele: **86/86** designed assays (100.0%).
- REF product but no ALT product: **0**.
- AS pair matches the allele base at its 3' terminus: **86/86**.
- Assays with an unblocked cross-allele product: **67** (flagged, not repaired).
- A design whose ALT template did not amplify is retained but flagged: the
  assay may still genotype if the ALT primer needs re-placement; the digital
  panel does not silently repair it.
- An unblocked cross-allele product means the in-silico assay does not
  demonstrate discrimination at that locus; it is a wet-lab risk, not a
  pass.

## Off-target scan (`Wm82.a2.v1`, bowtie)

- Assays scanned: **86**; primers with `hits > 1`: **102**.
- Maximum hits for one primer: **1000**.
- The scan is against a2, not a4, and against one cultivar.  It is the
  ADR-approved digital screen, not a substitute for the second-cultivar
  scan that remains outstanding.

## Power

Per-locus power uses the table MAF and a fixed allele-frequency difference.
It is a sensitivity grid, not a claim that the true effect equals that
difference: the GWAS `effect` is in phenotype SD units, not AF.

| n per group | delta AF | loci with power >= 0.80 |
| --- | --- | --- |
| 96 | 0.15 | 0/101 |
| 96 | 0.20 | 0/101 |
| 288 | 0.15 | 63/101 |
| 288 | 0.20 | 101/101 |

- MAF range: **0.046–0.462** (median 0.114).
- Power range at n=288, delta 0.20: **0.911–1.000**.
- The pilot (96/group) clears power 0.80 at no locus under this Bonferroni
  threshold; the confirmatory stage (288/group) reaches it for 63 loci at
  delta AF 0.15 and all 101 at 0.20.  Power is reported per locus, never as
  a panel average.

## Claims provenance

`claims.csv` has one row per claim and the T2 fields on every row.  A claim
whose locus `marker_crate()` can design takes its row from
`marker_patent_markers()`; a locus the crate cannot design has no API row
and keeps the valid lead-row default.

- Rows from the crate API: **46**; rows kept as lead-row default: **55**.
- Claims with `target_source = linked`: **0**.
- All rows record `target_source = lead`; `linked_from`, `linkage_r2`,
  `distance_bp`, `search_ring_bp` and `linked_reason` are `NA` because each
  crate run supplied only the lead as a candidate.  That is the valid
  lead-row shape enforced by `locus_claims_validate()`, not a missing field.

## Limitations

- **No wet validation.**  This is a digital panel.  The ADR defers
  laboratory work to the operator and the T1 design-yield sprint.
- **No measured LD.**  The r2 < 0.2 selection criterion is unverified
  beyond duplicate index SNPs; the input table carries no genotypes.
- **Window design.**  Each assay was designed on a 4 kb a4 window, not the
  whole chromosome.  Off-target screening used the a2 genome, as approved.
- **MAF source.**  MAF comes from the digital GWAS table, not from
  GmHapMap as the ADR's Tier-A wording assumes; the two are not
  interchangeable and the mismatch is recorded here.
- **Primer tails.**  Tailed sequences are reported for ordering context but
  were not checked against a fluorophore/quencher vendor lot.
- **Design ceiling.**  The yield is low, consistent with the T1 bench.  A
  failed design is a documented outcome, not a removed locus.
- **Crate profile.**  `marker_crate()` designs with the package defaults,
  so the 40 loci that only designed under `plant_m` have no API claim row.
  Their rows are the lead-row default, marked in `provenance_source`.

## Reproduce

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic
Rscript dev/validation-panel-2026-12-01.R --cores 14
Rscript dev/validation-panel-report.R
```

## Files

- `docs/metrics/validation-panel-2026-12-01/loci.csv` — one row per claim, including primers, PCR, power and tier.
- `docs/metrics/validation-panel-2026-12-01/claims.csv` — T2 provenance row per claim.
- `docs/metrics/validation-panel-2026-12-01/power.csv` — per-locus power grid.
- `docs/metrics/validation-panel-2026-12-01/specificity-a2.csv` — per-primer a2 hits.
- `docs/metrics/validation-panel-2026-12-01/summary.json` — machine-readable counts.

