# The doomed locus stays in the panel example (option A)

**Date:** 2026-12-10
**Task:** T-RD-DEBT4
**Status:** accepted (operator decision, option A)

## Decision

The panel example keeps the doomed locus as a negative example. No criterion
row is added; the published 213 (T4) and the measured criteria surface stay as
they are. The diagnosis and the illustrative rescue are documentation, shipped
panel data and one test, not a new acceptance row.

Two panel examples carry a negative locus; this record names both because the
queue row and the shipped data point at different ones:

1. **Soybean worked panel (primary diagnosis and rescue).** The AGP10 branch
   peak is a one-base indel, `Gm06:13283509 GT>G` in Wm82.a4.v1
   (`NC_038242.2:13,283,509-13,283,510`). The panel keeps it as the 529 bp
   Sanger amplicon `AMP_AGP10_branch_chr6_13.28Mb`, not as an allele-specific
   assay. The shipped KASP rescue is the proxy SNP `Gm06:13303311 G>A`
   (`KASP_AGP10_branch_chr6_13.303311Mb`), 19,802 bp away, `r2 = 0.989`.
2. **Arabidopsis example (the T-DEBT-CLEAN.4 locus).** `ENSVATH01332998`
   (Chr1:18,519,408 G>T) stays in `inst/extdata/example_targets.csv` as the
   documented exact-off-target outcome. Its historical doom is real and is not
   an inner-primer failure: the reason was `pair: Every screened pairing has a
   primer with more than one exact genome match.` The current pair-level gate
   designs it (`test-plan.R` expects `c(TRUE, TRUE)`); no LD proxy is invented
   for it because the shipped Arabidopsis example carries no linked candidate.

Changing either example would hide the failure mode the example exists to
show. The soybean indel is the one with a documented rescue, so it carries the
illustrative callout and the test that the proxy is in the shipped panel.

## Why option A

- The negative example is the evidence: a locus that cannot be converted to an
  allele-specific assay is exactly what a design panel must show next to the
  loci that can.
- The rescue already exists and was ordered: the AGP10 branch KASP set on the
  19.8 kb proxy is in `soybean_worked_panel_assays.csv` and its three oligos are
  in `soybean_worked_panel_primers.csv`. Nothing has to be invented.
- A new criterion row would change the criteria surface for a documentation
  question. The diagnosis belongs in `docs/decisions/`, not in
  `marker_criteria()`.

## Diagnosis: the soybean AGP10 indel

### Sequence facts

Measured on Wm82.a4.v1 (`GCF_000004515.6`), chromosome `NC_038242.2`
(Gm06), 301 bp template centred on the indel (`flank = 150`, `snp_i = 151`):

| Fact | Value |
| --- | --- |
| Alleles | REF `GT`, ALT `G` (one-base deletion) |
| Local sequence (-25..+25) | `GTTTGGTTGCTCTCTCGTTGGATCTGTTTTTTTTTTTGTCTTGGGTTGGAA` |
| Low-complexity motif | an 11-T homopolymer starts at template 152 (genomic 13283510), immediately after the indel; a `(CT)3` SSR is present in the same flank |
| Plus-strand 20-mers ending at the indel | GC 0.45-0.55, Tm 54.72-58.95 C |
| Minus-strand 20-mers ending at the indel | GC 0.20-0.30, Tm 47.48-50.83 C |

The indel AS screen (`design_as_primers_indel()`) returned **61** candidates
inside the KASP GC/Tm window: 60 on the plus strand and 1 on the minus strand.
All 61 fail the motif filter: the plus-strand candidates carry the `(CT)3` SSR,
and the single minus-strand candidate carries the 10-A run. The best candidates
are still not usable:

| Strand | Best candidate | Length | Tm (C) | GC | Motif verdict |
| --- | --- | --- | --- | --- | --- |
| plus | `AGGTTTGGTTGCTCTCTCGTTGGATCTGTT` | 30 | 64.82 | 0.467 | `has_repeat = TRUE` |
| minus | `CCGTGGTTTCCAACCCAAGACAAAAAAAAAAC` | 32 | 63.28 | 0.406 | `has_run = TRUE`, `has_repeat = TRUE` |

So the failure is not "no primer at all": it is that the only placements that
clear GC/Tm sit in the low-complexity flank. The minus strand is additionally
AT-rich (GC 0.20-0.30, Tm below the 55 C floor for the 20-mer scan), which is
why no inner primer passes on that strand.

### What the outer pair does

`arms_outer_pairs()` found six control pairs on the 601 bp ARMS template
(`flank = 300`): products 159, 235, 375, 311, 468 and 521 bp. The best pair is
159 bp with Tm 60.404 / 60.404 C. The outer pair therefore amplifies the
region; the failure is allele-specific inner-primer chemistry, not the
amplicon.

### The failure the code returns

| Entry point | Return |
| --- | --- |
| `design_kasp_markers(genome, indel)` | verdict `fail`, `reason_kind = "unevaluated"`, reason `No indel AS primer passed the homopolymer/SSR filter.` |
| `design_arms_marker(genome, indel)` | `NULL`, message `tetra-primer ARMS is implemented for single-base substitutions only.` |
| `design_as_primers(..., ref = "GT", alt = "G")` | error `every 'alt' allele must be as long as 'ref'` |

The KASP reason is the measured one: the indel path does build candidates, but
the 11-T/`(CT)3` filter removes every one. The ARMS path refuses the indel
before it builds an inner primer at all.

### The region is not unamplifiable or duplicated

The panel's Sanger amplicon `AMP_AGP10_branch_chr6_13.28Mb` spans
`Gm06:13,283,268-13,283,796` (529 bp). Its forward primer
`GAGGGGAGTTGTTCGACAGG` (Tm 60.0 C) and reverse primer
`CGTCCCCAGATCCCATTGAG` (Tm 59.9 C) each have one exact genome hit, and the
pair gives `genome_products = 1` on Wm82.a4.v1. This is the control that the
locus is amplifiable and unique; a different chemistry cannot fix a problem the
region does not have.

## Rescue routes

| Route | Verdict | Evidence |
| --- | --- | --- |
| LD proxy in the same block | **accepted** | `KASP_AGP10_branch_chr6_13.303311Mb` targets `Gm06:13303311 G>A`, 19,802 bp from the indel, `r2 = 0.989` (panel note and operator statement). It carries the same branch effect because 0.989 leaves 1.1% of the variance untagged; the panel ordered and worked it. |
| Shifted SNP in the same window | **already used, nothing else shipped** | The proxy *is* the shifted SNP (19.8 kb, inside the 50 kb crate window 13,278,311-13,328,311). The locus crate `AGP10_branch_chr6_13.30Mb.json` has `candidates: []`, and the panel's linkage gates are `unknown` because it carries no population variant table. A second, closer SNP would need that table; none is invented. Cost of the shift: 1.1% residual variance, 19.8 kb recombination distance, and the proxy is a G>A transition rather than the causal indel. |
| Different ARMS tail | **rejected** | A tail changes the 5' end and the Tm, not the 3' base. An indel has no single 3' base that names it; `design_arms_marker()` refuses it. |
| KASP on the indel | **rejected** | Same 3' requirement; the measured reason is `No indel AS primer passed the homopolymer/SSR filter.` |
| TaqMan/probe on the indel | **rejected as a validated route here** | A junction-spanning probe could in principle read a one-base indel, but the package has no indel TaqMan design and a 1 bp probe DeltaTm is at the noise floor; no such assay is in the shipped panel. |
| Sanger amplicon | **accepted, but not allele-specific** | The 529 bp amplicon is the direct length readout already in the panel. It reads the indel without a 3' base, which is why it is the negative example's positive control, not the rescue. |
| "No chemistry can fix" | **not the case here** | An unamplifiable or duplicated region cannot be rescued by chemistry. This region is neither: 529 bp, one exact genome product, both primers unique. The limit is the low-complexity indel and the absent discriminating 3' base. |

## Arabidopsis example (T-DEBT-CLEAN.4)

`ENSVATH01332998` remains the negative example in `marker_example()`. The
historical reason is in `docs/metrics/t-offtarget-filter-2026-12-07.md`: a
primer with a second exact genome match doomed the pair. The 2026-12-09
pair-level gate changed the outcome because the second site does not pair into
an in-window amplicon; `tests/testthat/test-plan.R` records `c(TRUE, TRUE)`.
`tests/testthat/test-invariants.R:290` is untouched (the measured fixture cell
is `c(7L, 50L)`). There is no LD proxy in the shipped Arabidopsis example, so
none is named.

## Fixtures and tests

- `inst/extdata/soybean_worked_panel_assays.csv` rows
  `AMP_AGP10_branch_chr6_13.28Mb` (indel, 529 bp Sanger) and
  `KASP_AGP10_branch_chr6_13.303311Mb` (proxy, `r2 = 0.989`, 19.8 kb).
- `inst/extdata/soybean_worked_panel_primers.csv` — two Sanger oligos and the
  three KASP oligos (FAM/HEX allele primers plus common).
- `inst/extdata/soybean_worked_panel_kasp_gates.csv` — the proxy's measured
  gate table (off-target and in-silico PCR pass; `AS GC 0.367`,
  `homopolymer 4`, and `COM Tm >= AS Tm` fail, which is why the proxy is
  reported as a rule-of-thumb compromise, not a clean set).
- `tests/testthat/test-soybean-worked-panel.R` — the proxy is in the shipped
  panel at 19,802 bp with `r2 = 0.989`; the indel returns the measured KASP
  reason and the ARMS refusal; the proxy designs `pass`.
- `vignettes/reading-results.Rmd` — the illustrative callout in the panel
  section.

## Published numbers

`marker_criteria()` is **216 rows** before and after this change;
`inst/extdata/criterion_provenance.csv` also carries 216 data rows. The
published T4 number **213 is unchanged** as a published claim; it was already
behind the 216-row surface before this task, and this task adds no row to
either table.

## Targeted tests

```sh
Rscript dev/test.R 'soybean-worked-panel'
```

The data-only proxy test always runs. The genome-backed reason test skips when
the Wm82.a4.v1 FASTA is not cached, and on this host it measured the three code
returns above (KASP `fail`, ARMS `NULL`, proxy `pass`).
