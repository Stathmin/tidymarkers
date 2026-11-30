# 2026-11-30 — A validation panel for the 101 digital loci

- Date: 2026-11-30
- Status: accepted
- Closes: sprint T3 — the 101 loci are hypotheses and have no wet-lab evidence plan

## Context

The 101 loci in the queue are **digital**: every one of them was produced from
sequence plus public LD and frequency tables (`claims.tsv`,
`patent-markers.csv`), never from a genotype this project measured. T2 gave each
claim a checkable trail (`target_source`, `linked_from`, `linkage_r2`,
`distance_bp`, `search_ring_bp`, `linked_reason`), but a trail is still a
hypothesis: it says which SNP the assay reads, not that the assay works on DNA.

This record decides what a validation panel for those 101 loci looks like: which
loci are worth reading, what designs the panel, what power it can reach, how
many samples and controls it needs, and which part of the work can be done
before a laboratory is involved.

## The measured ceiling on design yield

A panel cannot be bigger than the designer can deliver. T1 measured that on 60
random biallelic GmHapMap SNPs (MAF ≥ 0.05, 10 kb slices, 2 cores; report
`dev/bench-kasp-success-2026-11-30.md`):

| setting | designed | pass | rate |
|---|---|---|---|
| package defaults | 18 | 4 | 6.7% |
| plant_k (GC .28–.75, Tm 54–66, AS 18–32, `max_run` 5) | 11 | 3 | 5.0% |
| plant_l (same, AS Tm held at 52–62) | 13 | 5 | 8.3% |

The assays that do design are good ones — median discrimination 0.93–0.97
(margin +0.43…+0.47 over the 0.5 floor), AS GC 0.37–0.41, amplicon 83–93 bp,
COM Tm 59.8–60.0 °C — and the specificity rows never failed: of every design
that had an off-target / in-silico PCR / 3' mismatch row evaluated, all passed
(10/18, 8/11, 9/13; the rest had no variant close enough to screen). Widening
the chemistry windows therefore does not weaken specificity and does not help
either.

Stratifying the same 60 loci by flank GC and by homopolymer run shows the loss is
not compositional:

| stratum | pass |
|---|---|
| flank GC ≤ 0.30 | 3/48 (6%) |
| GC 0.30–0.35 | 3/51 (6%) |
| GC 0.35–0.40 | 3/42 (7%) |
| GC > 0.40 | 3/39 (8%) |
| longest run ≥ 6 | 2/27 (7%) |
| longest run < 6 | 10/153 (7%) |

The dominant refusal at defaults is `No AS primer passed the GC/Tm filter.` (20
of 60), then `No common primer passed the filters.` (12), `AS GC` (6) and the
pair-stage doom `No candidate assay survived even the relaxed constraints.` (6).
The pair doom was traced: the AS picker commits to one high-discrimination
placement whose Tm sits at the top of the window (measured 65.5 °C), while no
common primer can reach that Tm inside 18–25 nt (max 64.6 °C), so the hard gate
`COM Tm >= AS Tm` cannot be met by any pairing.

**Consequence:** with the current designer, 101 hypotheses yield about 6–8
assays (5–8%). Pre-filtering loci by GC or homopolymer does not change that,
because the binding constraint is the code path, not the sequence.

## Decision 1 — what the panel can be now, and what it cannot

Two stages, deliberately separated:

1. **Digital validation (do now, all 101 loci).** Every locus gets a designed
   assay where the designer can produce one, plus the checks that need no DNA:
   in-silico PCR for both alleles, whole-genome off-target scan, the acceptance
   table, the discrimination margin and the T2 provenance row. A locus whose
   lead cannot be designed must arrive with a linked target, a distance, a
   search ring and a reason — otherwise it leaves the panel.
2. **Wet validation (after T1 is fixed).** Genotype concordance, amplification
   success, error rate and trait association. This stage is an operator action;
   it needs a laboratory and DNA, and the repo cannot stand in for it.

The panel is not locked to 101 wells. A locus that fails its digital checks is
*documented as failed*, not silently dropped: the panel report keeps the
denominator at 101 so the yield stays honest.

## Decision 2 — locus selection within the 101

Priority order, applied to the existing hypothesis list:

1. **Tier A — designable at package defaults and informative.** MAF ≥ 0.10 in
   GmHapMap, ≥ 3 Mb from the previous accepted locus (no LD redundancy;
   GmHapMap r² < 0.2 pairwise), the lead assay designs without widening a
   window, and its specificity rows pass. These are the first wells.
2. **Tier B — designable only after T1.** Same informativeness, but the lead
   dooms at the pair stage. Held, with the doom reason recorded, until the
   designer stops committing to one AS placement.
3. **Tier C — not designable and not worth a linked target.** No AS candidate
   at any defensible window, or a linked target with r² < 0.8. Recorded as a
   negative result; a linked claim at r² < 0.8 must not enter the panel.

One claim per locus per well: a locus that needs a linked target is one well
with `target_source = linked` and the full T2 provenance, not an extra well.

## Decision 3 — expected power

Genotyping power is a two-proportion question (allele frequency in two groups).
`power.prop.test()`, two-sided, per group:

| baseline AF | ΔAF | n=96 | n=192 | n=288 | n=384 |
|---|---|---|---|---|---|
| 0.10 | 0.15 | 0.22 | 0.65 | 0.90 | 0.98 |
| 0.10 | 0.20 | 0.49 | 0.93 | 1.00 | 1.00 |
| 0.20 | 0.15 | 0.12 | 0.42 | 0.71 | 0.88 |
| 0.20 | 0.20 | 0.32 | 0.79 | 0.96 | 1.00 |

(α = 0.05 / 101 ≈ 5 × 10⁻⁴, i.e. Bonferroni over the full hypothesis set. At
α = 0.05 the same cells are 0.79 / 0.94 / 0.65 / 0.86 at n = 96, which is the
number a pilot can quote — but the panel is 101 tests, so the Bonferroni column
is the honest one.)

Sample size needed for power 0.80 at Bonferroni: 239 per group for
p₁ = 0.10, ΔAF = 0.15; 148 for ΔAF = 0.20; 330 and 195 at p₁ = 0.20.

**Decision:** 96 individuals per group for the pilot (2 groups × 96 = 192
samples) buys 0.49 power at the most favourable cell and is only a pilot;
the confirmatory run is 288 per group, which reaches ≥ 0.90 where ΔAF = 0.15
at p₁ = 0.10 and ≥ 0.71 elsewhere. The panel report must print the power it
actually had, per locus, not one aggregate number.

## Decision 4 — controls

Field controls (wet lab, per plate):

- no-template control (one per plate, must be negative);
- two known-genotype lines per locus (one homozygous reference, one homozygous
  alternate), read as a cluster check, not as a single well;
- 10% blind duplicates (same DNA under a different label) to estimate the
  genotyping error rate — a locus whose duplicates disagree is failed, whatever
  its discrimination margin says;
- one segregating biparental family per tier-A locus when seed is available: a
  Mendelian 1:2:1 check catches a mispriming that a single plant cannot.

Digital controls (no DNA, reproducible in the repo now):

- in-silico PCR for the reference and the alternate allele (both must give one
  product, and the product must contain the SNP);
- whole-genome off-target scan against Wm82.a2.v1, plus a second cultivar when
  its assembly is public — a hit outside the amplicon is tolerated only at the
  documented mismatch count;
- acceptance table with the specificity rows unchanged (`AS 3' mismatch base
  pair`, inverted repeat, homopolymer, discriminations ≥ 0.5);
- provenance row per claim (T2 fields), including the linked-fallback reason;
- a negative control locus per run: a locus whose lead design fails on purpose,
  so the linked path is exercised and its reason is written, not assumed.

## What can be verified now and what needs a laboratory

| question | now | laboratory |
|---|---|---|
| does the assay read the intended SNP? | in-silico PCR + provenance | yes, by Sanger or KASP cluster |
| is there an off-target product? | whole-genome scan | yes, by gel/melt curve |
| is discrimination ≥ 0.5? | acceptance table (ΔTm) | yes, endpoint fluorescence |
| does the primer amplify at all? | no | yes |
| what is the genotyping error rate? | no | yes (blind duplicates) |
| is the association real? | no | yes (field trial, power table above) |
| does the linked target carry the lead? | r², distance, ring (T2) | yes, by genotyping both |

## Consequences and limits

- The panel cannot be larger than the designer: until T1 is fixed, expect 6–8
  usable assays out of 101 (measured 5–8%), so the wet stage starts with the
  tier-A wells and grows as the designer does.
- The 101 denominator stays visible. A locus lost to `No AS primer passed the
  GC/Tm filter.` is a documented refusal, not a removal.
- Power is reported per locus with the Bonferroni denominator of 101. A pilot at
  96 per group is a pilot; it does not confirm an association.
- The digital half is reproducible today (`marker_design_at()`, `marker_crate()`,
  `dev/bench-kasp-success.R`); the wet half is an operator action and is out of
  scope for this repository.
