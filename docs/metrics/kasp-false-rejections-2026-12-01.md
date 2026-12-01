# 2026-12-01 — What rejects KASP markers on random soybean SNPs

Status: accepted. Companion data: `kasp-false-rejections-2026-12-01.csv`
(one row per SNP, 60 rows).

This is the T1b autopsy of the T1 bench. T1 measured the yield (6.7% at the
package defaults on 60 random GmHapMap SNPs); this note measures, for every
failing SNP, which single rule killed it, what the observed value was against
that rule's bar, and what happens when only that rule is lifted. The point is
to separate rules that rest on a measured physical effect from rules that
restate a design protocol, so a calibration proposal can be defended without
touching specificity.

## What was measured

* Cohort: `dev/bench-kasp-success-2026-11-30-cohort.csv`, 60 random biallelic
  GmHapMap SNPs with MAF ≥ 0.05, the same cohort as the T1 bench.
* Design: `marker_design_at(genome, snp, scheme = "snp")` on a 10 kb slice
  around each SNP (`BENCH_LOCAL=1`), package defaults, two cores.
* Script: `dev/bench-kasp-autopsy.R`. The baseline design runs first; the
  failure is attributed to the doom stage's own message or to the first
  measured `FALSE` in the acceptance table (with its `observed` and `limit`).
  The SNP is then re-designed with exactly one rule lifted, from a ladder
  ordered local-first (see the script's `ladder()`), and the first lift that
  yields a `pass`/`medium` is recorded.

A slice has no population context, so `evaluation_verdict()` is `unknown`; a
design counts as usable when no acceptance row is a measured `FALSE` (ADR
0202). Specificity rows (`off-target`, `in-silico PCR`, `3' mismatch`,
`discrimination`) are never lifted by the script: those SNPs are recorded as
`physical` and left failing.

## Unique killers at the defaults

56 of 60 SNPs fail; 4 pass (6.7%). Each failure has exactly one killer.

| killer | n | share | kind |
|---|---:|---:|---|
| `No AS primer passed the GC/Tm filter.` | 20 | 33% | AS candidate stage |
| `No common primer passed the filters.` | 12 | 20% | COM candidate stage |
| `AS GC` (observed below the 0.40 floor) | 6 | 10% | acceptance row |
| `No candidate assay survived even the relaxed constraints.` | 6 | 10% | pair stage |
| `AS 3' mismatch base pair` | 4 | 7% | acceptance row (physical) |
| `inverted repeat (arms>=4, loop<=6)` | 3 | 5% | acceptance row |
| `No AS primer passed the homopolymer/SSR filter.` | 3 | 5% | AS candidate stage |
| `in-silico PCR (REF 1 / ALT 0)` | 1 | 2% | acceptance row (physical) |
| `No AS primer survived even the relaxed constraints.` | 1 | 2% | AS ladder |

The three biggest groups (20 + 12 + 6 = 38 SNPs, 63%) die before any
specificity question is asked: no AS primer clears the GC/Tm window, or no
common primer clears its filters, or the AS primer clears design but its GC is
below the acceptance floor.

## Counterfactual: one rule lifted

The CSV carries the per-SNP result. Summary of the 56 failures:

| lift tried | rescued | tried |
|---|---:|---:|
| GC window widened to 0.25–0.80 (`as_gc`/`com_gc` limits moved with it) | 4 | 4 |
| Tm window widened to 50–70 °C | 1 | 13 |
| amplicon ceiling raised 100 → 150 bp | 1 | 1 |
| longer AS primers (18–32 nt) | 0 | 22 |
| `com_gaps` narrowed to 18:80 | 0 | 5 |
| `max_run` raised 4 → 5 | 0 | 3 |
| not lifted (physical gate) | 0 | 8 |

The `tried` column counts the last lift attempted, so a row under `as_length`
means gc, tm and as_length were each tried alone and all three failed.

**Single-lift ceiling: 10 of 60 (16.7%)**, not 80–90%. Two results matter:

1. Widening the GC window is the only lift that reliably rescues a design
   (4 of 4 attempts). The observed values are 0.360, 0.370, 0.370, 0.385
   against a `[0.4, 0.6]` bar — soybean flanks are AT-rich, and a primer at
   37–38% GC is rejected by a protocol window, not by a measured failure.
2. Longer AS primers rescue nothing (0 of 22). The AS length bar is not what
   is binding; a design that has no AS candidate at 20–27 nt has none at
   18–32 nt either. `max_run` 4 → 5 rescues nothing either (0 of 3), so the
   homopolymer bar is not a source of false rejection in this cohort.

## Rule of thumb against physical gate

"Has a named source" and "is a measured rejection boundary" are different
claims. `inst/extdata/criterion_provenance.csv` names a source for every KASP
bar; none of those sources measured the yield cost of the bar under KASP
conditions.

| rule | bar | source | what the source actually states | lift rescues |
|---|---|---|---|---|
| AS/COM GC | 0.40–0.60 | `faasa2026` (also `easykasp2025`) | protocol: "GC content should be between 40% and 60%" | 4/4 |
| AS Tm | 55–65 °C | `faasa2026` | protocol: primer Tm 57–60 °C | 1/13 |
| COM Tm | 58–63 °C | `easykasp2025` | guideline: common primer Tm +2 °C over the specific primers | 2 (as `COM Tm >= AS Tm`) |
| amplicon | 50–100 bp | `easykasp2025` | "typically range from 50 to 100 bp" | 1/1 |
| `max_run` | < 4 | `dekeyzer2026` | vendor guideline for RPA probes: "no more than three consecutive identical nucleotides" | 0/3 |
| AS length | 20–27 nt | `faasa2026` | protocol: 18–30 nt | 0/22 |
| `com_gaps` | 18:80 | package assumption | design grid, no source | 0/5 |
| discrimination | ≥ 0.5 | package assumption | ranking bar, not a physical constant | — |
| 3' mismatch class | Kwok severity | `kwok1990` | measured: A:G/G:A/C:C ≈ 100-fold yield loss | never lifted |
| off-target / in-silico PCR | exact-hit count | measured on the genome | a second product is a failed assay | never lifted |
| inverted repeat | arms ≥ 4, loop ≤ 6 | `santalucia1998` (method only) | the dG is physical; the arm/loop counts are a package bar | never lifted |

The Tm rows need one more caveat: `mm2020` supplies 4096 measured 19-mer
duplex Tm, and the package's `primer_tm()` reproduces their ranking (r 0.958)
but reads ~16.9 °C low at that paper's salt. A bar stated in °C is therefore a
bar on the model, not on a reaction. That is a reason to move a Tm window with
the model in a documented profile, not a reason to call the bar physical.

## Calibrated thresholds proposed

A single "plant" profile, chemistry only, specificity untouched:

| knob | package default | proposed | why |
|---|---|---|---|
| AS/COM GC | 0.40–0.60 | 0.30–0.70 | soybean flanks are AT-rich; the 40% floor is a protocol statement, and every rescue in the counterfactual came from lifting it |
| AS Tm | 55–65 °C | 52–64 °C | keep the window below the COM ceiling so `COM Tm >= AS Tm` stays satisfiable |
| COM Tm | 58–63 °C | 55–66 °C | same, with `easykasp2025`'s +2 °C delta preserved as `>=` |
| amplicon | 50–100 bp | 50–150 bp | the 100 bp figure is "typical", and the median designed amplicon in this cohort is 111 bp |
| `max_run` | < 4 | 5 | *measured to rescue nothing here*; proposed only for AT-rich flanks, and explicitly unvalidated |
| AS length | 20–27 nt | 18–30 nt | `faasa2026`'s stated window; rescues nothing on this cohort |
| `min_disc` | 0.5 | 0.5 | unchanged |
| 3' mismatch, off-target, in-silico PCR | unchanged | unchanged | physical |

Bench re-check with this profile (`dev/bench-kasp-success.R`, setting
`plant_m`, same 60-SNP cohort, slice):

| setting | pass | medium | fail | rate | designed | median disc | median margin | median amplicon |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| default | 4 | 0 | 56 | 6.7% | 18 | 0.936 | +0.436 | 92 bp |
| plant_m | 9 | 0 | 51 | 15.0% | 24 | 0.935 | +0.435 | 111 bp |

Specificity did not fall: all 9 passing designs have `spec_ok = TRUE`, and the
7 designs whose specificity row is a measured `FALSE` are counted as failures,
not passes. What the wider chemistry does is move the failure mix toward
physics: inverted repeats rise from 3 to 7 and 3'-mismatch failures from 4 to
6, because a wider candidate pool now reaches primers the narrow window never
produced.

## Why 80–90% is not reachable on this cohort

1. **The rejection is combinatorial, not a single bar.** Of the 20 SNPs that
   have no AS candidate, 19 survive no single lift at all (gc, tm and
   as_length each tried alone). They are AT-rich loci that need several bars
   moved at once, and each move that widens chemistry adds candidates that
   then fail a physical row.
2. **A physical floor appears as soon as chemistry opens.** At the defaults
   already 8 of 60 SNPs fail a physical row (4 Kwok 3'-mismatch, 3 inverted
   repeat, 1 in-silico PCR product). With `plant_m` that becomes 13 of 51.
   Those are not false rejections: a 3'-terminal A:G mismatch measurably costs
   ~100-fold yield (`kwok1990`), and a second PCR product is a wrong assay.
3. **The pair gate is a hard constraint the picker cannot see.** The AS picker
   ranks one row by discrimination; when that row sits at the top of the Tm
   window, no common primer in 18–25 nt can reach `COM Tm >= AS Tm`, and the
   pair stage dooms (19 pair dooms under `plant_m`). Capping the AS window
   (52–64 °C) recovers some, not all.

## What can be checked now, and what needs a laboratory

Verifiable in this repository: every bar's provenance and wording (above); the
in-silico PCR and whole-genome off-target screen; the acceptance rows and
their observed values; the counterfactual table; the yield of any proposed
profile on a fixed cohort.

Needs a laboratory: whether a 30–38% GC primer actually amplifies under KASP
conditions, whether a 111–150 bp KASP amplicon still gives clean endpoint
fluorescence, whether a 4-base homopolymer in a soybean flank matters, and
whether a Kwok "minimal effect" class is still usable at KASP's allele-specific
annealing temperature. Until those are measured, the GC/Tm/amplicon bars stay
labelled protocol statements, and the specificity bars stay untouched.

## Consequences

* T1 stays open: the measured ceiling with a defended, specificity-preserving
  profile is 15% on random GmHapMap SNPs, not 80–90%. Reaching the target
  requires either a wet-lab calibration of the GC/Tm/amplicon bars or a
  designer change (pair the top-N AS rows, not one greedy row); neither is a
  threshold relaxation.
* T3's panel remains capped by this yield: only the Tier A loci (which design
  at the defaults) are candidates for wet validation today.
* No specificity threshold was changed by this work. `min_disc` stays 0.5, the
  genome screen and in-silico PCR stay hard, and the 3' mismatch row stays a
  measured gate.
