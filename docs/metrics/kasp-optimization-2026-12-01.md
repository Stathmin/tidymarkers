# 2026-12-01 — KASP design moved at the algorithm, not the threshold (T1c)

Status: accepted. Companion data: `kasp-optimization-2026-12-01.csv` (360
rows = 6 settings × the same 60 SNPs), `kasp-optimization-2026-12-01.oracle.csv`
(one row per SNP: the best band any of the six settings reached) and
`kasp-optimization-2026-12-01-plantx.csv` (the counterfactual probe).

This is T1c. T1b measured the yield at the package defaults (4 of 60, 6.7%) and
with the defended `plant_m` profile (9 of 60, 15%), and named three designer
defects. T1c fixes two of them in the designer — the beam over AS placements and
the COM GC window — and rejects the third fix after measuring it (clamping the
AS candidate search dooms a reportable medium design). No specificity row moved.
The target 80–90% is **not** reached on random GmHapMap SNPs; the counterfactual
section gives the measured reason and what would change the class of the
remaining loci.

## The designer changes, and the one that was rejected

1. **The greedy AS pick made the pair gate unsatisfiable.** The AS picker ranks
   one placement by its own margins. When that placement's Tm sits at the top of
   the AS window, no common primer in the allowed lengths can reach
   `COM Tm >= AS Tm`, and the pair stage dooms although the second-ranked
   placement pairs. The pair stage now walks the ranked survivors
   (`KASP_AS_BEAM = 3L`): every placement is graded by the same ladder, the
   first winner is kept, and a placement whose COM search aborts is skipped.
   This is a beam, not a lowered gate.
2. **The COM primer was designed in a textbook window, not the profile's.** The
   call into `design_common_primers()` had no `min_gc`/`max_gc`, so it always
   searched 0.40–0.60 even when the profile widened the AS window and
   `limits$gc`. At-rich soybean flanks then died at the COM stage for no
   physical reason. The window is now the caller's, clamped to `limits$gc`
   (`clamp_gc()`); a COM outside that window cannot pass its own GC row, so
   designing it only lets it displace a usable primer.
3. **Rejected: clamping the AS candidate search to the acceptance window.** A
   scheme window wider than `KASP_LIMITS$gc` can design an AS primer that the
   acceptance table then rejects as `AS GC`; the obvious fix is not to design
   it. Measured cost: the clamp buys one default pass (`6:16409397`, whose AS is
   forced from 0.385 GC up to the 0.40 floor) but deletes the out-of-window
   placement that is a locus's only pair-able one. On the batch fixture
   (`snp_fixture(600L, seed = 2L)`, locus 260) the design was a legitimate
   medium risk — `AS GC` reported, `COM Tm >= AS Tm` relaxed, 73 bp amplicon —
   and the clamp turned it into `marker_doomed` ("No candidate assay survived
   even the relaxed constraints"), failing 15 assertions in `test-batch.R`,
   `test-linked.R` and `test-scenario-j2.R`. The AS search therefore keeps the
   caller's window; the acceptance table names an out-of-window primer instead
   of hiding it. Net measurement at the defaults: 4 pass with the wide search,
   **5 with the clamp** — one SNP, paid for with a doomed locus.
   A second attempt, trying in-window placements before the out-of-window
   winner, recovers `6:16409397` (default 5) without the doom, but at batch
   fixture locus 218 it selects a placement whose 3'-mismatch class Kwok (1990)
   does not publish: the locus then reads `unknown` instead of `built`
   (warn, relaxed `COM Tm >= AS Tm`). Also rejected; the note is in the beam
   comment so the trade is not re-litigated silently.

## What was measured

Cohort and harness are T1b's: `dev/bench-kasp-success-2026-11-30-cohort.csv`,
60 random biallelic GmHapMap SNPs with MAF ≥ 0.05, `BENCH_LOCAL=1` (10 kb slice),
`marker_design_at(scheme = "snp")`. Each setting is one row per SNP in the
companion CSV. `pass` = no acceptance row is a measured `FALSE` (a slice has no
population context, so the verdict is `usable`, ADR 0202); `fail` = at least
one measured `FALSE` or a doom. Settings: `default`, `plant_g`, `plant_l`,
`plant_m`, `plant_n`, `plant_o`; their windows are in
`dev/bench-kasp-success.R`. Specificity knobs (`min_disc`, the genome screen,
in-silico PCR, the Kwok 3' mismatch class) are identical in every setting.

| setting | before (T1b) | after (T1c) | delta | designed | fails with a measured specificity `FALSE` | median disc | median amplicon |
|---|---|---:|---:|---:|---:|---:|---:|
| `default` | 4 | 4 | 0 | 19 | 9 | 0.932 | 87 bp |
| `plant_g` | — | 9 | — | 19 | 8 | 0.932 | 88 bp |
| `plant_l` | 5 | 10 | +5 | 22 | 6 | 0.958 | 86 bp |
| `plant_m` | 9 | **15** | **+6** | 32 | 9 | 0.931 | 106 bp |
| `plant_n` | — | 14 | — | 32 | 8 | 0.936 | 126 bp |
| `plant_o` | — | 12 | — | 27 | 9 | 0.932 | 124 bp |

"before" is the T1b bench on the same cohort (`bench-t1b.csv` and
`bench-plant-m.csv`, HEAD `f94cffd0`). Per-SNP set comparison: at `plant_m`
**6 gained, 0 lost**; at `plant_l` **5 gained, 0 lost**; at `default`
**0 gained, 0 lost** (the clamp's fifth locus is the one defect 3 above gives
back).

Where the remaining 45 `plant_m` failures come from (first failing row):

| killer | n |
|---|---:|
| `No candidate assay survived even the relaxed constraints.` (pair stage) | 11 |
| `No AS primer passed the GC/Tm filter.` | 9 |
| `AS 3' mismatch base pair` (Kwok, physical) | 8 |
| `inverted repeat (arms>=4, loop<=6)` | 6 |
| `No common primer passed the filters.` | 4 |
| `No AS primer passed the homopolymer/SSR filter.` | 3 |
| `COM Tm >= AS Tm` | 2 |
| `in-silico PCR (REF 1 / ALT 0)` | 1 |
| `No AS primer survived even the relaxed constraints.` | 1 |

Nine of those 45 carry at least one measured specificity `FALSE` (8 × 3'
mismatch, 1 × in-silico PCR). They are counted as failures, never as passes:
**0 passing designs have `spec_ok = FALSE`** at any setting.

One `plant_m` pass carries a 161 bp amplicon (`6:35027352`). Its stored
acceptance row reads `[30, 170] (relaxed)`: the existing pair ladder admits it,
and the note records it rather than hiding it. The stated `plant_m` amplicon
ceiling is 150 bp; no code was changed to allow this.

## Attribution: the beam is the lever

An ablation on the same cohort with `KASP_AS_BEAM` set to 1 (everything else
identical):

| setting | beam = 1 | beam = 3 |
|---|---:|---:|
| `default` | 4 | 4 |
| `plant_m` | 8 | 15 |

The beam alone adds 7 loci at `plant_m` (+47% relative) and changes nothing at
the defaults. The COM window is not a yield lever by itself (beam = 1, `plant_m`:
8 both before and after); its measured effect is that a widened profile is no
longer silently re-clamped to 0.40–0.60. This matches T1b's finding that
lifting the AS length or `max_run` rescues nothing: the pair gate, not the
primer chemistry, was binding.

## The oracle: no window choice reaches 80–90%

The oracle takes, for each SNP, the best band any of the six settings reached.
It is the designer's measured ceiling for "choose the best window per SNP":

* oracle: **23 pass / 37 fail of 60 (38.3%)**;
* oracle pass by setting: `plant_m` 8, `plant_g` 5, `default` 4, `plant_n` 3,
  `plant_o` 2, `plant_l` 1.

So even a per-SNP choice among six defended chemistry profiles cannot design
more than 23 of 60 random loci. The 37 oracle failures are led by 17
`No AS primer passed the GC/Tm filter` (no AS placement at all in that window),
8 `No common primer`, 4 physical 3' mismatch, 3 `AS GC`, 2 in-silico PCR,
2 homopolymer, 1 pair doom.

**Selected-loci panel rate.** Restricting to the 23 loci the oracle proves
designable, a single setting does much better than on the random cohort:

| setting | panel pass | panel rate |
|---|---:|---:|
| `default` | 4 | 17.4% |
| `plant_g` | 9 | 39.1% |
| `plant_l` | 10 | 43.5% |
| `plant_m` | 15 | 65.2% |
| `plant_n` | 14 | 60.9% |
| `plant_o` | 12 | 52.2% |

At `plant_m` **15 of 23 (65.2%)** of designable loci pass. The remaining 8
design under another profile, so a panel that picks the profile per locus is
23/23 by construction — at the cost of running more than one chemistry.

## Counterfactual: where the remaining loci actually die

`plant_x` opens every chemistry window far past what Taq tolerates — GC
0.15–0.85, Tm 45–70 °C, AS 15–40 nt, COM gaps 5–400, amplicon 40–400 bp,
`max_run` 8 — while leaving every specificity row untouched. It is a probe, not
a proposed chemistry. Result: **12 pass of 60 (20.0%)**, and the yield is *not*
an expansion: 7 loci are designed that `plant_m` does not, but 10 that
`plant_m` designs are lost, so the sets are not nested and the probe is not
monotone. Only 3 of the 12 passes have an amplicon at or below the defended
150 bp (range 86–392 bp); the rest are physically unusable even though the
widened acceptance table admits them.

The 48 `plant_x` failures are 30 pair-stage dooms, 9 inverted repeats, 6
physical 3' mismatches, 2 `COM Tm >= AS Tm` and 1 COM candidate whose IUPAC
degeneracy (an `N` run) exceeded the Tm model's 4096-variant limit. The dooms,
not the AS window, dominate: once the AS/COM windows are opened this far, the
designer ranks placements that the pair ladder cannot repair, so a wider window
buys a different set of failures rather than more successes. The defensible
counterfactual is therefore the six-profile oracle (23/60), not `plant_x`: no
single window — textbook, `plant_m`, or physically absurd — reaches the target,
and the 37 oracle failures are structural (17 have no AS placement at all, 8 no
COM, 4 a physical 3' mismatch).

## Why 80–90% is not reachable here

1. **The ceiling is measured, not argued.** Six profiles, including two wider
   than `plant_m`, cover 23 of 60 loci at best (38.3%). The target would need
   more than half the cohort to change class; no window choice does.
2. **A physical floor is already visible.** 9 of 45 `plant_m` failures are
   measured specificity failures (3' mismatch, in-silico PCR). Passing them
   would mean weakening specificity, which T1c excludes. `plant_x` can only
   reduce the chemistry failures, never these.
3. **The AS anchor is the structural limit.** For 9 `plant_m` (17 at the
   oracle's best setting per SNP) loci no AS primer clears GC/Tm at any allowed
   length; for a further 11 the AS design succeeds but no COM pairing survives.
   The AS has no positional freedom — it must cover the SNP — so a random
   at-rich locus can be undesignable as a KASP assay regardless of thresholds.

## Proposal: panel design and a chemistry question, not a lower bar

* **Panel (verifiable now).** Apply the 80–90% target to *selected* loci, not
  to random SNPs: screen with `plant_m`, keep the designable loci, and validate
  those. Measured basis: 65.2% of designable loci pass at `plant_m`, 23/23
  across profiles. To obtain a panel of N validated markers, screen roughly
  2.6 N random SNPs (23/60 designable) and budget more than one profile per
  locus.
* **Chemistry (needs the bench).** The 3'-terminal mismatch and the at-rich AS
  anchor are the two physical limits. A shorter AS with a locked/LNA 3'
  terminal base, or a nested/two-step KASP, could change both; neither can be
  claimed from this repository. Until measured, `plant_m` stays the widest
  profile this note defends.
* **Do not lower specificity.** `min_disc` stays 0.5, the genome screen and
  in-silico PCR stay hard, and the Kwok class stays a measured gate. Nothing in
  T1c moves them.

## Consequences

* T1c closes as a **designer gain, not the target**: `default` 4/60 (6.7%),
  `plant_m` 15/60 (25.0%), oracle 23/60 (38.3%), selected-loci panel 15/23
  (65.2%). T1 stays open with these numbers as its ceiling.
* T3's panel is capped by designability: only ~38% of random GmHapMap SNPs have
  a KASP placement under any tested profile, so panel construction must screen
  first.
* The beam is the reusable part: any future chemistry profile (a lab-calibrated
  GC/Tm window, LNA, nested KASP) plugs into the same placement search; the
  gates do not move. Two follow-ups are named and measured, not hidden: an
  acceptance-aware AS ranking that keeps the wide search (defect 3) and a
  beam-slot order that recovers `6:16409397` without losing 218.
