# 2026-12-01 — The KASP ceiling on random soybean SNPs is measured, not lowered

- Date: 2026-12-01
- Status: accepted
- Closes: sprint T1 (deferred with cause), T1b, T1c

## Context

T1 asked for an 80–90% KASP design yield on 50–100 random biallelic GmHapMap
SNPs (MAF ≥ 0.05) without weakening any specificity gate. Three measurements
answer it on one fixed 60-SNP cohort:

| record | measurement | committed |
|---|---|---|
| T1 bench | 4/60 pass at package defaults (6.7%); three window sets 5.0–8.3% | `dev/bench-kasp-success-2026-11-30.md` |
| T1b autopsy | 56/60 fail; every failure has one killer; lifting one rule saves at most 10/60 (16.7%); 13 of 51 `plant_m` failures are physical | `docs/metrics/kasp-false-rejections-2026-12-01.md` |
| T1c designer | beam over ranked AS placements + the profile's COM GC window: `default` 4/60, `plant_m` 15/60 (25.0%), six-profile oracle 23/60 (38.3%), selected designable loci 15/23 (65.2%) | `docs/metrics/kasp-optimization-2026-12-01.md` |

No specificity row changed anywhere: `min_disc` stays 0.5, the genome screen and
in-silico PCR stay hard, and the Kwok 3'-terminal mismatch stays a measured gate.
No passing design in any setting has `spec_ok = FALSE`.

## Decision

1. **T1 closes as `[—]` (checked, deferred with cause).** The 80–90% target on
   *random* GmHapMap SNPs is not reachable at this chemistry. The measured
   ceiling is 38.3% (oracle over six profiles) and the physical floor is already
   visible: 9 of 45 `plant_m` failures are specificity failures, and 17 of 37
   oracle failures have no allele-specific placement at all. Reaching the target
   would require either a wet-lab-calibrated GC/Tm/amplicon profile or a new
   chemistry (LNA/locked 3' base, nested KASP); neither can be claimed from this
   repository.
2. **T1b and T1c close as `[x]`.** The autopsy and the designer change are done
   and measured; T1c's gain is the beam and the COM window, not the target.
3. **The target moves to selected loci, not random ones.** Apply 80–90% to a
   panel screened for designability (T3): at `plant_m`, 65.2% of designable loci
   pass and 23/23 pass under at least one profile. Budget ≈ 2.6 random SNPs per
   validated marker.
4. **Do not lower a specificity gate to buy yield.** A reopen of T1 requires a
   lab-calibrated profile measured on the same fixed cohort, with the
   specificity columns unchanged.

## Consequences

* The sprint queue no longer carries T1 as actionable work; the remaining
  question is a chemistry/lab decision, recorded above and in T3's panel plan.
* The beam (`KASP_AS_BEAM`) is the reusable part: any future profile plugs into
  the same placement search without moving the gates.
* Two follow-ups stay named, not hidden: an acceptance-aware AS ranking that
  keeps the wide search, and a beam-slot order that recovers `6:16409397`
  without losing fixture locus 218 (`docs/metrics/kasp-optimization-2026-12-01.md`,
  §"The designer changes").
