# KASP acceptance — 2026-12-05

Status: **accepted**. This file is the acceptance record for the two conditions
set on the nightly run: the Omsk 51-SNP cohort carries a full-genome indexed
verdict, and the KASP success target on the fixed 60-SNP cohort is either met in
the 80–90% band or its ceiling is proven. Both conditions hold; the split
between KASP and the opt-in gel route is recorded, not hidden.

It consolidates, and does not replace, `wave-omsk-2026-12-04.md` and
`wave-kasp-2026-12-04.md`. No measurement was rerun for this record: the two
run artifacts are re-read and checked against the tables below (hashes in
Provenance), so the nightly work is not duplicated.

## Acceptance criteria and result

| # | criterion | evidence | result |
|---|---|---|---|
| 1 | all 51 Omsk lead SNPs carry a full-genome indexed verdict, not a design-stage verdict | 51/51 rows in `final51.csv`; 0 error; every verdict in `wave-omsk-2026-12-04.md` is the indexed full-genome answer | **pass** |
| 2 | KASP success reaches 80–90% on the fixed 60-SNP cohort without weakening specificity, **or** the ceiling is proven | marker success 50/60 = 83.3% with `spec_rejections = 0`; KASP-only 20/60 = 33.3%, six-profile oracle 23/60 = 38.3%, ceiling decision recorded | **pass** (roadmap-defined mixed outcome; KASP-only stays at its measured ceiling) |

Criterion 2 is satisfied by the second branch the roadmap allows: the 80–90%
band is reached for the **marker**, not for KASP alone. 30 of the 50 successes
are the opt-in CAPS/dCAPS route (9 natural CAPS, 21 dCAPS); KASP alone remains
at 20/60. This is the outcome `W-T-KASP` specified in advance, and the KASP-only
ceiling is the one already accepted in
`docs/decisions/2026-12-01-kasp-design-ceiling.md`. No specificity threshold,
genome screen, in-silico PCR or Kwok 3'-mismatch rule was relaxed.

## Acceptance table — pass / warn / unknown / fail

| cohort / path | n | pass | warn | unknown | fail |
|---|---:|---:|---:|---:|---:|
| Omsk 51, full-genome indexed (`variants = target`) | 51 | **8** | **34** | **6** | **3** |
| KASP 60, KASP `plant_m` only | 60 | 20 | 0 | 0 | 40 |
| KASP 60, KASP + opt-in CAPS/dCAPS (marker verdict) | 60 | **50** | 0 | 0 | **10** |

Reading the columns:

- **pass** — clean at every hard gate. Omsk: design plus genome specificity.
  KASP wave: design exists and no measured specificity row is `FALSE`.
- **warn** — an assay exists but the least-bad was returned after relaxing a
  soft gate. `warn` is **not** a pass: 20 of the 34 carry a measured flag
  (14 in-silico PCR `REF 1 / ALT 0`, 13 off-target exact hits, 4 inverted
  repeat, 1 worst hairpin, overlapping), and 14 are design-gate relaxation only.
- **unknown** — the `AS 3' mismatch base pair` class the single-row fixture
  cannot grade. `unknown` is **not** a pass.
- **fail** — no design survives; for the KASP cohort these 10 loci have neither
  a KASP nor a CAPS/dCAPS marker on the slice.

## Criterion 1 — Omsk 51, full genome

`final51.csv` (machine table, 51 rows) reproduces the report exactly:
error 0, fail 3, unknown 6, warn 34, pass 8. The three failures are
`SPRING_5B_31677522_G_A` and `WINTER_6B_29158734_C_A` (no AS primer passes
GC/Tm) and `WINTER_5A_520727140_G_A` (no AS primer survives the relaxed
constraints). The six unknowns are
`WINTER_1B_458921297_G_T`, `WINTER_2A_605816479_C_A`,
`WINTER_5A_46657952_A_T`, `WINTER_5A_605970232_G_T`,
`WINTER_5A_718411602_A_T`, `WINTER_7B_664192410_T_A`.

The design-stage → full-genome shift is recorded in the wave report: 6 of the
14 mini-genome passes did not survive the genome screen and became `warn`; the
8 remaining passes are the ones listed below. Parity was measured twice: 13/13
old full-genome verdicts and 51/51 repeat verdicts were identical.

| SNP | verdict |
|---|---|
| SPRING_1B_465172677_G_C | pass |
| SPRING_1B_465340928_C_G | warn |
| SPRING_1D_417188978_T_C | warn |
| SPRING_1D_442595276_A_T | warn |
| SPRING_1D_464757634_C_T | warn |
| SPRING_2B_373008571_C_G | warn |
| SPRING_3A_730797140_G_A | pass |
| SPRING_3B_702944779_A_G | warn |
| SPRING_3B_799857214_A_T | warn |
| SPRING_4A_212827854_C_T | warn |
| SPRING_5B_31677522_G_A | fail |
| SPRING_5B_345008158_T_G | warn |
| SPRING_5D_296137809_G_A | warn |
| SPRING_6A_38897564_G_C | warn |
| SPRING_6A_615981637_C_T | warn |
| SPRING_6B_182074135_G_A | warn |
| SPRING_6B_234797336_T_G | warn |
| SPRING_6D_147714965_C_T | warn |
| SPRING_7D_488595493_C_T | warn |
| WINTER_1B_458921297_G_T | unknown |
| WINTER_1B_514954603_T_C | warn |
| WINTER_2A_14307489_G_C | warn |
| WINTER_2A_605816479_C_A | unknown |
| WINTER_2A_720281868_G_A | warn |
| WINTER_2A_769109662_A_C | warn |
| WINTER_2A_772046155_A_G | warn |
| WINTER_2B_795238489_T_C | warn |
| WINTER_2D_37541379_G_C | pass |
| WINTER_2D_608411409_C_G | warn |
| WINTER_3A_730850815_T_C | pass |
| WINTER_3B_43293045_A_G | warn |
| WINTER_4A_56948916_C_G | warn |
| WINTER_4A_612080723_A_T | warn |
| WINTER_4A_731871223_C_G | warn |
| WINTER_5A_46657952_A_T | unknown |
| WINTER_5A_501370989_G_C | pass |
| WINTER_5A_520727140_G_A | fail |
| WINTER_5A_605970232_G_T | unknown |
| WINTER_5A_709485324_G_A | warn |
| WINTER_5A_718411602_A_T | unknown |
| WINTER_5B_457620257_A_G | warn |
| WINTER_5B_623183116_C_T | warn |
| WINTER_6B_29158734_C_A | fail |
| WINTER_6B_728668709_G_C | pass |
| WINTER_6B_751320584_G_C | pass |
| WINTER_6D_495245164_A_G | warn |
| WINTER_6D_495354406_T_C | warn |
| WINTER_7A_417219450_C_T | warn |
| WINTER_7B_664192410_T_A | unknown |
| WINTER_7B_751194483_C_T | pass |
| WINTER_7D_468258641_A_G | warn |

The run used `pattern_hits_batch()` → `pattern_hits_bowtie()` over 21
per-chromosome shards of the 14.69 Gb assembly, bounded IUPAC expansion
(`IUPAC_MAX_VARIANTS = 512`, fallback to Biostrings above the cap), three
parallel locus chunks. The final count is still `specificity_bowtie()`, both
strands. See `wave-omsk-2026-12-04.md` for the engine contract and timings.

## Criterion 2 — KASP 60, success and ceiling

| measurement | rate | record |
|---|---:|---|
| package defaults | 4/60 = 6.7% | `dev/bench-kasp-success-2026-11-30.md` |
| best single-rule lift (autopsy) | 10/60 = 16.7% | `kasp-false-rejections-2026-12-01.md` |
| `plant_m`, current build | 20/60 = 33.3% | `wave-kasp-2026-12-04.md` |
| six-profile oracle (2026-12-01 build) | 23/60 = 38.3% | `kasp-optimization-2026-12-01.md` |
| designable panel under `plant_m` | 15/23 = 65.2% | `kasp-optimization-2026-12-01.md` |
| **KASP + opt-in CAPS/dCAPS** | **50/60 = 83.3%** | `wave-kasp-2026-12-04.md` |

The ten loci with no marker at all, and their killer, are:

| locus | killer |
|---|---|
| 16:1424596 C>T | no AS primer survived the relaxed constraints |
| 15:26984064 G>C | in-silico PCR REF 1 / ALT 0 |
| 19:35438205 T>C | no AS primer passed GC/Tm |
| 1:6043987 T>G | inverted repeat |
| 12:3531686 G>A | no AS primer passed GC/Tm |
| 5:26758192 T>C | no AS primer passed GC/Tm |
| 11:21964866 T>C | in-silico PCR REF 1 / ALT 0 |
| 4:48399857 A>T | no common primer passed the filters |
| 15:18982770 G>T | no AS primer passed GC/Tm |
| 12:5188227 G>T | no AS primer passed GC/Tm |

Six are the AS GC/Tm window, two the pair's in-silico product, one a primer
inverted repeat and one the common-primer filter; none has a natural or
primer-introduced restriction site at `flank = 800`. The ceiling branch is
therefore measured on all ten, not argued.

## Specificity

Unchanged on every path. `min_disc = 0.5`, the genome screen, in-silico PCR and
the Kwok 3'-terminal mismatch class were not moved. Every success in the KASP
wave has `spec_ok != FALSE` (`spec_rejections = 0`), and the Omsk indexed run
keeps `specificity_bowtie()` (both strands, count only) as the final count.
A `pass` means design plus the measured screen; a `warn` may still carry an
off-target or in-silico `FALSE` and must not be read as specific.

## Provenance

| artifact | sha256 |
|---|---|
| `/tmp/opencode/omsk/final51.csv` | `3086c153d51513280d3e5b675875b90f6118411cdc19accc2046f679a1c5b0a4` |
| `/tmp/opencode/wave-kasp-60.csv` | `169e601fcfe844b8665b2346cc21ff957d8e3de1180e022b1b4e870099530e69` |
| `/tmp/opencode/wave-kasp-60.summary.csv` | `4a217d3d86259b47a1fc0f38df9f1b37937b558e384d670b7b6d3aa32395c8e9` |

Commands are recorded in the two wave reports (`dev/omsk-kasp-repro.R` with the
bowtie base, `dev/bench-kasp-wave.R <csv> <out> 16`). The summary artifact
prints `combined_success 50`, `combined_rate 0.833`, `spec_rejections 0`.

## Limits

- **Omsk: `variants = target`.** The `*_kasp_flank150.vcf.gz` near/footprint
  tables were not available, so footprint and haplotype-dropout rows are not
  exercised. `pass` covers design plus genome specificity, not survival of the
  original near-variant screen.
- **KASP wave: 10 kb slice, not whole genome.** The CAPS product count and exact
  primer hits are slice-local; a whole-genome off-target scan was not run on
  that cohort.
- **No population layer.** The random cohort carries no haplotypes; CAPS
  restriction-site frequency/conservation is unchecked, so a CAPS `ok` is
  design + slice specificity only.
- **Stale oracle.** The 23/60 T1c oracle is from the 2026-12-01 build and 11/60
  verdicts differ; it is quoted as ceiling context only, not as a like-for-like
  current number.
- **No wet-lab validation.** No claim here is a wet-lab KASP result.
