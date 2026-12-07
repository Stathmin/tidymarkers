# T-POLYPLOID-TRAPS — wheat homeolog traps over the Omsk 51

Date: 2026-12-07. Task: sprint 2026-11-30, `T-POLYPLOID-TRAPS`.
Branch: `main` (one writer). Genome: `ASM4025681v2` (14.7 Gb, 21 chromosomes).

## Goal

A hexaploid wheat line carries A/B/D homeologs and local paralogs of every
locus. A KASP primer designed on one copy can anneal to another copy, so the
target is not the only template. This task applies the
`T-COMPETITIVE-HOMOLOGS` machinery to the 51 Omsk lead SNPs: find the competing
copies, run the archived primers against them, score binding, and update the
verdict.

Rule used here: both AS primers land on a trap → `fail`; exactly one AS primer,
or the COM alone → `warn` with the primer named; no hit → the design verdict
stands. A locus that was `pass` before and is **not** screened cannot stay
`pass` (it becomes `unknown`), so a binding primer can never hide behind a stale
`pass`.

## Method

Two stages, so a 14.7 Gb genome stays in minutes:

1. **bowtie1 seed prefilter.** The 301 bp target window (`pos ± 150`) is cut
   into 31-mers every 30 bp, both strands (20 seeds). Each per-chromosome
   bowtie1 index (`asm_CP*`, 21 shards) is queried at ≤ 3 mismatches
   (`Rbowtie::bowtie`, `norc = TRUE`, `k = 1000`). A seed with more than 50
   genome hits is a repeat and votes for nothing. Hits vote for a 301 bp window
   (start = seed position − seed offset); windows with at least two distinct
   seed votes survive, the target's own window is removed, and the shortlist is
   bounded to `2 × max_homologs`.
2. **`competitive_homologs()` confirmation.** The shortlist plus the target is
   written as a small FASTA and `competitive_homologs(target, mini,
   method = "kmer", min_identity = 0.95, max_homologs = 10)` confirms identity,
   applies overlap dedup and assigns `H1..Hn`. The pure-R k-mer engine is used
   on the shortlist, not on the whole genome: a whole-genome k-mer scan did not
   finish in 280 s for one locus, while the prefilter plus confirmation costs
   ~13 s per locus.

Primer binding uses the package's own `homolog_trap_hits(assay, traps,
max_mismatch = 2)`; it searches each primer and its reverse complement in every
trap sequence and reports the exact mismatch count and coordinates.

`cq_proxy = 2^mismatches − 1 + 2·[3'-terminal mismatch]` is a relative ΔCq
proxy in cycles (0 = no delay, 1 = one mismatch, 3 = one internal + one 3'
mismatch). For a `-`-strand hit the primer's 3' end is mismatch position 1 in
the template comparison.

## Result

- 51 of 51 loci received a homolog search. 7 loci carry 9 traps at ≥ 0.95
  identity (range 0.9601–1.0000); the other 44 have no copy at that identity.
- 19 loci were screened with real primers: 14 archived in `spring.tsv` /
  `winter.tsv`, plus 5 fresh assays from a re-design pass.
- 13 primer/trap alignments at 3 loci. Two loci `fail` because both AS primers
  bind: `WINTER_5A_718411602_A_T` and `WINTER_4A_731871223_C_G` (three tandem
  copies on `CP155605.1`). `WINTER_5B_623183116_C_T` is `warn`: only the COM
  binds.
- Final verdicts: 4 `pass`, 34 `warn`, 8 `unknown`, 5 `fail`.
- **0 silent passes with binding**: among the 19 screened loci, no locus with a
  hit is `pass`; among the 32 unscreened loci there is no `pass` either (three
  stale passes were demoted to `unknown`).

Runtime, 4 workers: **175.1 s** wall for all 51 loci. Per-locus homolog search
median 13.5 s, range 10.5–16.8 s; single-core sum 682 s.

## Verdicts, 51 loci

`homologs` = traps found; `screened` = a real primer trio was run; `trap
verdict` is the result of this screen; `final` merges it with the earlier
design verdict (a `fail` is never upgraded).

| SNP | chrom:pos | homologs | screened | trap verdict | final | runtime s |
|---|---|---|---|---|---|---|
| SPRING_6B_182074135_G_A | 155594.1:182074135 | 0 | no | not_screened | warn | 13.1 |
| SPRING_6B_234797336_T_G | 155594.1:234797336 | 0 | no | not_screened | warn | 12.7 |
| SPRING_4A_212827854_C_T | 155605.1:212827854 | 0 | no | not_screened | warn | 12.7 |
| SPRING_3B_702944779_A_G | 155607.1:702944779 | 0 | yes | pass | warn | 13.0 |
| SPRING_3B_799857214_A_T | 155607.1:799857214 | 1 | no | not_screened | warn | 12.7 |
| SPRING_1B_465172677_G_C | 155613.1:465172677 | 0 | yes | pass | pass | 12.7 |
| SPRING_1B_465340928_C_G | 155613.1:465340928 | 0 | yes | pass | warn | 13.3 |
| WINTER_6B_29158734_C_A | 155594.1:29158734 | 1 | no | not_screened | fail | 14.1 |
| WINTER_6B_728668709_G_C | 155594.1:728668709 | 0 | no | not_screened | unknown | 11.7 |
| WINTER_6D_495245164_A_G | 155598.1:495245164 | 0 | yes | pass | warn | 12.0 |
| WINTER_6D_495354406_T_C | 155598.1:495354406 | 0 | no | not_screened | warn | 11.5 |
| WINTER_5A_709485324_G_A | 155602.1:709485324 | 1 | no | not_screened | warn | 10.5 |
| WINTER_5A_718411602_A_T | 155602.1:718411602 | 1 | yes | fail | fail | 12.4 |
| SPRING_7D_488595493_C_T | 155595.1:488595493 | 0 | yes | pass | warn | 12.6 |
| SPRING_6A_615981637_C_T | 155599.1:615981637 | 0 | no | not_screened | warn | 13.5 |
| SPRING_5B_345008158_T_G | 155601.1:345008158 | 0 | no | not_screened | warn | 12.0 |
| SPRING_1D_417188978_T_C | 155612.1:417188978 | 0 | no | not_screened | warn | 12.6 |
| WINTER_6B_751320584_G_C | 155594.1:751320584 | 0 | yes | pass | warn | 11.5 |
| WINTER_7B_751194483_C_T | 155596.1:751194483 | 0 | no | not_screened | unknown | 12.0 |
| WINTER_5B_623183116_C_T | 155601.1:623183116 | 1 | yes | warn | warn | 12.9 |
| WINTER_5A_520727140_G_A | 155602.1:520727140 | 0 | no | not_screened | fail | 13.7 |
| WINTER_4A_612080723_A_T | 155605.1:612080723 | 0 | no | not_screened | warn | 14.0 |
| WINTER_3A_730850815_T_C | 155608.1:730850815 | 0 | yes | pass | pass | 12.1 |
| WINTER_2B_795238489_T_C | 155610.1:795238489 | 0 | no | not_screened | warn | 12.0 |
| WINTER_2A_720281868_G_A | 155611.1:720281868 | 0 | no | not_screened | warn | 13.9 |
| WINTER_1B_458921297_G_T | 155613.1:458921297 | 0 | yes | pass | unknown | 14.6 |
| SPRING_6D_147714965_C_T | 155598.1:147714965 | 0 | no | not_screened | warn | 15.1 |
| SPRING_5D_296137809_G_A | 155600.1:296137809 | 0 | no | not_screened | warn | 16.8 |
| SPRING_3A_730797140_G_A | 155608.1:730797140 | 0 | no | not_screened | unknown | 13.8 |
| SPRING_1D_442595276_A_T | 155612.1:442595276 | 0 | no | not_screened | warn | 14.6 |
| WINTER_7D_468258641_A_G | 155595.1:468258641 | 0 | no | not_screened | warn | 14.0 |
| WINTER_7A_417219450_C_T | 155597.1:417219450 | 0 | yes | pass | warn | 12.7 |
| WINTER_5A_46657952_A_T | 155602.1:46657952 | 0 | yes | pass | unknown | 14.6 |
| WINTER_5A_605970232_G_T | 155602.1:605970232 | 0 | no | not_screened | unknown | 13.6 |
| WINTER_4A_731871223_C_G | 155605.1:731871223 | 3 | yes | fail | fail | 14.6 |
| WINTER_2D_37541379_G_C | 155609.1:37541379 | 0 | yes | pass | pass | 14.3 |
| WINTER_2A_14307489_G_C | 155611.1:14307489 | 1 | no | not_screened | warn | 15.3 |
| WINTER_2A_769109662_A_C | 155611.1:769109662 | 0 | no | not_screened | warn | 14.2 |
| WINTER_1B_514954603_T_C | 155613.1:514954603 | 0 | yes | pass | warn | 13.5 |
| SPRING_6A_38897564_G_C | 155599.1:38897564 | 0 | yes | pass | warn | 14.0 |
| SPRING_5B_31677522_G_A | 155601.1:31677522 | 0 | no | not_screened | fail | 12.6 |
| SPRING_2B_373008571_C_G | 155610.1:373008571 | 0 | no | not_screened | warn | 14.8 |
| SPRING_1D_464757634_C_T | 155612.1:464757634 | 0 | no | not_screened | warn | 13.6 |
| WINTER_7B_664192410_T_A | 155596.1:664192410 | 0 | yes | pass | unknown | 13.9 |
| WINTER_5B_457620257_A_G | 155601.1:457620257 | 0 | no | not_screened | warn | 15.2 |
| WINTER_5A_501370989_G_C | 155602.1:501370989 | 0 | yes | pass | pass | 13.2 |
| WINTER_4A_56948916_C_G | 155605.1:56948916 | 0 | no | not_screened | warn | 13.9 |
| WINTER_3B_43293045_A_G | 155607.1:43293045 | 0 | no | not_screened | warn | 13.6 |
| WINTER_2D_608411409_C_G | 155609.1:608411409 | 0 | yes | pass | warn | 12.6 |
| WINTER_2A_605816479_C_A | 155611.1:605816479 | 0 | no | not_screened | unknown | 12.7 |
| WINTER_2A_772046155_A_G | 155611.1:772046155 | 0 | no | not_screened | warn | 15.1 |

## Trap coordinates

All coordinates are 1-based in `ASM4025681v2`. Each trap is a 301 bp window
with the same length as the target.

| SNP | trap | chrom | start | end | strand | identity |
|---|---|---|---|---|---|---|
| SPRING_3B_799857214_A_T | H1 | CP155607.1 | 801665720 | 801666020 | + | 0.9701 |
| WINTER_6B_29158734_C_A | H1 | CP155594.1 | 29183867 | 29184167 | + | 0.9967 |
| WINTER_5A_709485324_G_A | H1 | CP155603.1 | 521171453 | 521171753 | + | 0.9734 |
| WINTER_5A_718411602_A_T | H1 | CP155603.1 | 526614990 | 526615290 | + | 0.9601 |
| WINTER_5B_623183116_C_T | H1 | CP155609.1 | 25578738 | 25579038 | + | 0.9601 |
| WINTER_4A_731871223_C_G | H1 | CP155605.1 | 730500016 | 730500316 | + | 1.0000 |
| WINTER_4A_731871223_C_G | H2 | CP155605.1 | 730967975 | 730968275 | + | 1.0000 |
| WINTER_4A_731871223_C_G | H3 | CP155605.1 | 731436349 | 731436649 | + | 1.0000 |
| WINTER_2A_14307489_G_C | H1 | CP155611.1 | 14289702 | 14290002 | + | 0.9900 |

## Primer binding

`pos` is the mismatch position counted from the primer's 5' end; `3'` marks a
mismatch in the terminal base. All 13 alignments are at ≤ 2 mismatches.

| SNP | primer | trap | chrom | start | end | strand | mm | pos | 3' | Cq proxy |
|---|---|---|---|---|---|---|---|---|---|---|
| WINTER_5A_718411602_A_T | AS_ref | H1 | CP155603.1 | 526615140 | 526615162 | − | 2 | 7,23 | yes | 5 |
| WINTER_5A_718411602_A_T | AS_alt | H1 | CP155603.1 | 526615140 | 526615162 | − | 1 | 7 | no | 1 |
| WINTER_5A_718411602_A_T | COM | H1 | CP155603.1 | 526615068 | 526615092 | + | 1 | 17 | no | 1 |
| WINTER_5B_623183116_C_T | COM | H1 | CP155609.1 | 25578925 | 25578948 | − | 1 | 18 | no | 1 |
| WINTER_4A_731871223_C_G | AS_ref | H1 | CP155605.1 | 730500140 | 730500166 | + | 0 | — | no | 0 |
| WINTER_4A_731871223_C_G | AS_alt | H1 | CP155605.1 | 730500140 | 730500166 | + | 1 | 27 | yes | 3 |
| WINTER_4A_731871223_C_G | COM | H1 | CP155605.1 | 730500218 | 730500239 | + | 1 | 27 | yes | 3 |
| WINTER_4A_731871223_C_G | AS_ref | H2 | CP155605.1 | 730968099 | 730968125 | + | 0 | — | no | 0 |
| WINTER_4A_731871223_C_G | AS_alt | H2 | CP155605.1 | 730968099 | 730968125 | + | 1 | 27 | yes | 3 |
| WINTER_4A_731871223_C_G | COM | H2 | CP155605.1 | 730968177 | 730968198 | + | 1 | 27 | yes | 3 |
| WINTER_4A_731871223_C_G | AS_ref | H3 | CP155605.1 | 731436473 | 731436499 | + | 0 | — | no | 0 |
| WINTER_4A_731871223_C_G | AS_alt | H3 | CP155605.1 | 731436473 | 731436499 | + | 1 | 27 | yes | 3 |
| WINTER_4A_731871223_C_G | COM | H3 | CP155605.1 | 731436551 | 731436572 | + | 1 | 27 | yes | 3 |

The three `WINTER_4A` copies are exact for AS_ref and one-mismatch (3'-terminal)
for AS_alt/COM, so this locus is a true multi-copy trap, not a distant
homeolog.

## Reproduction

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic

# all 51 loci; writes loci.csv, traps.csv, hits.csv, runtime_s.txt
TRAPS_CORES=4 Rscript dev/polyploid-traps-omsk.R \
  /root/development/.tmp-epic/omsk/ASM4025681v2.fa /tmp/opencode/omsk
```

The script uses the existing per-chromosome bowtie1 shards at
`/root/development/.tmp-epic/omsk/bowtie/asm_<chrom>`; the genome FASTA and its
`.fai` are the only other inputs. `TRAPS_IDS` and `TRAPS_LIMIT` restrict a run
for debugging.

## Limits

- **32 loci are unscreened.** Their primer sequences were not archived in the
  sprint inputs. Ten loci (`pass`/`unknown`) got a re-design attempt; five
  returned an assay and were screened, five returned no assay. The other 22
  are `warn`/`fail` from the earlier wave and keep that verdict; three stale
  `pass` rows with no archived primer were demoted to `unknown`. No unscreened
  row can be `pass`.
- The seed prefilter is the binding constraint: a copy that differs from the
  target by more than ~10% over every 31-mer is invisible to bowtie1 `-v 3`,
  even if the 301 bp window would pass `min_identity = 0.95`. Distant
  homeologs can therefore be missed; the 7/51 hit rate is a floor, not a
  ceiling.
- `max_homologs = 10` and a 20-window shortlist bound the work; a locus with
  more copies reports only the ten best.
- Cq-proxy is a sequence-only proxy. It does not model Mg²⁺, dNTPs, polymerase
  or the actual fluorescence readout.
- The screen reports sequence binding, not methylation or 3D structure, and it
  cannot distinguish a homeolog from a recent tandem paralog once the sequence
  matches.

## Files

- `dev/polyploid-traps-omsk.R` — discovery, confirmation, primer screen and
  CSV output.
- `docs/metrics/t-polyploid-traps-2026-12-07.md` — this report.
- `ROADMAP.md`, `docs/INDEX.md` — queue entry and index link.
