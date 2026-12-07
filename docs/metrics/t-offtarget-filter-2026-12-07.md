# Exact off-target as a selection filter — Omsk 51, 2026-12-07

Cohort: the 51 Omsk lead SNPs (19 spring + 32 winter, `discussion #2`) from
`/tmp/opencode/omsk/{spring,winter}.tsv`, the same inputs as
`docs/metrics/wave-omsk-2026-12-04.md`. Genome: **ASM4025681v2**
(= GCA_040256815.2), 14,690,574,545 bp, 21 pseudomolecules
`CP155594.1`–`CP155614.1`. The scan is bowtie1 r
(`pattern_hits_batch()`, 0 mismatches, both strands) against the
per-chromosome index `/root/development/.tmp-epic/omsk/bowtie/asm`.

Task T-OFFTARGET-FILTER: a primer with **more than one exact (0-mismatch)
genome match** may not be returned as part of a passing assay. The check covers
all three primers — `AS_ref`, `AS_alt` and the shared `COM` — because a second
exact `COM` site can prime elsewhere just as an AS copy can.

## Verdict

| set | error | fail | unknown | warn | pass | >1 exact-hit loci |
|---|---:|---:|---:|---:|---:|---:|
| Kansas+NYC report (2026-12-04) | 0 | 3 | 6 | 34 | 8 | **8 analyses** |
| reproduction on pre-filter HEAD | 0 | 4 | 6 | 20 | 21 | **27 / 51** |
| **this wave, exact filter on** | **0** | **29** | **5** | **1** | **16** | **0 / 51** |

The acceptance bar is met: **no passing analysis carries a primer with more
than one exact genome match** (`new/all.csv`, `primers with >1 exact hit: 0`).
Twenty-nine loci are `fail`: 25 are doomed because every gate-passing pairing
contains an exact multi-copy primer, and 4 are the pre-existing design failures
(two `No AS primer passed the GC/Tm filter.`, two `No AS primer survived even
the relaxed constraints.`). Unknown is not a pass.

The drop from 34 `warn` in the report to 1 `warn` is the point of the change:
the old path returned a warned winner, so the failed off-target row was an
acceptance note. The new path either swaps to an exact-clean pairing (`pass`) or
names the reason (`fail`).

## The eight analyses from the Kansas+NYC report

The report had 8 analyses with a multi-copy primer: 6 cohort lead SNPs and 2
extra 7D neighbours (`SPRING_7D_488595588_C_G`, `SPRING_7D_488602306_G_A`)
that are not rows of the 51-SNP cohort. Counts are total exact hits (off-target
hits in parentheses).

| SNP | primers with >1 exact hit (report) | exact hits, было | было | стало | verdict |
|---|---|---|---:|---|---|
| `SPRING_7D_488595493_C_T` | AS_ref | 2 (1) | warn | fail — exact multi-copy primer in every screened pairing | **fail** |
| `SPRING_7D_488595588_C_G` | AS_ref, COM | 2 (1), 3 (2) | warn | fail — exact multi-copy primer in every screened pairing | **fail** |
| `SPRING_7D_488602306_G_A` | COM | 3 (2) | warn | pass — clean trio below | **pass** |
| `SPRING_3B_702944779_A_G` | COM | 2 (1) | warn | pass — clean trio below | **pass** |
| `SPRING_1B_465340928_C_G` | AS_ref | 21 (20) | warn | pass — clean trio below | **pass** |
| `WINTER_4A_731871223_C_G` | AS_ref, COM | 4 (3), 4 (3) | warn | fail — exact multi-copy primer in every screened pairing | **fail** |
| `WINTER_6D_495245164_A_G` | COM | 2 (1) | warn | pass — clean trio below | **pass** |
| `WINTER_7A_417219450_C_T` | COM | 105 (104) | warn | fail — exact multi-copy primer in every screened pairing | **fail** |

Four loci get a clean trio; four have no gate-passing pairing free of a
multi-copy primer and are failed with that reason. The 2 extra 7D neighbours
are included in the redesign for completeness: `488595588` fails for the same
reason, `488602306` passes with the new trio.

### New clean trios

Exact hit counts in parentheses; `0` is expected for an AS primer that carries
a 3′ mismatch to the reference.

| SNP | AS_ref | AS_alt | COM |
|---|---|---|---|
| `SPRING_7D_488602306_G_A` | `GAAACAGATTCCGCCGGGTG` (1) | `GAAACAGATTCCGCCGGGTA` (0) | `TCAATCTCACCAACTCGACGAAAGC` (1) |
| `SPRING_3B_702944779_A_G` | `CCAAAATGACTAGCACTTCAGGAATTTGCA` (0) | `CCAAAATGACTAGCACTTCAGGAATTTGCG` (0) | `AACAATCATGTCATAGCAATTCACGGGT` (1) |
| `SPRING_1B_465340928_C_G` | `CATAAAGACCTTGCCAGGGGCGAC` (1) | `CATAAAGACCTTGCCAGGGGCGAG` (0) | `CGCCTTCCCGCCTCATTTGC` (1) |
| `WINTER_6D_495245164_A_G` | `AAAAGTACCAAGCCAATCAGAGTCACAATT` (0) | `AAAAGTACCAAGCCAATCAGAGTCACAATC` (0) | `CTGAAGGTGTTGCTGTTGAAGAATCTCA` (1) |

Their on-target coordinates (all off-target counts are 0):

| SNP | primer | on-target coordinate |
|---|---|---|
| `SPRING_7D_488602306_G_A` | AS_ref | `CP155595.1:488602287-488602306:+` |
| `SPRING_7D_488602306_G_A` | COM | `CP155595.1:488602346-488602370:-` |
| `SPRING_3B_702944779_A_G` | COM | `CP155607.1:702944832-702944859:-` |
| `SPRING_1B_465340928_C_G` | AS_ref | `CP155613.1:465340905-465340928:+` |
| `SPRING_1B_465340928_C_G` | COM | `CP155613.1:465341017-465341036:-` |
| `WINTER_6D_495245164_A_G` | COM | `CP155598.1:495245077-495245104:+` |

### Off-target coordinates (report)

The extra exact sites that made each analysis `warn`; the target site is
excluded. `1B` has 20 extra sites and `7A` has 104, so the table lists all
`1B` sites and the first `7A` sites; the complete list for every locus is in
`t-offtarget-filter-2026-12-07-hits.csv` (`source = report`).

| SNP | primer | extra exact coordinates |
|---|---|---|
| `SPRING_7D_488595493_C_T` | AS_ref | `CP155596.1:516,545,085–516,545,111 (+)` |
| `SPRING_7D_488595588_C_G` | AS_ref | `CP155596.1:516,545,176–516,545,202 (+)` |
| `SPRING_7D_488595588_C_G` | AS_alt | `CP155597.1:533,248,909–533,248,935 (−)` |
| `SPRING_7D_488595588_C_G` | COM | `CP155596.1:516,545,233–516,545,257 (−)`; `CP155597.1:533,248,854–533,248,878 (+)` |
| `SPRING_7D_488602306_G_A` | COM | `CP155596.1:516,549,546–516,549,570 (−)`; `CP155597.1:533,244,237–533,244,261 (+)` |
| `SPRING_3B_702944779_A_G` | COM | `CP155594.1:688,202,816–688,202,840 (−)` |
| `SPRING_1B_465340928_C_G` | AS_ref | `7B:467,010,676 (+)`; `7B:230,833,588 (+)`; `7B:334,051,821 (+)`; `7B:238,563,118 (−)`; `7B:193,775,412 (−)`; `7B:198,275,110 (−)`; `7B:524,420,002 (−)`; `5B:412,234,699 (−)`; `4B:552,659,628 (−)`; `1B:486,232,949 (+)`; `1B:401,102,030 (+)`; `6B:124,983,094 (−)`; `6B:126,605,910 (−)`; `3B:147,421,723 (+)`; `3B:678,895,787 (+)`; `3B:655,110,305 (−)`; `3B:520,529,366 (−)`; `2B:600,015,732 (+)`; `2B:112,428,914 (+)`; `2B:771,179,973 (−)` |
| `WINTER_4A_731871223_C_G` | AS_ref | `CP155605.1:731,436,473–731,436,499 (+)`; `CP155605.1:730,968,099–730,968,125 (+)`; `CP155605.1:730,500,140–730,500,166 (+)` |
| `WINTER_4A_731871223_C_G` | COM | `CP155605.1:730,968,177–730,968,198 (−)`; `CP155605.1:730,500,218–730,500,239 (−)`; `CP155605.1:731,436,551–731,436,572 (−)` |
| `WINTER_6D_495245164_A_G` | COM | `CP155608.1:43,448,633–43,448,657 (−)` |
| `WINTER_7A_417219450_C_T` | COM | 104 sites, first: `6A:387,846,485 (+)`; `6A:441,824,667 (+)`; `6A:196,982,462 (+)`; full list in the CSV |

## Reproducing the pre-filter design

The same genome scan on the pre-filter HEAD reproduces the current package's
design, not the report's primer set. That design was produced by a different
harness (the 28-nt AS_ref of the report is a 22-nt oligo at HEAD), so the
per-locus counts drift even where the verdict agrees. This is why the report
table above, not the reproduction, is the authoritative `было`.

- Reproduction: **21 pass, 20 warn, 6 unknown, 4 fail**; **27 of 51** loci
  carry at least one primer with `n_total > 1`.
- Of the 6 cohort loci that the report flags, the reproduction still carries a
  multi-copy primer at 3: `SPRING_7D_488595493_C_T` (AS_ref 2, COM 2),
  `WINTER_4A_731871223_C_G` (COM 4) and `WINTER_7A_417219450_C_T` (COM 46).
  At the other 3 the reproduction already picks a different, clean COM
  (`3B_702944779`, `1B_465340928`, `6D_495245164`), so those report warnings
  do not reproduce at HEAD.
- The reproduction's 27 multi-copy loci include 2 report `pass` rows:
  `WINTER_6B_728668709_G_C` and `WINTER_7B_751194483_C_T`. Both pass at HEAD
  under the old check because the multi-copy primer is the `COM`, which
  `ot_obs()` never counted. This is the original bug in one number: the filter
  `primer %in% c("AS_ref", "AS_alt")` let a multi-copy shared primer ride
  through a `pass`.

## Method

`R/marker_assemble_kasp.R` (`run_screen()` / `exact_bad()`):

- every distinct `AS_ref`, `AS_alt` and `COM` sequence of the candidate table
  is scanned once at radius 0, together with its reverse complement;
- `exact_bad(row)` is true when any of the three sequences has `>1` exact hit;
- a pairing that carries one is `"exact"` and is never clean; if every
  gate-passing survivor is `"exact"`, the locus is `marker_doomed()` with
  `"Every screened pairing has a primer with more than one exact genome match."`;
- an exact-clean but PCR-dirty pairing is returned so the checks can name the
  second product; it can only be `warn`, never `pass`;
- `R/marker_checks.R` `ot_obs()` now counts `AS_ref`, `AS_alt` and `COM`, so the
  acceptance row and the selection agree.

`dev/offtarget-audit.R` writes one row per primer with `n_total`, `n_target`,
`n_off` and the coordinate list. All runs used the same genome, index, inputs
and `variants = target`; the only difference between the reproduction and this
wave is the code at HEAD.

## Full 51-locus result

`report` = Kansas+NYC 2026-12-04 verdict; `repro` = pre-filter HEAD on this
host; `new` = this wave. Coordinates for every `n_total > 1` row are in
`t-offtarget-filter-2026-12-07-hits.csv`.

| SNP | report | repro (pre-filter) | new | note |
|---|---|---|---|---|
| `SPRING_6B_182074135_G_A` | warn | pass | **pass** |  |
| `SPRING_6B_234797336_T_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_7D_488595493_C_T` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_6D_147714965_C_T` | warn | pass | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_6A_38897564_G_C` | warn | pass | **pass** |  |
| `SPRING_6A_615981637_C_T` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_5D_296137809_G_A` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_5B_31677522_G_A` | fail | fail | **fail** | no AS primer clears GC/Tm |
| `SPRING_5B_345008158_T_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_4A_212827854_C_T` | warn | pass | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_3B_702944779_A_G` | warn | pass | **pass** |  |
| `SPRING_3B_799857214_A_T` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_3A_730797140_G_A` | pass | pass | **pass** |  |
| `SPRING_2B_373008571_C_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_1D_417188978_T_C` | warn | fail | **fail** | no AS primer survives relaxed constraints |
| `SPRING_1D_442595276_A_T` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_1D_464757634_C_T` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `SPRING_1B_465172677_G_C` | pass | pass | **pass** |  |
| `SPRING_1B_465340928_C_G` | warn | pass | **pass** |  |
| `WINTER_6B_29158734_C_A` | fail | fail | **fail** | no AS primer clears GC/Tm |
| `WINTER_6B_728668709_G_C` | pass | pass | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_6B_751320584_G_C` | pass | pass | **pass** |  |
| `WINTER_7D_468258641_A_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_7B_664192410_T_A` | unknown | unknown | **unknown** |  |
| `WINTER_7B_751194483_C_T` | pass | pass | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_7A_417219450_C_T` | warn | pass | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_6D_495245164_A_G` | warn | pass | **pass** |  |
| `WINTER_6D_495354406_T_C` | warn | pass | **pass** |  |
| `WINTER_5B_457620257_A_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_5B_623183116_C_T` | warn | pass | **pass** |  |
| `WINTER_5A_46657952_A_T` | unknown | unknown | **unknown** |  |
| `WINTER_5A_501370989_G_C` | pass | pass | **pass** |  |
| `WINTER_5A_520727140_G_A` | fail | fail | **fail** | no AS primer survives relaxed constraints |
| `WINTER_5A_605970232_G_T` | unknown | unknown | **unknown** |  |
| `WINTER_5A_709485324_G_A` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_5A_718411602_A_T` | unknown | unknown | **unknown** |  |
| `WINTER_4A_56948916_C_G` | warn | pass | **pass** |  |
| `WINTER_4A_612080723_A_T` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_4A_731871223_C_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_3B_43293045_A_G` | warn | pass | **pass** |  |
| `WINTER_3A_730850815_T_C` | pass | pass | **pass** |  |
| `WINTER_2D_37541379_G_C` | pass | pass | **pass** |  |
| `WINTER_2D_608411409_C_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_2B_795238489_T_C` | warn | pass | **pass** |  |
| `WINTER_2A_14307489_G_C` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_2A_605816479_C_A` | unknown | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_2A_720281868_G_A` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_2A_769109662_A_C` | warn | unknown | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_2A_772046155_A_G` | warn | warn | **fail** | exact multi-copy primer in every screened pairing |
| `WINTER_1B_458921297_G_T` | unknown | unknown | **unknown** |  |
| `WINTER_1B_514954603_T_C` | warn | warn | **warn** | COM Tm >= AS Tm |

## Limits

- Local runs use `variants = target`: the Omsk near/footprint tables are not
  available here, so the linkage/haplotype-dropout rows are not exercised. The
  comparison is like-for-like with the 2026-12-04 wave.
- The reproduction and the report are not the same primer set. The report is
  authoritative for `было`; the reproduction is evidence that the current
  package already fixes part of the report by choosing different oligos.
- A `fail` here means "no gate-passing candidate pairing is free of an exact
  multi-copy primer", not "no primer exists anywhere in the 301 bp window".
  Relaxing a gate to escape the doom would trade specificity for a warning.
- `unknown` is the single-row `AS 3' mismatch base pair` class; it is not a pass.

## Verification

- `tests/testthat/test-selection.R`: a duplicated exact site dooms, never
  returns a warned winner whose off-target row passes.
- `tests/testthat/test-kasp-checks.R`: a `COM` with a second exact hit fails
  `off-target exact primer hits (n)`.
- Acceptance scan: `new/all.csv` = 51 loci, `primers with >1 exact hit: 0`;
  16 pass, 1 warn, 5 unknown, 29 fail.
- Gate: `Rscript dev/check.R`.
