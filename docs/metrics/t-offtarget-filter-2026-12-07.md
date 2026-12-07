# Exact off-target as a selection filter — Omsk 51

**Task:** T-OFFTARGET-FILTER (sprint 2026-11-30, Discussion #2)
**Date:** 2026-12-07
**Code:** merged as `0f60a5c3` (T-OFFTARGET-FILTER); report commit on `main`
**Genome:** `GCA_040256815.2` / ASM4025681v2, 14,690,574,545 bp, 21 accessions
**Package:** `R/marker_assemble_kasp.R`, `R/marker_checks.R`, `dev/offtarget-audit.R`
**Machine-readable hits:** `docs/metrics/t-offtarget-filter-2026-12-07-hits.csv`

## Summary

- The Kansas+NYC report was reproduced exactly: all 24 primers of the 8 reported
  assays hit ASM4025681v2 with the same counts (2/0/1, 2/1/3, 1/0/3, 0/0/2,
  21/0/1, 4/0/4, 1/0/2, 0/0/105).
- Exact off-target is now part of pair selection. A 3-primer pairing is rejected
  when **any** of AS_ref, AS_alt or COM has more than one exact (0-mismatch) hit
  on either strand. If every pairing is rejected for that reason, the assay is
  returned as `marker_doomed` with a named reason, never as `pass`/`warn`.
- Accepted assays are checked independently: the off-target check now includes
  COM, so a multi-copy common primer cannot pass. Previously COM was exempt —
  that is why 5 of the 21 old `pass` assays carried a duplicated primer.
- Re-design of the same 51 loci: **0 pass assays with >1 exact hit** (was 5).
  Verdicts: 16 pass, 1 warn, 5 unknown, 29 fail. All 27 loci whose old design
  had a multi-copy primer are now fail (25) or unknown (2); none pass.
- Of the report's 8: 4 get a new clean primer set (3B, 1B, 6D, 7D neighbor
  `488602306`), 4 fail with the reason above (7D lead `488595493`, 7D neighbor
  `488595588`, 4A, 7A). No problematic locus passes.
- Honest scope note: the report's 8 came from a different design pass. A fresh
  pre-filter design of the cohort finds **27** loci with multi-copy primers, not
  8. These 27 are listed separately in §3; the report's 8 are answered in §4.

## 1. Reproduction of the report's 8

The report's own 24 primer sequences were scanned against ASM4025681v2 with
`pattern_hits_batch(..., 0L)` on the same bowtie1 index (0 mismatches, plus and
minus strands). All 24 counts matched the report exactly, which also
establishes that ASM4025681v2 and GCA_040256815.2 are the same assembly at
these loci. The sequences, counts and coordinates are the `source = report`
rows of `t-offtarget-filter-2026-12-07-hits.csv`.

| SNP | AS_ref | AS_alt | COM | off-target coordinates (first 3 per primer) |
|---|---|---|---|---|
| SPRING_7D_488595493_C_T | 2 (1 off) | 0 | 1 (0 off) | 7B (CP155596.1):516545085-516545111:+ |
| SPRING_7D_488595588_C_G | 2 (1 off) | 1 (0 off) | 3 (2 off) | 7B (CP155596.1):516545176-516545202:+, 7A (CP155597.1):533248909-533248935:-, 7A (CP155597.1):533248854-533248878:+ … +1 more |
| SPRING_7D_488602306_G_A | 1 (0 off) | 0 | 3 (2 off) | 7A (CP155597.1):533244237-533244261:+, 7B (CP155596.1):516549546-516549570:- |
| SPRING_3B_702944779_A_G | 0 | 0 | 2 (1 off) | 6B (CP155594.1):688202816-688202840:- |
| SPRING_1B_465340928_C_G | 21 (20 off) | 0 | 1 (0 off) | 1B (CP155613.1):401102030-401102051:+, 1B (CP155613.1):486232949-486232970:+, CP155610.1:112428914-112428935:+ … +17 more |
| WINTER_4A_731871223_C_G | 4 (3 off) | 0 | 4 (3 off) | 4A (CP155605.1):730500140-730500166:+, 4A (CP155605.1):730968099-730968125:+, 4A (CP155605.1):731436473-731436499:+ … +3 more |
| WINTER_6D_495245164_A_G | 1 (0 off) | 0 | 2 (1 off) | 3A (CP155608.1):43448633-43448657:- |
| WINTER_7A_417219450_C_T | 0 | 0 | 105 (104 off) | CP155614.1:261919578-261919600:-, CP155614.1:474656006-474656028:-, CP155614.1:578998258-578998280:- … +101 more |

Total: 153 exact primer hits across the 8 assays; 14 of them are target hits
and 139 are off-target copies. The largest source is the common primer of
`WINTER_7A_417219450_C_T`: 105 hits, 104 off-target, spread over all 21
chromosomes.

## 2. The filter in selection

`assemble_kasp_assay()` ranks the candidate pairings first, then screens the
leading `pair_screen` (default 3) gate-passing survivors for genome-level
faults. If none of that batch is clean, it screens the rest of the gate-passing
survivors before giving up. Every distinct primer of the candidate set is
scanned once at 0 mismatches, plus its reverse complement:

```r
exact_batch <- unique(c(assays$as_ref, assays$as_alt, assays$com))
```

A pairing is marked `"exact"` when any of its three primers has a summed
plus/RC hit count above 1. The selection then prefers, in order:

- a `clean` pairing;
- else a pairing whose only fault is an inverted repeat (kept so the checks
  can name it);
- else a pairing whose only fault is a second PCR product (kept as `warn`,
  never `pass`);
- if every screened pairing is `"exact"`, the assay is doomed with
  `Every screened pairing has a primer with more than one exact genome match.`;
- `on_offtarget = "doom"` turns any remaining non-clean winner into a failure.

`R/marker_checks.R::ot_obs()` now reads hits for all three primers, COM
included, and reports the maximum per-primer count. `ot_pass` is `TRUE` only
for 0 or 1 hit, `FALSE` for >1, `NA` when the genome evidence is unavailable.
Thus the accepted-assay path cannot pass a duplicated primer even if the pair
screen did not run (single candidate, or `pair_screen = 1`).

Tests added/updated:

- `tests/testthat/test-kasp-checks.R`: a COM primer with a second exact hit
  fails the off-target check (observed 2, expected fail).
- `tests/testthat/test-selection.R`: a multi-copy primer dooms the assay instead
  of warning it through; a clean sibling is still selectable when one pairing is
  dirty.

```
Rscript dev/test.R 'selection|kasp'
574 pass / 0 fail / 0 error / 0 warn / 0 skip   (1m 49s)
```

## 3. Re-design of the 51 loci

Command:

```sh
Rscript dev/offtarget-audit.R \
  /root/development/.tmp-epic/omsk/ASM4025681v2.fa \
  /tmp/opencode/omsk \
  /tmp/opencode/offtarget/new \
  /root/development/.tmp-epic/omsk/bowtie/asm
```

Verdict comparison (unique locus):

| run | pass | warn | unknown | fail | primers with >1 hit | pass with >1 hit |
|---|---|---|---|---|---|---|
| old code (COM exempt) | 21 | 20 | 6 | 4 | 40 rows / 27 loci | **5** |
| new filter | **16** | 1 | 5 | **29** | **0** | **0** |

The five old passes that carried a duplicated primer were
`SPRING_6D_147714965_C_T` (COM 2), `SPRING_4A_212827854_C_T` (COM 13),
`WINTER_6B_728668709_G_C` (COM 3), `WINTER_7B_751194483_C_T` (COM 2) and
`WINTER_7A_417219450_C_T` (COM 46). All five now fail.

| SNP | old verdict | old max hits (primer) | new verdict | new max hits |
|---|---|---|---|---|
| SPRING_6B_182074135_G_A | pass | 1 (COM) | pass | 1 |
| SPRING_6B_234797336_T_G | warn | 2 (COM) | fail | — |
| SPRING_7D_488595493_C_T | warn | 2 (AS_ref, COM) | fail | — |
| SPRING_6D_147714965_C_T | pass | 2 (COM) | fail | — |
| SPRING_6A_38897564_G_C | pass | 1 (COM) | pass | 1 |
| SPRING_6A_615981637_C_T | warn | 8 (AS_ref) | fail | — |
| SPRING_5D_296137809_G_A | warn | 51 (AS_ref) | fail | — |
| SPRING_5B_31677522_G_A | fail | 0 (—) | fail | — |
| SPRING_5B_345008158_T_G | warn | 271 (AS_ref) | fail | — |
| SPRING_4A_212827854_C_T | pass | 13 (COM) | fail | — |
| SPRING_3B_702944779_A_G | pass | 1 (COM) | pass | 1 |
| SPRING_3B_799857214_A_T | warn | 2 (COM) | fail | — |
| SPRING_3A_730797140_G_A | pass | 1 (COM) | pass | 1 |
| SPRING_2B_373008571_C_G | warn | 12 (COM) | fail | — |
| SPRING_1D_417188978_T_C | fail | 0 (—) | fail | — |
| SPRING_1D_442595276_A_T | warn | 2 (AS_alt, COM) | fail | — |
| SPRING_1D_464757634_C_T | warn | 7642 (COM) | fail | — |
| SPRING_1B_465172677_G_C | pass | 1 (AS_ref, COM) | pass | 1 |
| SPRING_1B_465340928_C_G | pass | 1 (AS_ref, COM) | pass | 1 |
| WINTER_6B_29158734_C_A | fail | 0 (—) | fail | — |
| WINTER_6B_728668709_G_C | pass | 3 (COM) | fail | — |
| WINTER_6B_751320584_G_C | pass | 1 (AS_ref, COM) | pass | 1 |
| WINTER_7D_468258641_A_G | warn | 1445 (COM) | fail | — |
| WINTER_7B_664192410_T_A | unknown | 7 (COM) | unknown | 1 |
| WINTER_7B_751194483_C_T | pass | 2 (COM) | fail | — |
| WINTER_7A_417219450_C_T | pass | 46 (COM) | fail | — |
| WINTER_6D_495245164_A_G | pass | 1 (COM) | pass | 1 |
| WINTER_6D_495354406_T_C | pass | 1 (AS_ref, COM) | pass | 1 |
| WINTER_5B_457620257_A_G | warn | 3 (AS_ref, COM) | fail | — |
| WINTER_5B_623183116_C_T | pass | 1 (COM) | pass | 1 |
| WINTER_5A_46657952_A_T | unknown | 1 (AS_ref, COM) | unknown | 1 |
| WINTER_5A_501370989_G_C | pass | 1 (AS_ref, COM) | pass | 1 |
| WINTER_5A_520727140_G_A | fail | 0 (—) | fail | — |
| WINTER_5A_605970232_G_T | unknown | 1 (COM) | unknown | 1 |
| WINTER_5A_709485324_G_A | warn | 17 (COM) | fail | — |
| WINTER_5A_718411602_A_T | unknown | 3 (COM) | unknown | 1 |
| WINTER_4A_56948916_C_G | pass | 1 (AS_ref, COM) | pass | 1 |
| WINTER_4A_612080723_A_T | warn | 260 (COM) | fail | — |
| WINTER_4A_731871223_C_G | warn | 4 (COM) | fail | — |
| WINTER_3B_43293045_A_G | pass | 1 (AS_ref, COM) | pass | 1 |
| WINTER_3A_730850815_T_C | pass | 1 (AS_ref, AS_alt, COM) | pass | 1 |
| WINTER_2D_37541379_G_C | pass | 1 (COM) | pass | 1 |
| WINTER_2D_608411409_C_G | warn | 2 (AS_ref) | fail | — |
| WINTER_2B_795238489_T_C | pass | 1 (AS_ref, COM) | pass | 1 |
| WINTER_2A_14307489_G_C | warn | 2 (AS_ref, COM) | fail | — |
| WINTER_2A_605816479_C_A | warn | 2 (AS_ref, COM) | fail | — |
| WINTER_2A_720281868_G_A | warn | 21 (AS_alt) | fail | — |
| WINTER_2A_769109662_A_C | unknown | 3 (COM) | fail | — |
| WINTER_2A_772046155_A_G | warn | 2 (AS_ref) | fail | — |
| WINTER_1B_458921297_G_T | unknown | 1 (AS_ref, COM) | unknown | 1 |
| WINTER_1B_514954603_T_C | warn | 1 (COM) | warn | 1 |

Of the 29 failures, 25 are the exact-off-target doom; the other 4 are
pre-existing design failures (`SPRING_1D_417188978_T_C`,
`SPRING_5B_31677522_G_A`, `WINTER_5A_520727140_G_A`,
`WINTER_6B_29158734_C_A`). The 5 unknowns are loci where another check returns
`NA` (no genome-based pass or fail); their primers have at most one exact hit.
The single warn (`WINTER_1B_514954603_T_C`) has max one hit and fails only the
COM-vs-AS Tm rule.

### 3.1 The 27 loci that had a multi-copy primer

| SNP | multi-copy primer(s), exact hits | first off-target | old | new |
|---|---|---|---|---|
| SPRING_6B_234797336_T_G | COM 2 (1 off) | 3B (CP155607.1):341970127-341970148:- | warn | fail |
| SPRING_7D_488595493_C_T | AS_ref 2 (1 off); COM 2 (1 off) | 7B (CP155596.1):516545090-516545111:+ | warn | fail |
| SPRING_6D_147714965_C_T | COM 2 (1 off) | 7D (CP155595.1):487387059-487387085:+ | pass | fail |
| SPRING_6A_615981637_C_T | AS_ref 8 (8 off) | CP155609.1:393675160-393675187:+ | warn | fail |
| SPRING_5D_296137809_G_A | AS_ref 51 (50 off); AS_alt 8 (8 off) | 1B (CP155613.1):113873902-113873927:+ | warn | fail |
| SPRING_5B_345008158_T_G | AS_ref 271 (270 off); AS_alt 2 (2 off) | CP155614.1:80154002-80154020:+ | warn | fail |
| SPRING_4A_212827854_C_T | COM 13 (12 off) | CP155614.1:359009850-359009870:+ | pass | fail |
| SPRING_3B_799857214_A_T | COM 2 (1 off) | 3B (CP155607.1):801665750-801665774:+ | warn | fail |
| SPRING_2B_373008571_C_G | COM 12 (11 off) | CP155606.1:270677386-270677406:- | warn | fail |
| SPRING_1D_442595276_A_T | AS_alt 2 (2 off); COM 2 (1 off) | CP155614.1:535532737-535532757:+ | warn | fail |
| SPRING_1D_464757634_C_T | AS_ref 69 (68 off); AS_alt 7 (7 off); COM 7642 (7641 off) | 1B (CP155613.1):522136559-522136587:- | warn | fail |
| WINTER_6B_728668709_G_C | COM 3 (2 off) | 6D (CP155598.1):490718972-490718993:- | pass | fail |
| WINTER_7D_468258641_A_G | AS_ref 14 (13 off); AS_alt 510 (510 off); COM 1445 (1444 off) | CP155612.1:205700271-205700300:+ | warn | fail |
| WINTER_7B_664192410_T_A | COM 7 (6 off) | CP155614.1:529549242-529549266:- | unknown | unknown |
| WINTER_7B_751194483_C_T | COM 2 (1 off) | 7D (CP155595.1):73780904-73780933:- | pass | fail |
| WINTER_7A_417219450_C_T | COM 46 (45 off) | CP155614.1:152487543-152487561:+ | pass | fail |
| WINTER_5B_457620257_A_G | AS_ref 3 (3 off); COM 3 (2 off) | CP155610.1:383930569-383930587:- | warn | fail |
| WINTER_5A_709485324_G_A | AS_ref 2 (1 off); COM 17 (16 off) | CP155604.1:676094955-676094973:+ | warn | fail |
| WINTER_5A_718411602_A_T | COM 3 (2 off) | CP155604.1:687255287-687255307:+ | unknown | unknown |
| WINTER_4A_612080723_A_T | COM 260 (259 off) | CP155614.1:57175534-57175561:+ | warn | fail |
| WINTER_4A_731871223_C_G | COM 4 (3 off) | 4A (CP155605.1):730500215-730500237:- | warn | fail |
| WINTER_2D_608411409_C_G | AS_ref 2 (1 off) | CP155610.1:748707205-748707231:- | warn | fail |
| WINTER_2A_14307489_G_C | AS_ref 2 (1 off); COM 2 (1 off) | CP155611.1:14289852-14289870:- | warn | fail |
| WINTER_2A_605816479_C_A | AS_ref 2 (1 off); COM 2 (1 off) | CP155609.1:458653677-458653698:- | warn | fail |
| WINTER_2A_720281868_G_A | AS_ref 5 (4 off); AS_alt 21 (21 off) | 3A (CP155608.1):633469489-633469511:- | warn | fail |
| WINTER_2A_769109662_A_C | COM 3 (2 off) | CP155610.1:793236028-793236054:+ | unknown | fail |
| WINTER_2A_772046155_A_G | AS_ref 2 (1 off) | CP155611.1:772134946-772134968:- | warn | fail |

## 4. The report's 8, before and after

`было` is the status in the Kansas+NYC report. `стало` is the filtered
re-design of the same SNP object. Two rows are 7D neighbours that are not part
of the 51-locus set; they were re-run with the same audit script from a
two-row TSV (`/tmp/opencode/offtarget/neigh`).

| SNP | primers (exact hits, report) | exact hits (total / off) | было | стало | verdict |
|---|---|---|---|---|---|
| SPRING_7D_488595493_C_T | AS_ref 2 · AS_alt 0 · COM 1 | 3 / 1 | warn | fail — every 3-primer pairing rejected | fail: exact multi-copy |
| SPRING_7D_488595588_C_G | AS_ref 2 · AS_alt 1 · COM 3 | 6 / 3 | warn | fail — every 3-primer pairing rejected | fail: exact multi-copy |
| SPRING_7D_488602306_G_A | AS_ref 1 · AS_alt 0 · COM 3 | 4 / 2 | warn | pass — 3 clean primers | fixed |
| SPRING_3B_702944779_A_G | AS_ref 0 · AS_alt 0 · COM 2 | 2 / 1 | warn | pass — 3 clean primers | fixed |
| SPRING_1B_465340928_C_G | AS_ref 21 · AS_alt 0 · COM 1 | 22 / 20 | warn | pass — 3 clean primers | fixed |
| WINTER_4A_731871223_C_G | AS_ref 4 · AS_alt 0 · COM 4 | 8 / 6 | warn | fail — every 3-primer pairing rejected | fail: exact multi-copy |
| WINTER_6D_495245164_A_G | AS_ref 1 · AS_alt 0 · COM 2 | 3 / 1 | warn | pass — 3 clean primers | fixed |
| WINTER_7A_417219450_C_T | AS_ref 0 · AS_alt 0 · COM 105 | 105 / 104 | warn | fail — every 3-primer pairing rejected | fail: exact multi-copy |

Outcome: 4 fixed with a clean primer set, 4 failed with a named reason, 0 pass
with a duplicated primer. All four failures carry the same reason: `Every
screened pairing has a primer with more than one exact genome match.` For the
three loci where the fresh pre-filter design
had already chosen different primers (3B, 1B, 6D), the "before" status is the
report's own primers; the fresh design passed those loci before the filter too,
which is why the cohort-wide problem count is 27 rather than 8.

### 4.1 After-design primers

| SNP | AS_ref (hits) | AS_alt (hits) | COM (hits) | target coordinates |
|---|---|---|---|---|
| SPRING_7D_488602306_G_A | `GAAACAGATTCCGCCGGGTG` (1) | `GAAACAGATTCCGCCGGGTA` (0) | `TCAATCTCACCAACTCGACGAAAGC` (1) | 7D (CP155595.1):488602287-488602306:+, 7D (CP155595.1):488602346-488602370:- |
| SPRING_3B_702944779_A_G | `CCAAAATGACTAGCACTTCAGGAATTTGCA` (0) | `CCAAAATGACTAGCACTTCAGGAATTTGCG` (0) | `AACAATCATGTCATAGCAATTCACGGGT` (1) | 3B (CP155607.1):702944832-702944859:- |
| SPRING_1B_465340928_C_G | `CATAAAGACCTTGCCAGGGGCGAC` (1) | `CATAAAGACCTTGCCAGGGGCGAG` (0) | `CGCCTTCCCGCCTCATTTGC` (1) | 1B (CP155613.1):465340905-465340928:+, 1B (CP155613.1):465341017-465341036:- |
| WINTER_6D_495245164_A_G | `AAAAGTACCAAGCCAATCAGAGTCACAATT` (0) | `AAAAGTACCAAGCCAATCAGAGTCACAATC` (0) | `CTGAAGGTGTTGCTGTTGAAGAATCTCA` (1) | 6D (CP155598.1):495245077-495245104:+ |

## 5. Acceptance

- [x] 0 pass assays with more than one exact hit: new run has 0 multi-copy
      primers; the old run had 5 pass assays with a multi-copy primer.
- [x] Each report locus either has a new clean primer set or fails with a
      reason: 4 pass, 4 fail.
- [x] Coordinates are reported: §1 and §6 give the report-design hits; §4.1
      gives the target coordinates of the new primers.
- [x] Filter is in selection, not only in the report: pair screen rejects, and
      the accepted-assay off-target check includes COM.
- [x] Tests and the internal gate pass (`dev/test.R`, `dev/check.R`).

## 6. Coordinates

Coordinates are 1-based inclusive, `<accession>:<start>-<end>:<strand>`.
`target` is the hit at the assay's own locus; all other hits are off-target.
Full per-primer tables (report, pre-filter reproduction and new design) are in
`t-offtarget-filter-2026-12-07-hits.csv`; the raw `all.csv` files of each run
are the machine output behind it.

### SPRING_7D_488595493_C_T

- **AS_ref** `ATGATTTCTCACGCACAAACAAGCATC` — 2 hit(s):
  - target: 7D (CP155595.1):488595467-488595493:+
  - off-target (1): 7B (CP155596.1):516545085-516545111:+
- **AS_alt** `ATGATTTCTCACGCACAAACAAGCATT` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **COM** `GTCCCGTTCAAGACCAAGTCATGAG` — 1 hit(s):
  - target: 7D (CP155595.1):488595539-488595563:-
  - off-target (0): none

### SPRING_7D_488595588_C_G

- **AS_ref** `ACGTAGTTCTTGAGCGACTCCGTGACC` — 2 hit(s):
  - target: 7D (CP155595.1):488595562-488595588:+
  - off-target (1): 7B (CP155596.1):516545176-516545202:+
- **AS_alt** `ACGTAGTTCTTGAGCGACTCCGTGACG` — 1 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (1): 7A (CP155597.1):533248909-533248935:-
- **COM** `TCAGCTTCCTCTGCTTCCTGGTGTC` — 3 hit(s):
  - target: 7D (CP155595.1):488595619-488595643:-
  - off-target (2): 7A (CP155597.1):533248854-533248878:+, 7B (CP155596.1):516545233-516545257:-

### SPRING_7D_488602306_G_A

- **AS_ref** `GAAACAGATTCCGCCGGGTG` — 1 hit(s):
  - target: 7D (CP155595.1):488602287-488602306:+
  - off-target (0): none
- **AS_alt** `GAAACAGATTCCGCCGGGTA` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **COM** `TGCTAACCTGTCAATCTCACCAACT` — 3 hit(s):
  - target: 7D (CP155595.1):488602356-488602380:-
  - off-target (2): 7A (CP155597.1):533244237-533244261:+, 7B (CP155596.1):516549546-516549570:-

### SPRING_3B_702944779_A_G

- **AS_ref** `AAATGACTAGCACTTCAGGAATTTGCA` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **AS_alt** `AAATGACTAGCACTTCAGGAATTTGCG` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **COM** `GCCAGTCCATACCAACAATCATGTC` — 2 hit(s):
  - target: 3B (CP155607.1):702944848-702944872:-
  - off-target (1): 6B (CP155594.1):688202816-688202840:-

### SPRING_1B_465340928_C_G

- **AS_ref** `ACCGAAGCGGAGGTCGAAGTTG` — 21 hit(s):
  - target: 1B (CP155613.1):465340928-465340949:-
  - off-target (20):
    ```
    1B (CP155613.1):401102030-401102051:+
    1B (CP155613.1):486232949-486232970:+
    CP155610.1:112428914-112428935:+
    CP155610.1:600015732-600015753:+
    CP155610.1:771179973-771179994:-
    3B (CP155607.1):147421723-147421744:+
    3B (CP155607.1):678895787-678895808:+
    3B (CP155607.1):520529366-520529387:-
    3B (CP155607.1):655110305-655110326:-
    CP155604.1:552659628-552659649:-
    CP155601.1:412234699-412234720:-
    6B (CP155594.1):124983094-124983115:-
    6B (CP155594.1):126605910-126605931:-
    7B (CP155596.1):230833588-230833609:+
    7B (CP155596.1):334051821-334051842:+
    7B (CP155596.1):467010676-467010697:+
    7B (CP155596.1):193775412-193775433:-
    7B (CP155596.1):198275110-198275131:-
    7B (CP155596.1):238563118-238563139:-
    7B (CP155596.1):524420002-524420023:-
    ```
- **AS_alt** `ACCGAAGCGGAGGTCGAAGTTC` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **COM** `CCGTTCACCAGACCCTAGCGATCT` — 1 hit(s):
  - target: 1B (CP155613.1):465340865-465340888:+
  - off-target (0): none

### WINTER_4A_731871223_C_G

- **AS_ref** `AAGCATCACAATGTCAGGAAGTTGCAC` — 4 hit(s):
  - target: 4A (CP155605.1):731871197-731871223:+
  - off-target (3): 4A (CP155605.1):730500140-730500166:+, 4A (CP155605.1):730968099-730968125:+, 4A (CP155605.1):731436473-731436499:+
- **AS_alt** `AAGCATCACAATGTCAGGAAGTTGCAG` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **COM** `CGATCGCGTCATCTGTGCCTGA` — 4 hit(s):
  - target: 4A (CP155605.1):731871275-731871296:-
  - off-target (3): 4A (CP155605.1):730500218-730500239:-, 4A (CP155605.1):730968177-730968198:-, 4A (CP155605.1):731436551-731436572:-

### WINTER_6D_495245164_A_G

- **AS_ref** `AGTACCAAGCCAATCAGATTCACAATT` — 1 hit(s):
  - target: 6D (CP155598.1):495245164-495245190:-
  - off-target (0): none
- **AS_alt** `AGTACCAAGCCAATCAGATTCACAATC` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **COM** `CCGTGTGATGTCATAAGATGGTTGG` — 2 hit(s):
  - target: 6D (CP155598.1):495245109-495245133:+
  - off-target (1): 3A (CP155608.1):43448633-43448657:-

### WINTER_7A_417219450_C_T

- **AS_ref** `CTGATGGGACGTGTACCCATCTACTAC` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **AS_alt** `CTGATGGGACGTGTACCCATCTACTAT` — 0 hit(s):
  - target: none (allele-specific primer carries the ALT base)
  - off-target (0): none
- **COM** `GCACAACAAGAGCGGATCCATCG` — 105 hit(s):
  - target: 7A (CP155597.1):417219475-417219497:-
  - off-target (104):
    ```
    CP155614.1:261919578-261919600:-
    CP155614.1:474656006-474656028:-
    CP155614.1:578998258-578998280:-
    1B (CP155613.1):181983335-181983357:+
    1B (CP155613.1):424985522-424985544:-
    CP155612.1:339251223-339251245:+
    CP155612.1:82583668-82583690:-
    CP155612.1:167964779-167964801:-
    CP155611.1:261149428-261149450:+
    CP155611.1:436108908-436108930:-
    CP155610.1:15001096-15001118:+
    CP155610.1:450252372-450252394:+
    CP155610.1:451542741-451542763:+
    CP155610.1:552141648-552141670:+
    CP155610.1:552171070-552171092:+
    CP155610.1:495865322-495865344:-
    CP155610.1:498756954-498756976:-
    CP155609.1:109511418-109511440:+
    CP155609.1:278015630-278015652:+
    CP155609.1:340511228-340511250:+
    CP155609.1:500278747-500278769:+
    CP155609.1:549747769-549747791:+
    CP155609.1:208342034-208342056:-
    CP155609.1:299976844-299976866:-
    CP155609.1:354584198-354584220:-
    CP155609.1:452373741-452373763:-
    3A (CP155608.1):148765368-148765390:+
    3A (CP155608.1):684341239-684341261:+
    3A (CP155608.1):352494817-352494839:-
    3A (CP155608.1):536400234-536400256:-
    3B (CP155607.1):380681302-380681324:+
    3B (CP155607.1):391970542-391970564:+
    3B (CP155607.1):707617229-707617251:+
    3B (CP155607.1):147932156-147932178:-
    CP155606.1:118143442-118143464:+
    CP155606.1:255263139-255263161:+
    CP155606.1:292655990-292656012:+
    CP155606.1:412352024-412352046:+
    CP155606.1:529897654-529897676:-
    4A (CP155605.1):5328181-5328203:+
    4A (CP155605.1):28158312-28158334:+
    4A (CP155605.1):264625812-264625834:+
    4A (CP155605.1):285560040-285560062:+
    4A (CP155605.1):424429575-424429597:+
    4A (CP155605.1):96440259-96440281:-
    4A (CP155605.1):165549668-165549690:-
    4A (CP155605.1):549610689-549610711:-
    CP155604.1:192168436-192168458:+
    CP155604.1:197880816-197880838:+
    CP155604.1:454576840-454576862:+
    CP155604.1:536992435-536992457:+
    CP155603.1:234054765-234054787:-
    CP155603.1:267117562-267117584:-
    CP155603.1:355952009-355952031:-
    CP155603.1:506280669-506280691:-
    CP155602.1:320457240-320457262:+
    CP155602.1:418603256-418603278:+
    CP155602.1:617480218-617480240:+
    CP155601.1:269434820-269434842:+
    CP155601.1:324691108-324691130:+
    CP155601.1:326487195-326487217:+
    CP155601.1:391434683-391434705:+
    CP155601.1:196356999-196357021:-
    CP155601.1:352054159-352054181:-
    CP155601.1:352139781-352139803:-
    CP155600.1:58110454-58110476:+
    CP155600.1:162460740-162460762:+
    CP155600.1:247354343-247354365:+
    CP155600.1:251278616-251278638:+
    CP155600.1:389397260-389397282:+
    CP155600.1:467402077-467402099:+
    CP155600.1:135011437-135011459:-
    CP155600.1:243395750-243395772:-
    CP155600.1:319767637-319767659:-
    CP155600.1:532566171-532566193:-
    CP155599.1:196982462-196982484:+
    CP155599.1:387846485-387846507:+
    CP155599.1:441824667-441824689:+
    CP155599.1:284281713-284281735:-
    CP155599.1:300231347-300231369:-
    6B (CP155594.1):295218672-295218694:+
    6B (CP155594.1):367826738-367826760:+
    6D (CP155598.1):34760460-34760482:+
    6D (CP155598.1):51176817-51176839:+
    6D (CP155598.1):420321188-420321210:+
    6D (CP155598.1):98492993-98493015:-
    6D (CP155598.1):148899901-148899923:-
    6D (CP155598.1):149864389-149864411:-
    6D (CP155598.1):179290104-179290126:-
    6D (CP155598.1):296314635-296314657:-
    6D (CP155598.1):420939700-420939722:-
    7A (CP155597.1):307440922-307440944:+
    7A (CP155597.1):436927815-436927837:+
    7A (CP155597.1):446016234-446016256:+
    7A (CP155597.1):64152733-64152755:-
    7A (CP155597.1):351605149-351605171:-
    7B (CP155596.1):604035572-604035594:+
    7B (CP155596.1):191457359-191457381:-
    7D (CP155595.1):337969189-337969211:+
    7D (CP155595.1):371444234-371444256:+
    7D (CP155595.1):373018552-373018574:+
    7D (CP155595.1):420932939-420932961:+
    7D (CP155595.1):456954609-456954631:+
    7D (CP155595.1):535995890-535995912:-
    ```

## 7. Reproduction

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic

# full 51-locus audit (old vs new code is a checkout difference)
Rscript dev/offtarget-audit.R \
  /root/development/.tmp-epic/omsk/ASM4025681v2.fa \
  /tmp/opencode/omsk \
  /tmp/opencode/offtarget/new \
  /root/development/.tmp-epic/omsk/bowtie/asm

# 7D neighbours (two-row TSV)
Rscript dev/offtarget-audit.R \
  /root/development/.tmp-epic/omsk/ASM4025681v2.fa \
  /tmp/opencode/offtarget/neigh \
  /tmp/opencode/offtarget/neigh-out \
  /root/development/.tmp-epic/omsk/bowtie/asm
```

The report's 24 primers were scanned by one `pattern_hits_batch(c(p, rc(p)), g, 0L)`
call per primer on the same genome object; their sequences and counts are the
`source = report` rows of the companion CSV.

## 8. Limits

- **Different design generations.** The report's 8 assays were designed before
  this change; their primers are not the ones the current selection picks.
  Section 1 reproduces the report exactly; sections 3–4 re-design from the same
  SNP objects. The two must not be read as one before/after on identical
  primers.
- **Two neighbours are outside the 51.** `SPRING_7D_488595588_C_G` and
  `SPRING_7D_488602306_G_A` are reported because they sit next to the 7D lead
  SNP. They are included in §4, not in the 51-locus counts.
- **Exact means 0 mismatches only.** The filter ignores 1-mismatch hits, which
  are handled by the existing specificity/PCR checks. A primer with one exact
  hit may still have near-copies; that is outside this task.
- **Without a genome the check cannot run.** With `genome = NULL` the selection
  has no sequence to scan, and the off-target evidence is `NA`, not a pass.
- **Unknown is not pass.** Five loci return `unknown` because another check
  yields `NA`; their exact-hit maximum is ≤ 1.

## 9. Files

- `R/marker_assemble_kasp.R` — exact screen and doom path.
- `R/marker_checks.R` — COM included in `ot_obs()`.
- `dev/offtarget-audit.R` — cohort audit used for the tables.
- `tests/testthat/test-kasp-checks.R`, `tests/testthat/test-selection.R`.
- `docs/metrics/t-offtarget-filter-2026-12-07.md` — this report.
- `docs/metrics/t-offtarget-filter-2026-12-07-hits.csv` — every primer row,
  report/repro/new, with counts and coordinates.
- Run tables: `/tmp/opencode/offtarget/{old,new}/all.csv`,
  `/tmp/opencode/offtarget/neigh-out/all.csv`.
