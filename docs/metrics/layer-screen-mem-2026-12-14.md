# Layer-screen memory and the two follow-ups — 2026-12-14

Worktree `tidymarkers-mem` at `25666a80` (branch `avoid-layer-2026-12-11`).
R 4.6.1 (2026-06-24). One profiled wheat run, one artefact.

## 1. The commit under test

`25666a80 fix(profile): memory travels with time; counters are measured, not
declared`:

- `counters.json` carries `peak_rss_bytes` (VmHWM), `mem_by_stage`
  (`lobstr::mem_used()` before/after every stage) and `session_caches`;
- `screen_system()` counts BLAST queries where they happen
  (`screen_blast_hits()`), not with a literal, and reports `design_screens`;
- the deferral is layer-keyed (`plan$defer_specificity`), so CAPS inside a
  system no longer confirms every candidate pair with its own whole-genome
  PCR; the one screen owes that confirmation (`caps_confirm`);
- the hit cache evicts FIFO from an order vector.

Enforcement added on top: `dev/check-profile.R` requires the three memory
fields for every run dated on/after 2026-12-14 (`mem_by_stage` has a row per
stage in `stages.csv`; a budget only when `TIDYMARKERS_MEM_BUDGET_BYTES` is
set); `dev/check-wheat.R` requires `design_screens == 0`, `blast_calls == 1`
and prints the peak and the five largest stage deltas; `dev/rht-system.R`
records `design_screens` as a counter.

## 2. Tests (cheap, no wheat genome)

`tests/testthat/test-memory-profile.R`:

- blast counter: the engine is mocked to go out twice; `blast_calls` is 2.
- deferral: a CAPS system reads `design_screens == 0`; the same engine with
  `defer_specificity = FALSE` scans (> 0).
- FIFO: `HIT_CACHE_SLOTS + 10` puts keep `length(order$v) <= slots`, drop the
  oldest and keep the newest.
- `profile_write()` writes the three memory fields (read back from JSON).

RED on the parent `6d0e6af7` (`pkgload::load_all`; the same test file):

```
Error in screen_blast_hits(...): object 'count_genome_blast' not found
Expected `as.integer(sys$screen$design_screens)` to be identical to 0L.
Error in design_caps_marker_engine(...): unused argument (defer_specificity = FALSE)
Error: object 'cache_put' not found
Expected `is.numeric(rec$peak_rss_bytes) && rec$peak_rss_bytes > 0` to be TRUE.
Expected `rec$mem_by_stage` to have type "list". Actual type: "NULL"
```

GREEN on `25666a80`: `[ FAIL 0 | WARN 1 | SKIP 0 | PASS 13 ]`.

## 3. The one profiled wheat run (after T1-T10)

Command:
`TIDYMARKERS_WHEAT_GENOME=/root/genomes/iwgsc_v1.0.fna Rscript dev/rht-system.R kasp,caps`
(log `/tmp/opencode/wheat-final4.log`, EXIT 0).

Artifact: `docs/metrics/profile/2026-12-14-rht-kasp-caps-codominant/`.

VERIFIED design_screens = 0, genome_screens = 1, blast_calls = 1
(`counters.json`, `screen`).
VERIFIED peak_rss_bytes = 1359937536 B (1.27 GB); the baseline run held
20946516 kB (20.9 GB) — 1/16th.
VERIFIED elapsed_s = 1188.5 against the 2730 s baseline; wall 1156.7 s.
VERIFIED unique_primers = 131, duplicates = 38, dropped = 0, cache_hits = 0.
VERIFIED largest mem_by_stage deltas (MB): blast_index +75.9,
design_system +36.8, write +32.0, genome +16.2, traps +0.7, plan +0.2.
VERIFIED rejected_by_system = 1 (Rht-B1e caps, `caps_one_product` answered
fail with 0 products); dropped = 0.
VERIFIED the stage table has one `mem_by_stage` row per `stages.csv` stage
(`dev/check-profile.R` green).

## 4. The KASP blocks (REF and ALT at each marker's own site)

VERIFIED (quoted from the run):

```
$kasp$`Rht-B1b`      $kasp$`Rht-B1e`      $kasp$`Rht-B1p`
        REF ALT              REF ALT              REF ALT
B1a      90  NA       B1a     142  NA       B1a     157  NA
B1b      NA  90       B1b      NA  NA       B1b     157  NA
B1e      NA  NA       B1e      NA 142       B1e     157  NA
B1p      NA  NA       B1p     142  NA       B1p      NA 157
```

Each ALT arm products only on its own allele. The REF arm products on the
alleles whose base under its 3' end is the REF base: for Rht-B1e's marker (a
minus-strand primer ending at chr4B:30861562) that is Rht-B1a and Rht-B1p
(Rht-B1p's C>T sits at 30861559, outside the 20 nt span); for Rht-B1p's marker
the span ends at 30861559, so B1a/B1b/B1e product and only B1p (its own T) does
not. The separation table says the same: `ref_on` lists exactly those alleles.

## 5. The CAPS blocks, the rejection and the suite

VERIFIED CAPS blocks (PRODUCT is the amplicon; DIGEST is the discrimination):

```
Rht-B1b: PRODUCT 272 on all four; DIGEST 129+143 on B1a/B1e/B1p, 272 on B1b
Rht-B1p: PRODUCT 270 on all four; DIGEST 128+142 on B1a/B1b/B1e, 270 on B1p
```

Rht-B1e caps was refused: `marker_screened_out: caps_one_product answered
fail (products: 0)` (its dCAPS pair does not amplify its own allele), and it
is listed under `rejected_designs`; `rejected_by_system` = 1.

VERIFIED suite (one candidate per ALT allele):

```
  allele  scheme candidate  rank com                 gate_status
1 Rht-B1b caps           1    NA <NA>                pass
2 Rht-B1e kasp          52     1 CTCGGGTACAAGGTGCGGG pass
3 Rht-B1p caps           1    NA <NA>                pass
```

Limitation stated, not hidden: in this worktree the suite's CAPS signal is the
pair's PRODUCT width, so the two caps candidates show the same vector on every
allele. Their discrimination is the DIGEST block, which the matrix records;
scoring selection on the digest is the ADR-0236 signal work on the
`curious-circuit` branch, not merged here. The separation table already reports
`separates = FALSE` for those caps products.

## 6. Exact off-targets (T8)

VERIFIED per marker exact-site counts (all sites compared, the intended target
subtracted): Rht-B1b kasp AS_ref 1 / AS_alt 0 / COM 1 (intended AS_ref);
Rht-B1e kasp AS_ref 1 / AS_alt 0 / COM 0 (intended COM); Rht-B1p kasp AS_ref 1
/ AS_alt 0 / COM 1 (intended AS_ref). Rht-B1p's COM hit is the exact 4D
homoeolog site the layer screen recorded; it is counted once, not twice.

## 7. Feature annotation (follow-up 1)

`data-raw/annotations/rht-b1-iwgsc.gff3` is committed with both REST URLs in
the header and the note that `/lookup/id` answers GCA951799155v1
(23156849-23159304) — a different assembly, never mixed with IWGSC v1.0.

`dev/rht-system.R` reads it through `marker_features()` (no network at run
time) and renders the Rht-B1p KASP marker with the gene drawn:
`dev/out/rht-b1p-kasp.png`.

VERIFIED feature row (printed by the run):

```
  chrom    start      end strand   name type
1 chr4B 30861268 30863723      + Rht-B1 gene
```

## 8. Matrix vs haplotype panel (follow-up 2)

VERIFIED: the window builder substitutes every haplotype row of that allele
(`system_haplotype_windows()` now takes the plan's haplotype table); an allele
with no variant at the marker's position is the reference there and the REF
cell is a product, not NA. Test
"an allele with no variant at the marker's site is the reference there":
a marker at p, an allele whose variant is at p+12 → `REF` cell `90`, `alt1`
at p → `NA`.

VERIFIED why the wheat REF column is NA on B1b/B1e: the REF arm's footprint
at the anchor site (Rht-B1b, chr4B:30861571) is 30861552-30861571. B1b carries
T at 30861571 (its 3' base) and B1e carries T at 30861562, both under the
primer, so exact in-silico PCR fails — the matrix is right. The panel's "REF
arm primes B1a, B1b and B1e" is stated at chr4B:30861559 (Rht-B1p's marker),
where the REF footprint ends at 30861559 and does not cover 30861562 — at that
site it also products. The two agree once the site is named; the matrix's REF
column is the anchor design's site, not every allele's own site.
