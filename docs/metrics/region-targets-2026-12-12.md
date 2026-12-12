# REGION-TARGETS — multi-chromosome system, a multi-range region, and the wheat run

- Date: 2026-12-12
- Branch: `shiny-tiger` (based on `6463a325`)
- Decision record: [ADR 0230](../adr/0230-a-system-searches-every-declared-range.md)
- Script: `dev/rht-system.R kasp,caps` on
  `/root/genomes/iwgsc_v1.0.fna` (14.7 Gb), region
  `chr4B:30 860 000–30 863 000`, alleles Rht-B1a/B1b/B1e/B1p, traps from
  `competitive_homologs()` (BLAST, min identity 0.90), policy `penalise`.

## 1. What the system answers

| allele | role | chrom | pos | ref | alt | scheme | ok | discrimination |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Rht-B1a | ref | chr4B | 30 861 562 | A | A | kasp | TRUE | — |
| Rht-B1b | alt | chr4B | 30 861 571 | C | T | kasp | TRUE | 0.675 |
| Rht-B1e | alt | chr4B | 30 861 562 | A | T | kasp | TRUE | 0.985 |
| Rht-B1p | alt | chr4B | 30 861 559 | C | T | kasp | TRUE | 0.632 |

`uncovered: none`. `shared_com: TGGGTGGCGAAGCTGTCGTC`. Every allele is designed
on `kasp`; `caps` was in the allow-list but not needed (`avoid_unread: none`,
because the ladder never reached it).

The allele × arm product matrix is the template-matched screen (the shipped AS
primers carry a deliberate stabiliser, so the matrix rebuilds the arm with
`make_as_primer()`):

| allele | REF | Rht-B1b | Rht-B1e | Rht-B1p |
| --- | --- | --- | --- | --- |
| Rht-B1a | — | — | — | — |
| Rht-B1b | — | 90 | — | — |
| Rht-B1e | — | — | 142 | — |
| Rht-B1p | — | — | — | 157 |

A dash is not a failed product: the arm was designed at a different allele site,
so it is not applicable to that row's window (the alleles are four sites in the
gene, not one SNP). The diagonal is the discrimination.

The one-tube dimer table has three cross failures, so the system does **not**
claim a clean four-arm tube:

```
REF x ALT_Rht-B1e   -7.762  FALSE
ALT_Rht-B1b x ALT_Rht-B1e  -8.501  FALSE
ALT_Rht-B1e x ALT_Rht-B1p  -4.109  FALSE
```

## 2. Profile — where the time goes

`Rprof(interval = 0.01)` on the full run (the R process only; `blastn` children
are waited on, so their wall is not attributed):

| bucket | time | share |
| --- | --- | --- |
| `kasp_design_impl` | 12.61 s | 69.5 % of R CPU |
| `dplyr::mutate` (inside it) | 6.96 s | 38.4 % |
| S4 construction (`initialize`, `validObject`, `is`, `standardGeneric`) | ≈ 5.8 s | ≈ 32 % |
| `genome_seq` / `snp_template` / `get_region` | 0.09 / 0.05 / 0.05 s | < 1 % each |
| `pattern_hits_blast` / `specificity_blast` / `in_silico_pcr_pool` | 0.13 / 0.50 / 0.68 s | < 4 % each |

The wall is dominated by `blastn`, not by R: a traced run names the passes.

| pass | per call |
| --- | --- |
| `homolog_blast` (traps, one call) | 16.9 s |
| `specificity_blast` seed screen (10 primers, per allele) | 16.7–18.4 s |
| `pattern_hits_blast` pair screen (3–6 patterns, per allele) | 14.7–25.4 s |
| `specificity_blast` final screen (3 primers, per allele) | 9.1–17.1 s |

So a correct profile names two costs, not one: ~18 s of R CPU in the designer
(dplyr and S4 object construction), and the rest in BLAST genome passes. The
per-allele genome window read is **not** a cost (`snp_template` 0.05 s), and
the whole chromosome is never read per allele (`genome_seq` 0.09 s): the BLAST
database answers the genome question, so the "re-read the chromosome" win is
already in place on this path.

## 3. Safe wins and measured wall clock

Same functional code, same genome, same alleles; the only difference is the
batching switch.

| run | final specificity | wall |
| --- | --- | --- |
| before | one pass per allele (3 passes) | **402 s** |
| after | one pass over all 9 arm primers (1 pass) | **389 s** |

The 13 s (3.2 %) is the two removed genome passes and the per-marker `BPPARAM`
reused by the batch; it is small because the three designs' seed and pair
screens (the other six passes) still dominate. Those are not safe to batch: the
seed screen ranks the AS candidates before the pair ladder and the pair screen
selects the surviving pairing, so moving either across alleles changes which
candidate wins, not just how fast it is measured. The earlier 181.5 s run is
**not** comparable: it predates the per-target avoid slice and had two alleles
uncovered, so it did less work.

What was implemented:

- **one genome window per distinct locus per call** — `system_windows()` caches
  by `chrom:pos`, so a homoeolog set reads each window once for the matrix;
- **one solve cache** — every allele plan shares the cache, so the region
  candidates are designed once, not once per allele;
- **per-target avoid slice** — the union avoid table is filtered to the target's
  chromosome and the target's own allele is dropped, so a 4D row never becomes
  a 4A offset and a cached design is the same design;
- **batched final primer screen** — a KASP design defers its whole-primer
  `specificity_of()` call, and `system_specificity()` runs it once over every
  marker's arm primers with the same `BPPARAM`.

## 4. Evidence

- `tests/testthat/test-region-targets.R` — 20 expectations: three ranges over
  three chromosomes, the `ref == alt` skip, the named empty-region refusal, the
  chr4A/chr4B/chr4D system with three targets, and the region candidate
  reported in `region_results`.
- `Rscript dev/test.R 'region-targets'` — 20 pass / 0 fail.
- `Rscript dev/check.R` gates: user-api, formals, api-size, mcp-parity, docs,
  dev-scripts, examples-clean, terminals, casts and writers — exit 0.
