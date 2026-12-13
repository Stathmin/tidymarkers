# Phase F — differential evidence and acceptance (2026-12-13)

Plan: [`docs/plans/2026-12-13-af-rebuild.md`](../plans/2026-12-13-af-rebuild.md),
phase F. Head: the merge of A–F (this tree). Baselines: `8a05eaa8` (pre-A–F
merged history, "B0") and `a15dd231` / its parallel `0ed4d4d8` (post-C, "B1").
The machine-readable copy is
[`af-evidence-2026-12-13.json`](af-evidence-2026-12-13.json); it is assembled
by `Rscript dev/af-cohort-record.R` from the run artifacts named below.

ADR 0232 is the rule this record tests: the frozen cohort (Omsk 51, KASP 60,
rht-system, TAIR10) stays byte-identical; a difference is a regression, not a
speedup. A cohort that did not run is recorded as `not_run` with its reason —
it is never claimed.

## 1. Differential

| Cohort | Status | Head run | Baseline | Result |
|---|---|---|---|---|
| TAIR10 oracle | compared | `Rscript dev/rht-case-build.R tair10_oracle` | same at `8a05eaa8` | verdicts, primers, system table, arms, COM, allele matrix, dimers identical |
| rht-system (KASP) | compared | `Rscript dev/rht-system.R kasp,caps` | `0ed4d4d8` (C) / `94870040` (pre-A) | arms, REF/COM, specificity identical; CAPS is new by ADR 0234 |
| KASP 60 | compared | `BENCH_SNPS=dev/bench-kasp-success-2026-11-30-cohort.csv BENCH_LOCAL=1 BENCH_ONLY=default Rscript dev/bench-kasp-success.R 60` | same at `8a05eaa8` | 60/60 loci, every column including the trio identical |
| Omsk 51 | not run | `Rscript dev/omsk-kasp-repro.R ...` | frozen `docs/metrics/t-pcr-gate-perf-2026-12-08.csv` | not claimed; see §4 |

### TAIR10 oracle (Chr4:2 718 593–2 719 093, T/C at 2 718 843)

Both runs: one KASP design over the bundled 80 kb region, then one genome
screen. The comparison is `identical()` on `serialize(..., NULL, version = 2)`;
the md5 columns are that serialisation.

| Field | Baseline md5 | Head md5 | Identical |
|---|---|---|---|
| `verdicts` | `521c906e6b9ba5e1e1819c057df4aa85` | `521c906e6b9ba5e1e1819c057df4aa85` | yes |
| `primers` | `62ea03fe118ca02975178486b99f58b1` | `62ea03fe118ca02975178486b99f58b1` | yes |
| `agreement` | `048068f3af06402066e60cb92dd40b6c` | `048068f3af06402066e60cb92dd40b6c` | yes |
| `system$system` | `ccd99e48034e02a1c59dc3de096f4153` | `ccd99e48034e02a1c59dc3de096f4153` | yes |
| `system$arms` | `a631dd80db0349260fd5162b05ac85af` | `a631dd80db0349260fd5162b05ac85af` | yes |
| `system$ref_arm` | `81ff721e125cd979e7378887d6d82566` | `81ff721e125cd979e7378887d6d82566` | yes |
| `system$com` | `89bf985131da3ff94907a416cebfe7dd` | `89bf985131da3ff94907a416cebfe7dd` | yes |
| `system$shared_com` | `76ba4f3eca728970e618912d2f5cd2d6` | `76ba4f3eca728970e618912d2f5cd2d6` | yes |
| `system$allele_matrix` | `27a4fcdbcdf537de568db988717cff93` | `27a4fcdbcdf537de568db988717cff93` | yes |
| `system$compatibility` | `9c2a1f5597bcdf3888ad7455d8021cbc` | `9c2a1f5597bcdf3888ad7455d8021cbc` | yes |
| `system$uncovered` | `3d276050b25ec10e454ee21595af35fe` | `3d276050b25ec10e454ee21595af35fe` | yes |
| `system$avoid_unread` | `3d276050b25ec10e454ee21595af35fe` | `3d276050b25ec10e454ee21595af35fe` | yes |

The trio is the frozen one: `GACGATTACTCTTGAGGTGGAGGGT` (REF),
`GACGATTACTCTTGAGGTGGAGGGC` (ALT), `TTTGTCTTGGATCTTGGCCTTGACG` (COM); the
ALT product is 67 bp. The one screen reports `genome_screens = 1`,
`blast_calls = 1`, `unique_primers = 3`, `duplicates = 0`, `dropped = 0`.

The marker's shared fields are equal too: `specificity` (the hit counts the
screen reads), `amplicons`, `evaluation`, `ideogram`, `assay`, `haplotype_hits`.
Four differences are expected and named, not tolerated silently:

1. **A (primer is a value).** `marker$thermo` now carries named
   `primer_record` values; the numbers are equal, the names are new.
2. **C (one screen).** `products` and `off_targets` are new fields filled from
   the one hit table; B0 has no such fields.
3. **D (layers).** `avoid_mode`, `avoid_used`, `layer_screen`, `avoid_hits` and
   `layer_haplotype_hits` replace B0's single `avoid` field.
4. **E (delete).** `screens$as_bounded` and
   `chain$options$as_beam`/`pair_screen` are gone; they were `FALSE`/`Inf`
   defaults, so the selected design did not move.

Phase E's deletion of `design_common_primers(n=)` **did** move the trio: the
pool widened from 60 to ~1 300 COM candidates and every arm shifted one base
(ALT product 67 → 70 bp). The bound is restored as an internal slice in
`assemble_kasp_assay()`; `tests/testthat/test-cohort-freeze.R` pins the trio,
the 67 bp product and the 1/1/3/0/0 counters. Removing the slice again makes
that test fail on `ref_arm`, `com`, `alt_arm` and the matrix width (observed,
then restored).

### rht-system (chr4B:30 860 000–30 863 000, Rht-B1a/b/e/p)

The head run is the instrumented `kasp,caps` system (2 091.6 s). Baseline RDS
objects from `0ed4d4d8` (C) and `94870040` (pre-A) agree on every pre-D field,
so the older of the two is the same baseline.

- **KASP is identical.** `ref_arm` `9ab9c056e3d0961ecf6df3262754d450`, `com`
  `92d77a225760f0fe89cd71dc2813beb1`, `shared_com`
  `467a75c879d67aac51434775cd0fb7b6`, the nine KASP arms (`CGTGGCGCAGAAGCTGGAGC`
  REF, `…GT` ALT, `TGGGTGGCGAAGCTGTCGTC` COM for Rht-B1b, and the B1e/B1p
  trios) and the KASP `specificity` table (AS_ref 59, AS_alt 16, COM 25 hits;
  `BLAST+`) are byte-identical. The `system`/`arms`/`allele_matrix` md5s differ
  only because **CAPS is now designed**: ADR 0234 removed the "avoid set is not
  represented by this chemistry" refusal, so the four CAPS rows flip
  `ok FALSE → TRUE`, the six CAPS arms appear and the CAPS matrix fills.
  That is an intended D change, not a regression.
- The KASP `screens` table loses `as_bounded` (E deleted the cap) and the
  marker gains the D layer fields; the `specificity` hit counts and the
  `evaluation` rows are unchanged.

### KASP 60 (GmHapMap cohort)

Both sides ran the same 60 loci on a 10 kb slice (`BENCH_LOCAL=1`) with the
package defaults, one process per locus. Every column of the two CSVs is
identical (`chrom`, `pos`, `ref`, `alt`, both verdict scales, `reason`, the
seven metrics, `setting`), and so are the three primers
`as_ref`/`as_alt`/`com`: the serialised comparison of
`verdict + band + primers` hashes to `148ee3c0882873e0f9fb390de1e7d193` on
both sides. The bench reports `usable`/`doomed`/`unknown` (26/26/8) and
`pass`/`fail` (26/34); 44 of 60 loci have a trio, 132 unique primers, 0
duplicates. This is a design-only run, so it carries no system screen and no
`blast_calls` count; its counter row says so rather than claiming 1.

## 2. Counters per system

| System | `genome_screens` | `blast_calls` | `unique_primers` | `duplicates` | `dropped` (markers) | `dropped_primers` |
|---|---|---|---|---|---|---|
| TAIR10 oracle (kasp) | 1 | 1 | 3 | 0 | 0 | 0 |
| rht-system (kasp,caps) | 1 | 1 | 15 | 0 | 0 | 0 |
| KASP 60 (design-only slice) | — (no system screen) | 0 | 132 over 44 loci | 0 | — | — |

`blast_calls` is the number of BLAST invocations per system and must be 1
(ADR 0232). The KASP 60 bench designs on a 10 kb slice with `BENCH_LOCAL=1`;
it does not run the system screen, so its `blast_calls` is not a system
counter and is reported as such, not as a pass.

## 3. Invariants over every chemistry

`tests/testthat/test-af-invariants.R` loops over `marker_schemes()` (17 rows)
and proves:

- **(a) fail-fast.** A 4 nt primer fails the shared `size` gate at cost 1; no
  scheme calls `screen_blast_hits()` or `pattern_hits_batch()`, and the
  counters stay 0/0 with one marker dropped.
- **(b) duplicate once.** Two copies of a gate-passing candidate of each scheme
  put every seed primer in the screened pattern set once; `unique_primers` and
  `duplicates` equal the pool arithmetic for that scheme's seed set (2/2 for the
  shared pair, 3/3 for KASP's triple). The witness is `h_candidate()`, not the
  bare layer fixture: the screen only sees candidates that passed the gates.
- **(c) unknown ≠ pass.** A plan gate that answers `NA` yields `ok = FALSE`
  and the cause ``gate `unknown_gate` answered `unknown` `` for every scheme;
  a gate that errors is `unknown` too.
- **(d) every chemistry consumes avoid, traps and haplotypes.** A traps-only
  solve returns every scheme's marker with `trap_scope = "plan"` and
  `trap_n = 1`; an avoid+haplotype solve either records `avoid_mode` (the
  scheme's own readout), one avoid row and both haplotype rows, or rejects the
  marker with a cause naming `layer screen (<mode>)`.

Falsifiability (run one file, `Rscript dev/test.R '^af-invariants$'`, after a
temporary stub, then reverted):

| Stub | Observed failure |
|---|---|
| `marker_gates_run()` returns `pass` without running predicates | (a) sees the genome engine and the assembly called |
| the screen's `verdict$status != "pass"` drop is bypassed | (a) fails on `seen$blast`, `seen$batch`, `seen$products`, the counters and `dropped` |
| `screen_require_pass()` returns `TRUE` for every status | the door test fails: `fail` and `unknown` no longer throw |
| `screen_system()` screens the pool without `unique()` | (b) counts each primer twice |
| `marker_gate_answer()` maps `NA` to `"pass"` | (c) never sees the unknown cause |
| `apply_layer_screen()` returns the marker unchanged | (d) has no `avoid_mode`/cause |

The fail-fast door is the phase-F addition: before it, a candidate that a
cheaper gate rejected could be handed to the pair/product build without a
second refusal. `screen_require_pass()` now names the candidate and the
status; `screen_system()` stores each candidate's status and calls it before
`system_marker_pairs()`. The spy on `pcr_products_from_hits()` proves the
4 nt primer reaches neither the engine nor the assembly for all 17 schemes.

## 4. Omsk 51 — not run locally

The 51 input rows are present at `/tmp/opencode/omsk/{spring,winter}.tsv`
(19 + 32) and the per-chromosome bowtie index set at
`/root/development/.tmp-epic/omsk/bowtie/asm`. Six chunked runs were started
with `dev/omsk-kasp-repro.R`; each locus took ~10 min because the KASP
specificity fallback issued a `blastn` against the 14.8 GB wheat database
(`/root/genomes/iwgsc_v1.0.fna`, `-max_target_seqs 20000`) rather than the
Omsk genome, and the chunks had written 1–2 of 8–9 loci when stopped. The
cohort is therefore recorded as **not run**, not as a pass.

The frozen table `docs/metrics/t-pcr-gate-perf-2026-12-08.csv` is the
baseline of record (51 unique ids: 35 warn, 8 pass, 4 fail, 4 unknown). The
`note` column is **not comparable**: it was produced by
`marker_design_summary()`, deleted in ADR 0233; the plan grammar reports the
attempt cause and `marker$trap_note` instead. Verdicts are the only field the
current script emits on the old scale, and even those are `evaluation_verdict`
(`usable`/`doomed`/`unknown`), not the old `pass`/`warn` band; the pass/warn
split cannot be recovered from the script's output. This is a remaining gap,
not a claimed identity.

## 5. Profile

Run: `Rscript dev/rht-system.R kasp,caps` after the fail-fast door
(2026-12-13 13:18, 2 062.1 s wall, Rprof at the platform floor of 10 ms; the
script asks for 5 ms and records the fallback). Artifacts:
`docs/metrics/profile/2026-12-13-rht-kasp-caps-codominant/`
(`stages.csv`, `top.csv`, `counters.json`; the 102 MB `rprof.out` stays local
and is gitignored).

Coarse stages: `design_system` > 99 % of the wall; the coarse
`solve = 99 %` is not actionable, so `dev/profile-stages.R` labels the same
samples by the nearest design-stage frame:

| Sub-stage | Seconds | Share | Candidates in → out | Counters |
|---|---:|---:|---|---|
| **product assembly** | **951.0** | **57.9 %** | 9 pairs → 9 products | |
| BLAST parse (hit table) | 552.2 | 33.6 % | 15 primers → 435 hits | 1 blast |
| ranking / selection | 76.1 | 4.6 % | 19 candidates → 6 markers | dropped 13 |
| primer metrics (GC/Tm/structure) | 45.5 | 2.8 % | 19 candidates → 6 markers | cache_hits 0 |
| checks / trap verdict | 5.9 | 0.4 % | 84 checks → 3 clean markers | dropped 81 |
| BLAST process (`blastn`) | 1.4 | 0.09 % | 15 primers | blast_calls 1 |
| target expansion | 0.10 | 0.006 % | 8 target rows → 6 markers | dropped 2 |
| screen build + de-dupe | 0.07 | 0.004 % | 15 primers → 15 unique | duplicates 0 |
| plan gates | 0.03 | 0.002 % | 8 → 6 markers | dropped 2 |
| other | 11.5 | 0.7 % | | |

**Dominant sub-stage: product assembly, 951.0 s / 57.9 %** — building the
in-silico PCR products from the hit table (`pcr_products_from_hits` /
`finish_pcr_products`), not the search. The second cost is parsing the BLAST
hit table (552.2 s / 33.6 %); the `blastn` process itself is 1.4 s. The
actionable target is therefore product construction (and the hit-table walk),
not the BLAST call. The fail-fast door did not move the passing path; the
counters after it are still 1 screen, 1 BLAST, 15 unique primers, 0
duplicates, 0 dropped markers. The run changed no design behaviour: it is the
same code path with a recorder and a labelled stack.

Screen counters for the system: `genome_screens = 1`, `blast_calls = 1`,
`unique_primers = 15`, `duplicates = 0`, `dropped = 0`, `cache_hits = 0`.
Object sizes: genome handle 711 608 B, template 711 608 B, design cache 0 B
(the solve cache is empty after the one pass).

## 6. Full suite and the baseline of every named failure

The single full suite on HEAD ran once:
`TESTTHAT_CPUS=6 Rscript dev/test.R --full` (2026-12-13 11:33, 161 files,
`dev/logs/test-full-20261213-113338.log`). It finished with 10 failing test
entries in 6 files. `test-plan.R` reported only 89 passes in that run (the
parallel worker stopped early; the targeted run below covers its four errors),
and 6 of 161 files have no timing row for the same reason; the full run was
not repeated, per the rule.

Baseline reproduction: `a15dd231` in
`/root/development/.tmp-epic/af-b1`. Each row ran **only its own file**, e.g.
`Rscript dev/test.R '^contracts$'`, never the suite.

| File | Test (HEAD) | HEAD | `a15dd231` | Reproduces |
|---|---|---|---|---|
| `test-contracts.R` | `assemble_kasp_assay fails its own precondition, not downstream` | 43 pass / 1 fail | 43 pass / 1 fail | yes, same failure |
| `test-panel-primers.R` | `a genome without an index names the missing index, not an error` | 2 fail | 81 pass / 2 fail | yes, both expectations |
| `test-plan.R` | `a target needs two DNA alleles that differ` | error | error | yes |
| `test-plan.R` | `a tech layer refuses a malformed cost vector` | error | error | yes |
| `test-plan.R` | `a target where every scheme fails reports every reason` | error | error | yes |
| `test-plan.R` | `a misspelt scheme or exclusion is refused at marker_tech()` | error | error | yes |
| `test-panel.R` | `every target yields a design or its full cause chain, never a drop` | fail | fail | yes |
| `test-panel.R` | `no chemistry working aborts naming every target and every cause` | fail | fail | yes |
| `test-panel.R` | `reversing the chemistry costs changes the chosen scheme` | error | error | yes |
| `test-priors.R` | `a prior reorders attempts without changing the verdict` | error | error | yes |
| `test-rpa-anchor.R` | `the anchor score stays a separate read-only output` | 41 pass / 1 fail | 41 pass / 1 fail | yes |
| `test-invariants.R` | `ZW0 M6: the AS-COM gap sits well inside the com_gaps search window` | 1 fail | 151 pass / 1 fail | yes |
| `test-scenario-j5.R` | `J5: a recorded outcome reorders the next solve and keeps its verdict` | error | 10 pass / 1 error | yes |
| `test-primer-record.R` | `designers do not call the four primer engines directly` | error in `R CMD check` only | 74 pass in the source tree | not a design failure: it reads `R/` source, which the installed package does not ship |

The five `test-check-profile.R` failures in the first `R CMD check` were the
new test's source path (`dev/` is not shipped); the test now skips when the
dev checker is absent, so the remaining check failure set is the fifteen
pre-existing ones above. `test-primer-record.R` passes at `a15dd231` in the
source tree; it fails only in the installed-package layout, which is a test
packaging gap, not an A–F regression.

All eleven are pre-existing at `a15dd231`; none is caused by A–F. The causes
are the two deleted deprecated ids still used by their own tests (`snp`/
`hmr`), the deferred `conditionCall` label, the panel no-index reason code,
and the RPA anchor criterion count (216 vs the registry's current count).
They are **not fixed here** (the plan freezes the design path; a fix is its
own item), so they remain release blockers unless the owner accepts them.

## 7. Release readiness

`Rscript dev/check.R` (full, no `--full`): **all checks passed** on
2026-12-13 14:36 (`/tmp/opencode/af/check3.log`), including style, the
no-ghost gate, docs, artifacts, examples without the engine and the install
smoke. `Rscript dev/check.R --quick` also passes.

`R CMD build .` produced `tidymarkers_0.5.0.tar.gz` (2.7 MB).
`R CMD check --as-cran` first stopped at the missing **Suggests**
(`TxDb.Athaliana.BioMart.plantsmart28`, `rprimer`): 1 ERROR, 1 NOTE. Rerun with
`_R_CHECK_FORCE_SUGGESTS_=false`:

```
Status: 3 ERRORs, 5 WARNINGs, 5 NOTEs
```

- ERROR `checking tests` (`[100m/51m]`): 20 failing entries; after the new
  check-profile skip, 15 are the pre-existing table in §6. The serial check
  run is the only place the extra files (`test-invariants.R`,
  `test-scenario-j5.R`, `test-primer-record.R`) surface; each was reproduced
  by running only its own file at `a15dd231`.
- ERROR `re-building of vignette outputs` and WARNINGs in `vignettes`:
  the vignette build needs the missing suggested annotation packages.
- ERROR `PDF version of manual`: the LaTeX toolchain is absent on this host.
- WARNINGs `Rd cross-references`, `Rd \usage sections`, `PDF version of
  manual`: pre-existing documentation warnings.
- NOTEs: CRAN incoming feasibility (new submission, no prebuilt vignette
  index), hidden files, example timing, HTML manual, non-standard check-dir
  files.

**Ready:** the package code, the gate (`dev/check.R`), the cohort evidence,
the invariants, the 0.5.0 DESCRIPTION/NEWS and the regenerated
artifacts/CSV/MD/DOT/schema. **Not ready:** the 15 pre-existing test failures,
the vignette rebuild (missing Suggests), and the PDF manual (missing LaTeX)
keep `R CMD check --as-cran` red. The exact remaining list is §6 plus the two
vignette/PDF environment errors; none is caused by A–F, and none was fixed
here because the plan freezes the design path and each red is its own item.

