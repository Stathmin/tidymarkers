# N-T01 — competitive homologs: evidence plus trap layers, synthetic and wheat

Date: 2026-12-08. Task: sprint 2026-11-30, `N-T01` (night shift).
Branch: `main` (one writer). ADR: `docs/adr/0224-trap-layers-in-the-plan-grammar.md`.
Genome: `ASM4025681v2` (14.7 Gb, 21 chromosomes, A/B/D).

## Goal

Make the competitor machinery one evidence layer plus two policy layers, then
prove on synthetic and wheat data that a primer which lands on a competitive
homolog cannot pass. The checkbox asks for `competitive_homologs()` as evidence
and layers named `traps()` / `reject_on_trap()`; this report names the layers
that actually exist.

## Decision — the layer names are ADR 0224's

ADR 0224 already decided this exact question the day before: there is no
`traps()` and no `reject_on_trap()` in the package, and the ADR explicitly
refuses to add them. The layers are:

| task wording | shipped layer | formals |
|---|---|---|
| evidence | `competitive_homologs()` → `homolog_set` | 5 |
| `traps()` | `marker_traps(traps = NULL, max_mismatch = 1L)` | 2 |
| `reject_on_trap()` | `marker_trap_policy("reject")` | 1 |

Adding the task's two names as aliases would duplicate a public surface the ADR
closed and would let the two spellings drift. The task's intent — evidence plus
layers, a rejecting policy — is met; the spelling is the ADR's. The mapping is
also stated in the `ROADMAP.md` entry.

## API

Evidence (`R/marker_homologs.R`):

```r
traps <- competitive_homologs(
  data.frame(chrom = "Chr2A", start = 1L, end = 600L),
  genome,
  max_homologs = 50L, min_identity = 0.9,
  method = c("minimap2", "blast", "kmer")
)
# homolog_set: homolog_id, chrom, start, end, strand, identity,
#              source, build, sequence; attributes target, method
```

Policy (plan grammar, ADR 0224):

```r
plan <- marker_plan(genome) +
  marker_targets(loci) +
  marker_tech(schemes = "snp") +
  marker_traps(traps, max_mismatch = 1L) +
  marker_trap_policy("reject")          # "penalise", "report"
solved <- marker_solve(plan)
```

A hit adds `trap_hits`, `trap_note` and `trap_policy` to the marker;
`"reject"` moves the marker to `fail` so the solver tries another chemistry,
`"penalise"` moves a non-failing verdict to `warn`, `"report"` records only.
An empty layer (`traps = NULL` or a zero-row set) is the off switch and leaves
the earlier verdict byte-identical.

## Synthetic proof — true A/B/D homeologs

A 600 bp template (`tests/testthat/helper-sequences.R`, seed 2) is copied to
`Chr2A` and one base is changed on `Chr2B` (position 300) and `Chr2D`
(position 100). This is the A/B/D case: same chromosome group, three
subgenomes. `competitive_homologs(method = "kmer")` returns:

```text
evidence: 2 homologs [Chr2B, Chr2D], identity [0.9983, 0.9983],
          source [kmer], build [SYNTH-ABD]
```

The assay is designed on the single-copy `Chr2` template, then screened against
those two homeologs through the plan layers:

```text
base verdict: warn
plan verdict: fail | cause: homolog trap: AS_alt hits homolog H1 (0 mismatches);
  AS_alt hits homolog H2 (1 mismatch); AS_ref hits homolog H1 (1 mismatch);
  AS_ref hits homolog H2 (0 mismatches); COM hits homolog H1 (0 mismatches);
  COM hits homolog H2 (0 mismatches)
silent pass with binding: 0
```

The same chain is a permanent regression in
`tests/testthat/test-competitive-homologs.R` (`a primer that lands on a homolog
trap fails the locus`, `plan trap layers and the batch wrapper agree`).

## Wheat run — 51 Omsk loci, A/B/D

The 51 lead SNPs are screened with `dev/polyploid-traps-omsk.R`. Discovery is
two-stage, so a 14.7 Gb genome stays in minutes:

1. bowtie1 per-chromosome seed prefilter (31-mers every 30 bp, both strands,
   ≤ 3 mismatches), windows with ≥ 2 seed votes;
2. `competitive_homologs(method = "kmer", min_identity = 0.95, max_homologs =
   10)` confirms identity and deduplicates on the shortlist.

A/B/D identity is read from the FASTA header (`chromosome 4D`) and attached to
each trap as `wheat_chrom` / `subgenome`; the columns are new in this task.

- 51/51 loci searched; 7 loci carry 9 traps at ≥ 0.95 identity (0.9601–1.0000).
- Subgenome of the 9 traps: A 4, B 2, D 3.
- 6 traps sit on the locus's own chromosome (tandem/segmental copies); 3 are
  copies on another subgenome, all on D. Strict same-group homeologs
  (5A→5B/5D, 2A→2B/2D) are not recovered at this identity — the seed prefilter
  misses a copy more divergent than ~10% over every 31-mer, so this is a floor,
  not a ceiling.

### Trap coordinates

All coordinates are 1-based in `ASM4025681v2`; each trap is a 301 bp window.

| SNP | locus | trap | chrom | subgenome | start | end | identity |
|---|---|---|---|---|---|---|---|
| SPRING_3B_799857214_A_T | 3B | H1 | CP155607.1 | B | 801665720 | 801666020 | 0.9701 |
| WINTER_6B_29158734_C_A | 6B | H1 | CP155594.1 | B | 29183867 | 29184167 | 0.9967 |
| WINTER_5A_709485324_G_A | 5A | H1 | CP155603.1 | D | 521171453 | 521171753 | 0.9734 |
| WINTER_5A_718411602_A_T | 5A | H1 | CP155603.1 | D | 526614990 | 526615290 | 0.9601 |
| WINTER_5B_623183116_C_T | 5B | H1 | CP155609.1 | D | 25578738 | 25579038 | 0.9601 |
| WINTER_4A_731871223_C_G | 4A | H1 | CP155605.1 | A | 730500016 | 730500316 | 1.0000 |
| WINTER_4A_731871223_C_G | 4A | H2 | CP155605.1 | A | 730967975 | 730968275 | 1.0000 |
| WINTER_4A_731871223_C_G | 4A | H3 | CP155605.1 | A | 731436349 | 731436649 | 1.0000 |
| WINTER_2A_14307489_G_C | 2A | H1 | CP155611.1 | A | 14289702 | 14290002 | 0.9900 |

### Primer binding

`homolog_trap_hits()` searches each primer and its reverse complement in every
trap at ≤ 2 mismatches. `cq` is the script's `2^mismatches − 1` sequence-only
proxy, not a wet ΔCq.

| SNP | primer | trap | chrom:start–end | strand | mm | cq |
|---|---|---|---|---|---|---|
| WINTER_5A_718411602_A_T | AS_ref | H1 | CP155603.1:526615140–526615162 | − | 2 | 3 |
| WINTER_5A_718411602_A_T | AS_alt | H1 | CP155603.1:526615140–526615162 | − | 1 | 1 |
| WINTER_5A_718411602_A_T | COM | H1 | CP155603.1:526615068–526615092 | + | 1 | 1 |
| WINTER_5B_623183116_C_T | COM | H1 | CP155609.1:25578925–25578948 | − | 1 | 1 |
| WINTER_4A_731871223_C_G | AS_ref | H1 | CP155605.1:730500140–730500166 | + | 0 | 0 |
| WINTER_4A_731871223_C_G | AS_alt | H1 | CP155605.1:730500140–730500166 | + | 1 | 1 |
| WINTER_4A_731871223_C_G | COM | H1 | CP155605.1:730500218–730500239 | − | 0 | 0 |
| WINTER_4A_731871223_C_G | AS_ref | H2 | CP155605.1:730968099–730968125 | + | 0 | 0 |
| WINTER_4A_731871223_C_G | AS_alt | H2 | CP155605.1:730968099–730968125 | + | 1 | 1 |
| WINTER_4A_731871223_C_G | COM | H2 | CP155605.1:730968177–730968198 | − | 0 | 0 |
| WINTER_4A_731871223_C_G | AS_ref | H3 | CP155605.1:731436473–731436499 | + | 0 | 0 |
| WINTER_4A_731871223_C_G | AS_alt | H3 | CP155605.1:731436473–731436499 | + | 1 | 1 |
| WINTER_4A_731871223_C_G | COM | H3 | CP155605.1:731436551–731436572 | − | 0 | 0 |

Rule: both AS primers on a trap → `fail`; one AS or the COM alone → `warn`; no
hit → the design verdict stands. 14 loci had an archived primer and were
screened; 37 had none.

- Trap verdicts: 2 `fail`, 1 `warn`, 11 `pass`, 37 `not_screened`.
- Final verdicts: 5 `fail`, 33 `warn`, 5 `unknown`, 8 `pass`.
- The 8 `pass` rows: 2 screened loci with zero hits and zero traps, and 6
  unscreened loci with zero traps. No pass hides a binding, and no pass hides
  an unscreened copy.

### 0 silent pass — checked, not claimed

The run now stops if either invariant breaks, instead of printing a count:

```text
silent pass with binding: 0
pass with an unscreened homolog: 0
```

The first would fire if a locus with `n_trap_hits > 0` kept `pass`; the second
if a locus with `n_homologs > 0` and no archived primer kept `pass`.

### Runtime

**288.2 s wall** for all 51 loci on 4 workers, this host, cold-ish page cache
(the earlier warm-cache run was 175.1 s). Per-locus homolog search: median
22.1 s, range 14.2–29.5 s; single-core sum 1134.8 s. Minutes, not hours.

## Limits

- The seed prefilter is the binding constraint; copies more divergent than
  ~10% over every 31-mer are invisible, so the 7/51 hit rate is a floor.
- 37 of 51 loci have no archived primer in the sprint inputs; their verdict is
  the earlier one, and none of them is `pass` while carrying a trap.
- `competitive_homologs(method = "kmer")` is an ungapped exact-seed engine; the
  wheat run uses it only on the bowtie shortlist. Production polyploid runs
  should use `minimap2` or `blast`.
- `cq` is a sequence-only proxy; it models no Mg²⁺, dNTPs or readout.
- The screen reports sequence binding, not methylation or 3D structure, and
  cannot tell a homeolog from a recent tandem paralog once the sequence matches.

## Reproduction

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic

# synthetic evidence + layers + the 0-silent-pass check
Rscript dev/test.R competitive

# 51 Omsk loci; writes loci.csv, traps.csv, hits.csv, runtime_s.txt
TRAPS_CORES=4 Rscript dev/polyploid-traps-omsk.R \
  /root/development/.tmp-epic/omsk/ASM4025681v2.fa /tmp/opencode/omsk \
  /root/development/.tmp-epic/night-t01
```

## Files

- `dev/polyploid-traps-omsk.R` — A/B/D labels from the FASTA header, and the
  two stop-on-violation invariants.
- `docs/metrics/night-t01-homologs-2026-12-08.md` — this report.
- `tests/testthat/test-competitive-homologs.R` — synthetic evidence + layer
  regression.
- `R/marker_homologs.R`, `R/marker_plan.R`, `R/marker_solve.R` — unchanged; the
  evidence and layer implementation this report exercises.
- `ROADMAP.md`, `docs/INDEX.md` — queue entry and index link.
