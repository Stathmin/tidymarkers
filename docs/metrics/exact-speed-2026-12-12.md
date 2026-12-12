# EXACT-SPEED — caps removed, exact pruning, measured on the wheat system

- Date: 2026-12-12
- Branch: detached worktree `calm-panda` (based on `19309a2b`)
- Script: `dev/rht-exact-speed.R <label>` on
  `/root/genomes/iwgsc_v1.0.fna` (14.7 Gb), region
  `chr4B:30 860 000–30 863 000`, alleles Rht-B1a/B1b/B1e/B1p,
  chemistries `kasp,caps`, traps from `competitive_homologs()` (BLAST,
  min identity 0.90), policy `penalise`.
- Same inputs as `dev/rht-system.R kasp,caps`; the probe installs per-stage
  counters with `trace()` on the loaded namespace, so the package is unchanged.

## 1. What changed

| knob | before | after |
| --- | --- | --- |
| `specificity_candidates` | `10` | `Inf` (whole tied frontier) |
| `pair_screen` | `3` | `Inf` (all gate-passing survivors, one pooled pass) |
| `as_beam` | `8` | `Inf` (until the first trio-clean pairing) |

The prunes that replace the caps are proofs, not smaller lists:

- **AS seed screen**: `seed_hits` is a tie-break after every tier margin, so a
  placement that is worse on any tier cannot win through it.  The screen walks
  the frontier tied with the tier leader; the dominated rows leave without a
  genome query.
- **Pair stage**: `COM Tm` has a relaxed floor of -2 C, so an AS placement whose
  mean Tm is above `com_tm_max + 2` cannot pass the Tm gate at any bar.  It is
  skipped before `design_common_primers()` (and its engine calls).
- **Pair stage, genome screen**: the ladder's survivors are already gate
  passers; screening all of them in one pooled pass is the exact "first clean
  pairing wins" rule, with no leader batch and no widened retry.
- **Beam**: the loop stops at the first trio-clean pairing, which is the rule
  the beam always documented.  A finite `as_beam`/`pair_screen` remains a legal
  caller bound and is recorded in the chain (`specificity_candidates$bounded`).

A real searched limit (`in_silico_pcr_pool(max_hits=)`, `blastn
-max_target_seqs`) signals the classed condition `marker_screen_saturated`; a
capped pairing is answered as a failed screen, and the reason is recorded in
`chain$options$saturated`.

## 2. Wall clock and candidate counts

`Rscript dev/rht-exact-speed.R <label>`; one run per side.

| stage | before | after |
| --- | ---: | ---: |
| wall clock (s) | 422.9 | 304.6 |
| AS design calls (`marker_pick_as`) | 5 | 5 |
| AS configurations generated | 1 050 | 1 050 |
| AS placements graded ("considered") | 1 046 | 1 046 |
| AS placements seed-screened (engine) | 60 | 5 |
| COM designs (`design_common_primers` calls) | 6 | 6 |
| COM candidates enumerated | 360 | 360 |
| pooled in-silico PCR calls | 7 | 6 |
| pairings genome-screened | 14 | 12 |
| pattern batches queried | 10 | 9 |
| patterns queried | 46 | 42 |
| uncovered alleles | 0 | 0 |
| saturation conditions | none | 1 (see below) |

The uninstrumented `dev/rht-system.R kasp,caps` baseline on the same inputs
took **465 s** (the probe adds ~10 % for `trace()`); the instrumented pair above
is the like-for-like comparison.

Interpretation:

- **Wall clock: 422.9 s -> 304.6 s (28 % less)** on the same instrumented run
  (the uninstrumented `dev/rht-system.R` baseline was 465 s; `trace()` adds
  about 10 %).  The saved time is the seed screen: 60 placements -> 5, because
  the other 55 were dominated on a tier and could not win.
- **Candidates considered did not shrink.**  `as_generated` (1 050),
  `as_placed` (1 046) and `com_candidates` (360) are identical.  The AS seed
  screen is the one stage that runs fewer queries (60 -> 5), and that is the
  exact prune: a placement worse on any ranked margin cannot win through a
  tie-break.  The genome screen runs fewer *batched repeats*: the old path
  screened the leading 3 and then re-screened them inside the widened pool (14
  entries for 11 survivors), the new path screens 12 survivors once.
- **One saturation fired, and it is a finding, not a failure.**  The run reports
  `blastn -max_target_seqs (rBLAST default) reached its limit (500) for 1
  primer(s)` on the seed tie-break.  The old code read that truncated HSP set as
  an exact count; the new path records it in `chain$options$saturated`.  The
  affected value is a 3'-seed count (a ranking tie-break, not the final gate),
  so the overlap-heavy seed can only be *less* specific than its lower-bound
  count; the final whole-primer screen still runs on the chosen trio.  Removing
  the saturation means changing the tool limit for the seed scan (a larger
  `-max_target_seqs` or a paginated count), which is a separate decision; it is
  not hidden here.  `uncovered` stays 0.
- The answer itself is unchanged: the same shared COM
  (`TGGGTGGCGAAGCTGTCGTC`), the same four `kasp` assignments, and no new failed
  criterion.

## 3. Limits of this report

- It is one locus family, one chemistry set.  The claim is "no candidate was
  dropped by a default cap", not "every genome is faster": the expensive step
  on wheat is BLAST, and the caps never bounded it.
- `design_common_primers()` still returns the 60 candidates closest to the COM
  Tm target (`n = 60L` in the pair stage).  That bound was not named in the
  brief and is not removed here; `COM candidates enumerated` reports it (6 x 60
  before and after).  Removing it means engine calls on every COM candidate
  instead of 60, which is a different (slower) trade than the three caps; it is
  left for a decision, not silently changed.
- `pick_target_snp(specificity_candidates = 10L)` is the target-ranking screen,
  not the design path (`kasp_options()`); its default is unchanged and is not
  counted here.
- Genome-wide scanners now read overlapping range windows
  (`genome_scan_ranges()`); on wheat the screens go through BLAST, so this run
  exercises the range path only in the final reads, not in the indexed scan.
