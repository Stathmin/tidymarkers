---
name: perf-audit
description: Run a performance audit/fix on a slow R path with staged tests, background cohorts, one writer, and a byte-identical verdict proof.
---

# Performance audit — fast loop, slow proof

Use when a task says "tail", "profile", "Rprof", "budget", "s per locus", or
"why is this slow". `r-profiling` explains how to read the profile; this skill
explains how to run the task without burning 20 minutes in `sleep`.

## Rules

1. **One writer, one worktree.** Work in your own worktree; never edit the
   main checkout while another session owns it. Commit and push the branch;
   merge-steward merges. Do not self-merge, do not force-push.
2. **Test ladder.** After every edit:
   - targeted: `Rscript dev/test.R bowtie` or `... specificity-pcr` (<60 s);
   - smoke: 3 loci, verdicts compared;
   - overlap: 35 loci, byte-identical vs the N-T02 run;
   - full cohort: 51 loci, **once**, at the end.
   Do not jump from an edit to the 51-locus cohort.
3. **No `sleep` polling.** Start the long cohort with `nohup`, write PID/log,
   then do useful work. Check once with a bounded wait (≤120 s); if it is not
   done, continue with tests/docs and check later. `sleep 120/240/90` is not a
   measurement.
4. **Profile before and after.** State one hypothesis from
   `dev/profile.R` (`self.csv` + `frames.csv`), reproduce it on the smallest
   case, fix, re-profile on the same input/interval. A profile claim without a
   call count is a guess.
5. **Semantic exits only.** Do not weaken `-k`, do not concatenate genomes, do
   not change the acceptance to make the number pass. Preferred order:
   cheap doomed path first; then `bowtie1 -m N` only with
   `suppressed = off-target` defined and byte-identical verdicts.
6. **Record the run.** In the artefact: wall time, test invocations and their
   time, cohort runtime per shard, median/max per locus, verdict changes with
   the run they were compared against, and every command.
7. **Stop rule.** If 10 minutes pass without a test or verdict signal, stop,
   write state to `/tmp/opencode/handoff-<task>.md`, and report. At 70% context,
   compress and hand off.

## Commands

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
export TMPDIR=/root/development/.tmp-epic

# targeted tests first
Rscript dev/test.R bowtie
Rscript dev/test.R specificity-pcr

# profile
Rscript dev/profile.R run .tmp/probe/tail.R
Rscript dev/profile.R stacks .tmp/prof/tail/tail.rprof

# cohort, in the background, not in a sleep loop
TIDYMARKERS_BOWTIE_WORKERS=2 nohup Rscript dev/omsk-kasp-repro.R \
  /root/development/.tmp-epic/omsk/ASM4025681v2.fa /tmp/opencode/omsk \
  out.csv /root/development/.tmp-epic/omsk/bowtie/asm "<ids>" \
  > /tmp/opencode/cohort.log 2>&1 &
```

## Acceptance template

- targeted tests: `<n>` runs, `<seconds>` total;
- smoke 3: verdicts `<same/changed>`;
- overlap 35: `<same/changed>`, run compared against;
- full 51: median `<s>`, max `<s>`, longest shard `<min>`;
- profile: before `<s>` → after `<s>` on the same input;
- no `-k` relaxation, no genome concatenation;
- artifact path and `git log` sha.
