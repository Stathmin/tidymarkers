# F-TRD-6.1 — the closure is re-measured on the merged marker `f79d7947` (2026-12-10)

- Task: `F-TRD-6.1`, from the orchestrator finding on `T-RD-MARK` after the
  `f-trd-1-2026-12-10` steward merge.
- Repo: `tidymarkers`; branch `f-trd-6.1-2026-12-10`, cut from `origin/main` at
  `4b7d05d6` (`merge: f-trd-6-2026-12-10 into main (steward)`).
- Run: 2026-12-09T23:52 +03:00 (`date -Is`), shift 2026-12-10.
- Interpreter: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
  with `PATH=/opt/R-4.6.1/bin:<repo>/.tools/bin:$PATH`,
  `UNAFOLDDAT=<repo>/.tools/share/oligoarrayaux`,
  `R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`.
- Packages added: none. Model lane: deterministic R; no LLM and no LAYA service.

## What moved

`T-RD-MARK` certified closure at `origin/main` `e08d7031` with marker blob
`c7305623642f17e6444ec15fa5f25359142ca873`, and `/root/night/rethink-T-RD-MARK.md`
told the worker the marker was final: rewriting it would invalidate check 5.
That instruction was true on the branch it was written for, and is history now.

- `557f14e1` merged `f-trd-1-2026-12-10` into `main`; `628ad078` inside it
  replaced the marker with `f79d7947650c7c56b3454907eeff4564d66a700f`.
- `4b7d05d6` merged `f-trd-6-2026-12-10` (this finding's report) and did not
  touch the marker.

```sh
git rev-parse origin/main
# 4b7d05d6b23b5c1fd0e72172110d64af6aa2a508
git rev-parse origin/main:dev/runlogs/roadmap-complete
# f79d7947650c7c56b3454907eeff4564d66a700f
git rev-parse 628ad078^:dev/runlogs/roadmap-complete
# c7305623642f17e6444ec15fa5f25359142ca873
```

| commit | marker blob | open `[ ]` | done `[x]` | deferred `[—]` |
|---|---|---|---|---|
| `9461df57` | `4bb73c58…` | 0 | 175 | 23 |
| `1773b81f` | `2038efe6…` | 0 | 175 | 23 |
| `e08d7031` (old anchor) | `c7305623…` | 0 | 175 | 23 |
| `557f14e1` (`628ad078`) | `f79d7947…` | 0 | 175 | 23 |
| `4b7d05d6` (`origin/main`) | `f79d7947…` | 0 | 175 | 23 |

A zero `grep -c` exits 1, so the `[ ]` exit code is the expected one.

## The six checks, restated for `origin/main` `4b7d05d6`

Check 5 keeps its meaning — an ancestor of `origin/main` carries the closure —
but its marker clause is the merged blob, not the pre-merge one.

| # | command | output | exit |
|---|---|---|---|
| 1 | `git cat-file -e origin/main:dev/runlogs/roadmap-complete` | (no output; object exists) | 0 |
| 2 | `git show origin/main:ROADMAP.md \| grep -c '^- \[ \]'` | `0` | 1 |
| 3 | `git show origin/main:ROADMAP.md \| grep -c '^- \[x\]'` | `175` | 0 |
| 4 | `git show origin/main:ROADMAP.md \| grep -c '^- \[—\]'` | `23` | 0 |
| 5 | `git rev-parse origin/main:dev/runlogs/roadmap-complete` | `f79d7947…` (`c7305623…` = `628ad078^`) | 0 |
| 6 | `git merge-base --is-ancestor 1773b81f origin/main` | (no output; ancestor) | 0 |

The rest of the ancestry chain holds too, and nothing was lost between the old
anchor and `origin/main`:

```sh
git merge-base --is-ancestor 9461df57 origin/main; echo $?   # 0
git merge-base --is-ancestor e08d7031 origin/main; echo $?   # 0
git rev-list --count 9461df57..origin/main
# 18
```

## The marker was not rewritten again

`c7305623` → `f79d7947` is one rework note, two lines added and one removed:

```sh
git diff --stat c7305623 f79d7947
#  c7305623 => f79d7947 | 3 ++-
#  1 file changed, 2 insertions(+), 1 deletion(-)
```

```
-rework: the verdicts replayed at 2026-12-09 22:49 and 22:59 quote the pre-fix
-tree (3 open rows at 858eb4df). On this branch every acceptance clause holds:
+rework: the verdicts replayed at 2026-12-09 22:49 and 22:59 quote the pre-fix
+tree (3 open rows at 191ff151^, where N-T02 was still open; 858eb4df has 2,
+both T-DEBT-CLEAN rows). On this branch every acceptance clause holds:
```

Front matter still reads `sha: 1773b81f`, `branch: t-rd-mark-2026-12-09`,
`open_items: 0`, `done_x: 175`, `deferred: 23`. Editing the marker here would
move the anchor a third time, so this branch leaves it byte-identical.

## Gate status at `4b7d05d6`

`Rscript dev/check.R --no-render` is red — for the two causes `F-TRD-6` already
named, neither introduced by this branch:

1. `shift repair row` — `0604ab7d` is the newest shift and no
   `docs/plans/self-repair-log.md` row names it (task `F-TRD-6.3`). On this
   branch the same check names the branch's own new commit instead, because the
   row is still missing; the cause is unchanged.
2. `docs/artifacts` — `docs/metrics/f-trd-1-2026-12-10.md` and
   `docs/metrics/f-trd-6-2026-12-10.md` are not linked from `docs/INDEX.md`
   (task `F-TRD-6.4`).

This document adds its own `docs/INDEX.md` entry, so it is not a third orphan;
the two named orphans and the repair row stay with their own queued tasks:

```sh
Rscript dev/check-docs.R
# ...
# docs check FAILED:
#   - docs/metrics/f-trd-1-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
#   - docs/metrics/f-trd-6-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
# exit=1
```

The new report is absent from that list, and the same command on a clean
`origin/main` worktree fails identically. `check-docs.R` also passes every other
check on this branch: links, counts, Tm decomposition, ADR index.

## Verdict

- Closure holds on `origin/main` `4b7d05d6`: marker `f79d7947…`, counts
  `0` open / `175` done / `23` deferred, and `1773b81f`, `9461df57`,
  `e08d7031` are all ancestors.
- `c7305623…` is the blob **before** `628ad078`, not the current one, so the
  rethink's check 5 is history as written; the restated check 5 passes.
- The marker moved once, by a factual correction of one rework note, and was
  not rewritten by this branch.
- The internal gate stays red for the two pre-existing reasons above; both are
  out of this task's scope and named by their own task ids.

Artifact: this file. Branch: `f-trd-6.1-2026-12-10`.
