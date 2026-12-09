# F-TRD-6.4 — the orphan metrics docs F-TRD-1 and F-TRD-6 are now indexed (2026-12-10)

- Task: `F-TRD-6.4`, from the orchestrator finding on `F-TRD-6`: the docs gate
  required every `docs/**/*.md` to be linked from `docs/INDEX.md`, and the
  `F-TRD-1` merge added a metrics document with no index entry.
- Repo: `tidymarkers`; branch `f-trd-6.4-2026-12-10`, cut from `origin/main` at
  `13c9d3b2` (`merge: f-trd-6.3-2026-12-10 into main (steward)`).
- Run: 2026-12-10T00:14 +03:00 (`date -Is`), shift 2026-12-10.
- Interpreter: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
  with `PATH=/opt/R-4.6.1/bin:<repo>/.tools/bin:$PATH`,
  `UNAFOLDDAT=<repo>/.tools/share/oligoarrayaux`,
  `R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`.
- Packages added: none. Model lane: deterministic R; no LLM and no LAYA service.

## The red gate, reproduced on a pristine tree

The branch was cut from `origin/main` with a clean worktree, so this is the
committed state and not a local edit:

```sh
git status --porcelain | wc -l
# 0
git rev-parse origin/main
# 13c9d3b25f345dd49c10822f8523171e818efc45
Rscript dev/check-docs.R; echo "exit=$?"
# docs check FAILED:
#   - docs/metrics/f-trd-1-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
#   - docs/metrics/f-trd-6-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
# exit=1
```

Two files, both real. Each was added by a docs commit that had no index line in
its own scope:

```sh
git log --oneline -1 -- docs/metrics/f-trd-1-2026-12-10.md
# 628ad078 docs(metrics): certify the roadmap-complete marker (F-TRD-1)
git log --oneline -1 -- docs/metrics/f-trd-6-2026-12-10.md
# 2ad23add docs(metrics): record the marker move after the F-TRD-1 merge (F-TRD-6)
```

`F-TRD-6` named the cause itself: its task allowed only the document plus one
ROADMAP sentence, so it could not add the index row. `F-TRD-6.1` and `F-TRD-6.3`
did add theirs, which is why the gate named exactly two files and not four.

The counter the finding quoted is line-oriented (`grep -c` counts matching
lines, and each entry is one line):

```sh
grep -c 'f-trd' docs/INDEX.md        # before the change: 2 (6.1 and 6.3)
grep -c 'f-trd-1-2026-12-10' docs/INDEX.md   # before: 0
grep -c 'f-trd-6-2026-12-10' docs/INDEX.md   # before: 0
```

## The fix

One file the gate reads, `docs/INDEX.md`, got three rows: `f-trd-1`, `f-trd-6`
and this document's own metrics file. Link text and one-sentence description
follow the neighbouring `F-TRD-6.1`/`F-TRD-6.3` rows. The ROADMAP section
`## F-TRD-6.4` was written first, as the task ordered.

## Measured after the change

```sh
grep -c 'f-trd' docs/INDEX.md
# 5
Rscript dev/check-docs.R; echo "exit=$?"
#   ok   325 documents are all linked from docs/INDEX.md
#   ...
# ok: docs graph is consistent
# exit=0
```

`325` is the gate's own count of documents in scope (`docs/**/*.md`,
`vignettes/*.Rmd`, `dev/*.md` and the six top-level files) minus
`docs/INDEX.md` itself, and it now reports every one of them linked. The red
run above scanned `324`: the same set without this document, with two orphans.

## Scope

Targeted gate only, as the task scopes it: `dev/check-docs.R` is the code the
change touches, and it now exits 0. `R CMD check` and the rest of `dev/check.R`
are not this task's move, and no R source, test or data file changed. The full
gate on the merge commit is CI's and the steward's.
