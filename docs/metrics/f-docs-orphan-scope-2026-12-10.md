# F-DOCS-ORPHAN-SCOPE — a document-plus-one-ROADMAP-sentence scope cannot pass `dev/check-docs.R` (2026-12-10)

- Task: `F-DOCS-ORPHAN-SCOPE`, the orchestrator finding raised from `F-TRD-6.4`:
  the docs gate fails any unlinked `docs/**/*.md`, while the `F-TRD-1` and
  `F-TRD-6` task scopes forbade touching `docs/INDEX.md`.
- Repo: `tidymarkers`; branch `f-docs-orphan-scope-2026-12-10`, cut from
  `origin/main` at `10cb1746` (`merge: f-trd-6.4-2026-12-10 into main (steward)`).
- Run: 2026-12-10T00:26:54+03:00 (`date -Is`), shift 2026-12-10.
- Interpreter: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`,
  with `PATH=/opt/R-4.6.1/bin:<repo>/.tools/bin:$PATH`,
  `UNAFOLDDAT=<repo>/.tools/share/oligoarrayaux`,
  `R_LIBS_SITE=/opt/R-4.6.1/lib/R/library`.
- Packages added: none. Model lane: deterministic R; no LLM and no LAYA service.

## The rule the gate enforces

`dev/check-docs.R` (lines 104–117) builds the set of documents in scope —
`README/AGENTS/CONTRIBUTING/ROADMAP/NEWS/VALIDATION`, `vignettes/*.Rmd`,
`dev/*.md` and `docs/**/*.md` — and fails every member that is not a link
target of `docs/INDEX.md`:

```r
index <- "docs/INDEX.md"
indexed <- doc_targets(index)
scope <- setdiff(docs_scope(), index)
orphans <- scope[!scope %in% indexed]
if (length(orphans)) {
  for (o in orphans) note(o, ": orphan doc (not linked from docs/INDEX.md)")
}
```

A document therefore becomes legal only when a second file, `docs/INDEX.md`,
names it. A scope that allows "the document plus one ROADMAP sentence" allows
two files and the gate reads three; the document is an orphan by construction.

## Measured red on a pristine `13c9d3b2`

A detached worktree at the commit the finding names, with no local edit:

```sh
git rev-parse HEAD
# 13c9d3b25f345dd49c10822f8523171e818efc45
git status --porcelain | wc -l
# 0
Rscript dev/check-docs.R; echo "exit=$?"
# docs check FAILED:
#   - docs/metrics/f-trd-1-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
#   - docs/metrics/f-trd-6-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
# exit=1
```

Each file came from a commit that never opened the index:

```sh
git log -1 --format='%H %s' -- docs/metrics/f-trd-1-2026-12-10.md
# 628ad07897539262027987f10b0076daec61d3d1 docs(metrics): certify the roadmap-complete marker (F-TRD-1)
git log -1 --format='%H %s' -- docs/metrics/f-trd-6-2026-12-10.md
# 2ad23add9371d1940f60238f22bbc334108f64bd docs(metrics): record the marker move after the F-TRD-1 merge (F-TRD-6)
git show --stat --oneline 628ad078
#  ROADMAP.md                         |  21 ++++++
#  dev/runlogs/roadmap-complete       |   3 +-
#  docs/metrics/f-trd-1-2026-12-10.md | 140 +++++++++++++++++++++++
git show --stat --oneline 2ad23add
#  ROADMAP.md                         |   4 +-
#  docs/metrics/f-trd-6-2026-12-10.md | 221 +++++++++++++++++++++++
```

Neither stat lists `docs/INDEX.md`. The cause is in the scope, not in the
author: `F-TRD-6`'s ROADMAP section records that its task allowed only the
document and one ROADMAP sentence.

## The permitted commit shape reproduces the orphan

On the same pristine `13c9d3b2` worktree, a copied document plus one appended
ROADMAP sentence — exactly the two files the scope allows, no index row:

```sh
cp docs/metrics/f-trd-1-2026-12-10.md docs/metrics/scope-demo-2026-12-10.md
printf '\n**Demo sentence.** ...\n' >> ROADMAP.md
git status --porcelain
#  M ROADMAP.md
# ?? docs/metrics/scope-demo-2026-12-10.md
Rscript dev/check-docs.R; echo "exit=$?"
# docs check FAILED:
#   - docs/metrics/f-trd-1-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
#   - docs/metrics/f-trd-6-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
#   - docs/metrics/scope-demo-2026-12-10.md: orphan doc (not linked from docs/INDEX.md)
# exit=1
```

The demo file was removed and `ROADMAP.md` restored (`git status --porcelain`
→ `0`) after the run. The third orphan is the finding: the gate does not care
that the scope omitted the index row, and the next task inherits the red
instead of the task that caused it.

## Why the neighbours escaped, and where the fix landed

`F-TRD-6.1` and `F-TRD-6.3` also added metrics documents, but their scopes
included the index row, so the gate named exactly two files and not four.
`F-TRD-6.4` added the three missing rows (`70b3874d`, count corrected in
`8f431233`) and merged as `10cb1746`. On the tip of the current `origin/main`:

```sh
git rev-parse HEAD
# 10cb17467d570581de9101f3e2dfecc6df02c1fd
Rscript dev/check-docs.R; echo "exit=$?"
# ok   325 documents are all linked from docs/INDEX.md
# ok: docs graph is consistent
# exit=0
```

## The rule adopted

The gate cannot be satisfied from inside that scope, so the scope is what
changes. `CONTRIBUTING.md`, under **Documentation**, now states:

> A change that adds a file under `docs/` must add its `docs/INDEX.md` row in
> the same change; `dev/check-docs.R` fails an unlinked document, so a scope of
> "the document plus one ROADMAP sentence" is not sufficient.

This document is the proof of the rule: it is a `docs/**/*.md` file, so its own
`docs/INDEX.md` row and the ROADMAP section are part of the same change.

## Measured after this change

```sh
grep -c 'f-docs-orphan-scope' docs/INDEX.md
# 1
Rscript dev/check-docs.R; echo "exit=$?"
# ok   326 documents are all linked from docs/INDEX.md
# ok: docs graph is consistent
# exit=0
```

`326` is the main count `325` plus this document.

## Scope

Targeted gate only, as the task scopes it: `dev/check-docs.R` is the code the
change touches, and it exits 0 on this branch. The full gate, `R CMD check` and
the merge are the steward's and CI's move. No R source, test, data or package
metadata changed.
