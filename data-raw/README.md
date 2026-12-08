# data-raw — generators, not package data

Every script here is the documented generator for one file in
`inst/extdata/` (or for one registry row set). None of it ships: the whole
directory is excluded by `.Rbuildignore`.

## Rules

1. **One generator, one target.** The header names the source (DOI/key) and the
   exact `inst/extdata/` file it writes. A generator that writes two unrelated
   registries is split.
2. **Proposals are staged, not committed as evidence.** Row proposals go to
   `proposed/`; `merge-proposals.R` is the only writer that folds them into the
   shared registries. Run it as a dry run first, resolve every conflict by
   hand, then `--apply`.
3. **The queue is pruned after a merge.** A proposal that is already present in
   the registry, or was rejected, does not stay in `proposed/`. It is archived
   or deleted; git history keeps the text.
4. **No generated output in `data-raw/`.** A CSV a test reads belongs in
   `inst/extdata/`; a CSV a human reads belongs in `docs/`.
5. **`data-raw/lib/` is for readers of foreign formats only** (`xlsx-read.R`,
   `word97-text.R`), not for shared design code.

## Current state

- 102 generators, one per source/registry.
- `proposed/` keeps 20 files that `R/`, `tests/`, `man/` or a specific
  generator still reads.
- 101 dead proposals and 4 malformed CSVs were removed on 2026-12-08. The dead
  set is in [`proposed-2026.tar.gz`](proposed-2026.tar.gz), with path, status,
  sha256 and byte count in [`proposed-2026-MANIFEST.csv`](proposed-2026-MANIFEST.csv).
- The archive is not a second queue: it is a frozen snapshot. Do not add to it.
