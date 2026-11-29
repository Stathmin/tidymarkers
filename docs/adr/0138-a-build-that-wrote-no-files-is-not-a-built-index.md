# ADR 0138 — A build that wrote no files is not a built index

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0137 (a file that names no record is refused, not read as
  empty)

## Context

`marker_fm_index()` builds a Subread FM-index and returns its basename.
`Rsubread::buildindex()` did not build one in a run where the output directory
had no space: it wrote `<basename>.log` only, printed

```
ERROR: Unable to write into the output file. Please check the disk space in the output directory.
No index was built.
```

and then closed with `Index <basename> was successfully built.`, returning
`TRUE`. `marker_fm_index()` believed it and returned the basename.

The damage showed up one call later, inside `specificity_fm()` →
`Rsubread::align()`, which calls `.load.delete.summary(output_file)`; the
summary file is absent, and that helper is

```r
function () {
    opt <- options(show.error.messages = FALSE)
    on.exit(options(opt))
    stop()
}
```

so the caller's error is `Error in .stop_quietly():` with no message, no index
path and no cause. Measured on the tree at `e5da1ea1` with `/tmp` at 96 % (a
15 GB tmpfs), `tests/testthat/test-genome.R` "specificity_fm finds a planted
primer…" failed this way and passed unchanged once `TMPDIR` pointed at a disk
with space, which is how the two symptoms were separated from the package's own
logic.

A successful build writes `<basename>.files`, `.reads`, `.00.b.array`,
`.00.b.tab`, `.lowinf` and `.log`; the failed one wrote only `.log`. The reuse
path already treats `<basename>.files` as the index's existence test
(`cache_present()`), so the check needs no new notion of a complete index.

## Decision

The package checks the index it just asked for, and refuses to call it built
when it is not.

- `check_fm_index()` aborts with `"No FM index at {basename}: Subread wrote no
  index files. The build log {basename}.log says why; a full disk is the usual
  cause."` (class `tidymarkers_fm_index_missing`) unless `<basename>.files`
  exists.
- `marker_fm_index()` calls it after `buildindex()`, before it returns the
  basename and before it reads the log for the non-ACGT notice.
- `specificity_fm()` calls it before `align()`, so a basename that lost its
  files after a build is named by this package rather than by Rsubread's silent
  stop.
- Nothing about index layout, reuse or the non-ACGT warning changes.

## Consequences

- The failure names the basename and the log at the call that asked for the
  index; the third-party silent stop is unreachable through this package.
- A caller that deletes index files under a live basename now gets one sentence
  instead of `Error in .stop_quietly()`.
- Test: `tests/testthat/test-genome.R`, "a missing FM index names the basename,
  not Rsubread's silent stop" — a basename with only its log, the class and the
  message.
- Environment note for the next run: `/tmp` on this machine is a 15 GB tmpfs and
  can be nearly full; `TMPDIR` on the workspace disk makes the Subread and BLAST
  cross-checks pass unchanged (`AGENTS.md`, *Running anything*).
