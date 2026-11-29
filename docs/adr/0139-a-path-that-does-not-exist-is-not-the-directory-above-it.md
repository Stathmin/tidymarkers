# 0139. A path that does not exist is not the directory above it

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV189

## Context

`marker_artefact_read(path)` accepts either an artefact directory or the path of
an `artefact.json` inside it. It decided which it had with

```r
dir <- if (fs::is_dir(path)) path else fs::path_dir(path)
```

`fs::is_dir()` is `FALSE` both for a file and for a path that is not there, so a
missing path fell through to `fs::path_dir()` and the reader looked for
`artefact.json` in the *parent* directory. Measured before the fix:

```r
# run1/ is a real artefact; run1/typo-dir is not there
marker_artefact_read(fs::path("run1", "typo-dir"))
#> [1] "No artefact.json in 'run1'; write one with marker_artefact()."
```

and, when the parent is itself a readable artefact, the call returned the
parent's record with no error at all:

```r
x <- marker_artefact_read(fs::path("run1", "typo-dir"))
x$id  #> "abc"        — the id of run1
x$dir #> ".../run1"
```

That is the same class of defect as ADR 0136 (a file with no records) and ADR
0137 (a file that names no record): a mistyped or not-yet-written path answered
with a plausible record instead of a refusal. Every other reader in the package
already refuses a path that is not one existing file and names it; this reader
did not.

The same idiom sits in `marker_import_rocrate()`, which accepts a crate
directory or its `ro-crate-metadata.json`, so a mistyped crate path imported the
parent crate the same way.

## Decision

Both readers refuse a path that does not exist, before they decide whether the
path is a directory or a manifest:

```r
if (!fs::file_exists(path)) {
  abort_msg("Nothing at {.path {path}}; a path that does not exist is not an artefact.")
}
```
(`fs::file_exists()` is `TRUE` for a directory as well, measured on this build;
`fs::dir_exists()` is not needed. The crate reader says `is not a crate`.)

The guard is written at each site rather than shared: the two functions already
diverge in their parameter names, messages and entry points, and a three-line
guard reads better where its noun is.

Nothing else changes: an existing directory is read as before, an existing
`artefact.json` path is still accepted where its directory is, and a directory
without a manifest still refuses with `No artefact.json in ...`.

## Consequences

- A typo in an artefact path now fails at the call, naming the path asked for,
  instead of silently returning the artefact one level up.
- Callers that pass a path before writing it now get the refusal one step
  earlier. `marker_export_outcomes()`, `marker_export_rocrate()` and
  `marker_trace_from_artefact()` pass a directory they already hold, so none of
  them changes behaviour.
- A path that exists but is neither a directory nor readable fails in
  `jsonlite::fromJSON()` as before; this ADR only stops the parent-directory
  fallback.
