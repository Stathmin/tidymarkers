# 0145. A manifest that holds no record is refused by its path

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV195
- Builds on: ADR 0137 (a file that names no record is refused), ADR 0139 (a
  path that does not exist is not the directory above it)

## Context

`marker_artefact_read()` is the reader for a released artefact directory.  It
checks the *path* before it reads anything (ADR 0139: a path that does not exist
is refused, not answered by its parent), then `artefact_manifest()` resolves
`artefact.json`, refuses a directory without one, reads the file and parses it
with `jsonlite::fromJSON()`.

Nothing between `fs::file_exists()` and `jsonlite::fromJSON()` judged what the
file *held*.  Measured on `3a21eac6`:

```r
# an empty artefact.json (0 bytes), or one holding only spaces
marker_artefact_read(dir)
#> Error: parse error: premature EOF
#>
#>                      (right here) ------^

# a truncated manifest
marker_artefact_read(dir)
#> Error: lexical error: invalid char in json text.
#>                      {oops
#>            (right here) ------^
```

Both messages come from the parser and name neither the artefact nor the file,
so a caller reading twenty artefacts cannot tell which one is empty.  A manifest
that holds no record is not a manifest (ADR 0137), and the reader already owns
the wording for that family - `read_genbank()` and friends refuse a file that
names no record by its path.

## Decision

`artefact_manifest()` hands the file to one shared reader, `read_json_record()`,
which judges the content before the parser sees it:

- a record that is empty or holds only whitespace is refused by its path:
  `` `…/artefact.json` is empty; a file that names no record is not a record.``
- a record the parser cannot read is refused by its path with the parser's error
  as the parent: `` `…/artefact.json` is not JSON this reader can parse.``

The rule lives in one place because the next reader of a written record needs the
same judgement; ADR 0146 is that reader (the RO-Crate metadata document).

A parseable manifest is passed on unchanged, including one that is not an
artefact (`{}`, `null`, `[1]`): the schema refusal of `marker_artefact_read()`
already names the record's own `schema` value, and that message is the better
one.

## Consequences

- An empty or truncated `artefact.json` aborts with the file's path and the
  reason, instead of a bare parser message; `marker_import_rocrate()` inherits
  the same two refusals for `ro-crate-metadata.json` (ADR 0146).
- The parser's own text is still reachable as `err$parent`, so a debugging caller
  loses nothing.
- A valid manifest is read exactly once, as before; the cost is one `trimws()`.
- No artefact that read before stops reading: the new refusals only cover bytes
  that `jsonlite::fromJSON()` rejected.
- ADR 0147 extends the same rule to the other readers of a written JSON record
  (the locus dossier and the `.json` corpus).
