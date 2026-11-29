# 0146. A crate's metadata document is refused by its path too

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV196
- Builds on: ADR 0145 (a manifest that holds no record is refused by its path),
  ADR 0137 (a file that names no record is refused)

## Context

`marker_import_rocrate()` is the reader for an exported RO-Crate.  It refuses a
path that does not exist (ADR 0139), refuses a directory without
`ro-crate-metadata.json`, and then parsed the file with
`jsonlite::fromJSON(readr::read_file(meta_path))`.  Measured on `ebf348d8`:

```r
# 0-byte ro-crate-metadata.json, or one holding only spaces
marker_import_rocrate(dir)
#> Error: parse error: premature EOF
#>
#>                      (right here) ------^

# a truncated document
marker_import_rocrate(dir)
#> Error: lexical error: invalid char in json text.
#>                      {oops
#>            (right here) ------^
```

Exactly the defect ADR 0145 fixed one function away: the parser names neither the
crate nor the file, so a caller reading several crates cannot tell which one is
broken.  The two readers now sit in the same package with the same failure mode,
which is the reason the rule belongs in one function rather than in each caller.

## Decision

`marker_import_rocrate()` reads its descriptor through the same
`read_json_record()` helper as `artefact_manifest()`:

- an empty or whitespace-only document is refused by its path:
  `` `…/ro-crate-metadata.json` is empty; a file that names no record is not a
  record.``
- a document the parser cannot read is refused by its path with the parser error
  as the parent: `` `…/ro-crate-metadata.json` is not JSON this reader can
  parse.``

A document that parses but is not an RO-Crate 1.1 keeps its own refusal
(`Not an RO-Crate 1.1 metadata document.` + the `@context` it found): that
message names what is wrong with the record, and it is the better one.

## Consequences

- An empty or truncated crate descriptor aborts with the file's path and the
  reason, and `err$parent` still carries the parser's text.
- One definition of the rule: a third reader of a JSON record written by another
  process calls `read_json_record()` instead of repeating the guard.
- No crate that imported before stops importing: the new refusals cover only the
  bytes `jsonlite::fromJSON()` rejected.
- The artefact and crate readers now answer the same input with the same shape of
  message, which is what a caller iterating over a run directory needs.
