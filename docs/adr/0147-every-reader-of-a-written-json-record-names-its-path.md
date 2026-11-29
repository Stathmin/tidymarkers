# 0147. Every reader of a written JSON record names its path

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV198
- Builds on: ADR 0145 (a manifest that holds no record is refused by its path),
  ADR 0146 (a crate's metadata document is refused by its path too)

## Context

ADR 0145 gave the artefact manifest and the RO-Crate metadata document one
reader, `read_json_record()`, so that an empty or unparsable record is refused by
its path instead of by a bare parser message.  A scan for the same call shape
(`jsonlite::fromJSON(readr::read_file(path), simplifyVector = FALSE)`) found
three more readers that still passed raw text to the parser:

- `locus_dossier_read()` (`R/marker_locus_crate.R`), the reader behind
  `marker_locus_dossier()` and the locus-crate chain;
- `ingest_read_json()` (`R/marker_ingest.R`), the `.json` corpus path of
  `marker_ingest_literature()`;
- `outcomes_attach()` (`R/marker_export_outcomes.R`), which reads back the
  metadata of a crate this package wrote.

Measured on `02e85eaf`, an empty `dossier.json` and an empty `corpus.json` both
abort with `Error: parse error: premature EOF`, and a truncated one with
`lexical error: invalid char in json text`; neither names the file.  A caller
reading a directory of dossiers, or ingesting several sources, cannot tell which
file is empty.  The dossier reader in particular already refuses a wrong schema
and a missing chromosome by path, so the one failure a user is most likely to hit
(the editor left the file empty) is the only one that does not.

## Decision

All three read through `read_json_record()` (`R/marker_artefact.R`):

- an empty or whitespace-only record is refused by its path
  (`` `…/dossier.json` is empty; a file that names no record is not a record.``);
- a record the parser cannot read is refused by its path, with the parser's error
  as `parent`.

Nothing else changes: a parseable document reaches the same schema, contract or
corpus checks in the same order, so the more specific message keeps priority.

`ensembl_gene()` and `marker_target()` keep their own parse: they read a cache
this package wrote for an online response, where the bare parser error is a
debugging aid rather than a user-facing refusal, and the Ensembl schema check
already names the record.  The corpus `.json` path keeps its top-level-array
refusal, which is the message a caller needs for a well-formed but wrong shape.

## Consequences

- An empty or truncated dossier or corpus JSON aborts with the file's path and
  the reason; the parser's text stays in `err$parent`.
- One definition of "a JSON record this package can read" for every reader of a
  written record; the next reader calls it instead of writing a fourth guard.
- A valid file is read once, as before; the cost is one `trimws()`.
- No file that parsed before changes meaning: the new refusals only cover bytes
  that `jsonlite::fromJSON()` rejected.
