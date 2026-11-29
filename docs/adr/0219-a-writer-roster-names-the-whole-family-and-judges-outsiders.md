# ADR 0219 — A writer roster names the whole family, and a writer outside it is a finding

- Status: accepted
- Date: 2026-11-30
- Related: ADR 0035, ADR 0120, ADR 0216, ZV255, ZV288

## Context

`dev/check-writers.R` holds one roster, `write_primitive`, of the calls that
create a file. A top-level unit that calls one of them must also call a guard
(`refuse_links`, `declared_path`, `declared_index`) before the first write.
The rule itself is sound; the roster was not.

It named three of the eight readr writers: `write_csv`, `write_lines`,
`write_file`. `write_tsv`, `write_delim`, `write_csv2`, `write_excel_csv`,
`write_excel_csv2` and `write_rds` were absent. `R/marker_locus_crate.R` line
844 calls `readr::write_tsv()`, and the gate read that call as nothing.

The second half is the one ADR 0216 already named for reductions: a roster
judged one way only answers "is this call a writer?" but never "is this call a
writer the roster forgot?". A body calling an unlisted writer passed in silence,
and the roster could only shrink in coverage while staying green.

Measured on a copy (ADR 0218), with `R/probe.R`:

```r
probe_tsv  <- function(x, p) readr::write_tsv(x, p)
probe_json <- function(x, p) save_json(x, p)
```

The gate at `HEAD` named neither. The patched gate reports
`undeclared writer (guard it, or add to dev/writers.yml): probe_tsv` and
`writer outside the roster (add it to write_primitive, or to not_a_writer): probe_json (save_json)`.

## Decision

1. The roster names the whole family of a writer the package uses, not the
   members that happened to appear first. The readr writer set is now complete
   in `write_primitive`.
2. The roster is judged in both directions. `foreign_writers()` walks every
   unit and reports a call head that reads like a writer (`^(write|save|export)`)
   and is neither on the roster nor defined in `R/`. A locally defined writer is
   exempt because its own body is judged; a head that only reads like a writer
   goes into `not_a_writer` with a reason.
3. The pass line states the second direction, so a green run says how many
   outsiders were found: `0 writer(s) outside the roster`.

## Consequences

- The live tree stays green: 36 writers, 27 guarded, 9 registered, 0 outside.
- A new writer import (`write_json`, `saveRDS` wrappers, a future readr
  function) turns the gate red by name instead of passing unread.
- The exemption list is deliberately empty. A false positive is fixed by adding
  a reason, not by narrowing the pattern, so the pattern stays a claim about
  names and the list stays a claim about specific heads.
- Coverage of the roster is now provable: the self-test carries one probe for
  each direction (`tsv_writer` for the family, `save_json_call` for the
  outsider).
