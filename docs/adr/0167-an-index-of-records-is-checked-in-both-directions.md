# 0167 — An index of records is checked in both directions

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV228
- Builds on: ADR 0165 (a helper no body names is removed or registered)

## Context

`docs/adr/README.md` is the index a reader trusts instead of opening 166 files.
`dev/check-docs.R` already had a rule about it: every index row must name one
record, and the row's status must equal the record's `- Status:` line. That
rule was written from the row side — it iterates the rows it can see.

The other direction was unguarded. On 2026-11-29 ADR 0165 was committed with
its record, its `docs/INDEX.md` entry and its `ROADMAP.md` item, and without a
row in the ADR index. The gate stayed green: 166 records, 164 rows, and the
status loop never looked at the two files it had no row for. The same shape
covered ADR 0166 until this shift added its row.

A one-directional check reads as a complete one. Anyone who runs the gate sees
"the ADR index agrees with every record" and draws the wrong conclusion: what
was checked is "every row agrees", which a missing row satisfies trivially.

## Decision

Every ADR record needs a row, and every row needs a record.

- `dev/check-docs.R` keeps the existing row loop (row → one file, status equal)
  and adds the file loop: each `docs/adr/NNNN-*.md` must appear in an index row.
  The failure names the record's number.
- The check runs on every gate invocation, so a record added without its row is
  red in the same commit that adds it, not at the next release.
- The index stays hand-written. There is no generator: a generated table would
  remove the reviewer's chance to see a new row in the diff, which is the whole
  value of the index in a repo where every decision is an ADR.

## Consequences

- The two failures are distinguishable: a row with no file is "a row that names
  nothing", a file with no row is "a record the index does not name".
- Status drift and coverage drift are now both caught by one gate, so a future
  reader of `dev/check-docs.R` sees the rule stated in both directions.
- Adding an ADR is a four-place edit — record, `docs/adr/README.md`,
  `docs/INDEX.md`, `ROADMAP.md` — and the gate names whatever is missing.

## What this does not decide

- It does not check that the ADR numbers are contiguous or that a number is
  never reused; a withdrawn record keeps its number.
- It does not validate the prose of a row against the record's title, only the
  number and the status.
- It does not change `docs/INDEX.md`, whose orphan rule is a separate check in
  the same gate.
