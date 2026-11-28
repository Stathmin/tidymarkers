# ADR 0114 — A chunk window is a position before it slices

- Status: accepted
- Date: 2026-11-28
- Builds on: ADR 0068 (a position is judged by its spelling),
  ADR 0051 (a nucleotide length is judged before the design grid)

## Context

`marker_chunk()` is exported and takes `from`/`to`, the window of a haplotype
set to keep. `chunk_slice()` defaulted a missing bound and then used the value
twice, in two functions that truncate in different ways:

```r
substr(ref, from, to)             # truncates the start
cols_of_ref[from:to]              # seq() then truncates every index
```

Measured on the bundled SAT2 transcripts with `from = 350.5, to = 550`:

| field | whole window (350) | fractional window (350.5) |
|---|---|---|
| `nchar(reference)` | 201 | 201 |
| alignment columns | 201 | 200 |
| `variants$pos` range | `1..150` | `6.5..150.5` |

The chunk was internally inconsistent: an alignment one column narrower than
the reference it claims to describe, and variant positions that are not
positions. No message was raised, and the design stage downstream would have
compared bases at shifted coordinates.

## Decision

- A non-`NULL` `from` and `to` are judged by `check_coord()` — one positive
  whole number — before `substr()` or `:` sees them.
- The judged value, not the caller's spelling, is what the slice uses.
- `from = NULL`/`to = NULL` keep their documented defaults (`1` and the
  reference length); the existing "window outside the reference" refusal is
  unchanged and still runs after the bounds are whole.
- A character spelling of a whole number (`"350"`) stays admitted, because
  that is `bad_position()`'s rule for every position (ADR 0068).

## Alternatives rejected

- **Round the bounds.** `350.5` is not a position the caller can have meant;
  rounding invents one silently, which is the defect.
- **Use `seq.int(from, to)`.** It truncates the same way `:` does; the problem
  is the fractional bound, not the sequence constructor.
- **Check only the range.** `350.5` is inside `1..1209`, so a range check
  cannot see it.

## Consequences

- `marker_chunk(from = )`/`to =` reads a whole window or refuses the bound by
  name (`from`, `to`), like the other coordinate arguments (ADR 0051, 0068).
- The chunk's reference, alignment and variant positions now always describe
  the same window.

## Verification

- `tests/testthat/test-alignment.R`: "a chunk window is a position before it
  slices (ADR 0114)" — `350.5`, `to = 550.5` and `"350.5"` are refused; a
  whole window yields 201 reference bases, a 201-column alignment and integer
  variant positions.
- `Rscript dev/test.R alignment` — 62 pass / 0 fail.
