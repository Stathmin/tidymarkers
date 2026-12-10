# 2026-11-30 — The presentation numbers, measured against the repository

Status: accepted (audit). Measured at `0bd993e9` on `main`; every value below
was re-read from the named artefact, not copied from the slide.

The criteria row was re-measured at `669fceb0` (T4-213-STALE, 2026-12-10): the
tree now returns 216, and the section below dates that change. Every other row
is the 2026-11-30 measurement.

## Why this exists

The tidymarkers presentation quotes eight numbers: 20 schemes, 5 families,
216 criteria, 134 sources, 369 provenance rows, 149 tests, 38 MCP tools and
version 0.4.1. A slide is not evidence. This audit names the repository
artefact behind each number, prints the value measured now, and marks the four
claims that no longer match the tree. Nothing here lowers a threshold or edits
a number to fit the slide: a stale claim is corrected in the presentation, and
a claim that the code cannot reproduce is named as such.

## The table

| Claim | Source in the repository | Measured 2026-11-30 | Status |
|---|---|---|---|
| 20 schemes | `marker_schemes()` (`R/marker_scheme_registry.R`) | 20 rows | matches |
| 5 families | `marker_schemes()$family` | **17** distinct families | does not match |
| 216 criteria | `marker_criteria()`; `inst/extdata/criterion_provenance.csv` | 216 rows in both | matches |
| 134 sources | `inst/extdata/scientific_sources.csv` | 134 rows | matches |
| 369 provenance rows | `inst/extdata/science_ledger.csv` | **377** rows | stale (+8) |
| 149 tests | `tests/testthat/test-*.R` | **192** files, 1749 `test_that()` blocks | not reproducible |
| 38 MCP tools | `dev/check-mcp-parity.R` | 37 read-only + 1 mutating = 38 | matches |
| 0.4.1 | `DESCRIPTION` `Version:` | 0.4.0, with `NEWS.md` opened at `0.4.1 (в работе)` | unreleased |

Three of the numbers come from the tool paper's own claims table
(`.tmp-sdd/zy17/paper1-tool.md`, rows 19–20): "Twenty schemes across five
families, one calling convention" and "134 sources, 369 ledger rows,
128 verified". The other five are presentation-side counts.

## What each number actually counts

### 20 schemes — matches

`marker_schemes()` returns 20 rows: `primer`, `snp`, `indel`, `multi`, `lax`,
`duplex`, `asq`, `caps`, `arms`, `hrm`, `castpcr`, `crispr`, `dpcr`,
`indel_size`, `lamp`, `rpa`, `sanger`, `snapshot`, `ssr`, `taqman`. Each row
carries its family, readout, zygosity and amplicon semantics, so the count is
the registry itself, not a hand-kept list.

### 5 families — does not match (17)

The registry's `family` column holds 17 values: `kasp` (4 members: `snp`,
`indel`, `multi`, `lax`), and one each of `arms`, `asq`, `caps`, `castpcr`,
`crispr`, `dpcr`, `hrm`, `indel_size`, `lamp`, `multiplex`, `primer`, `rpa`,
`sanger`, `snapshot`, `ssr`, `taqman`.

"Five families" is a paper-level grouping (allele-specific PCR, fragment
length, isothermal, CRISPR, digital/sequencing) that the package does not
encode and this audit cannot reproduce from code. Either the slide says
"17 families" or it names the five prose groups as a grouping of convenience
and says so. As written it contradicts `marker_schemes()`, which is what a
reader will check.

### 216 criteria — matches (213 when this audit ran)

`marker_criteria()` has 216 rows, and `inst/extdata/criterion_provenance.csv`
carries exactly one provenance row per criterion (216 data rows). The two
counts agreeing is the point of the provenance gate: a criterion cannot exist
without a named source or a declared exemption.

The number that produces it:

```sh
Rscript -e 'pkgload::load_all(".", quiet = TRUE); cat(nrow(marker_criteria()), "\n")'
```

The 213 this audit measured at `0bd993e9` was correct for that tree. Three
later commits each added one criterion and its provenance row, so the tree has
held 216 since `dd154835` (2026-12-06):

| Added row | Commit | Date | Change |
|---|---|---|---|
| `as:gate:gate_as_selfcomp` | `451b8680` | 2026-12-05 | `fix(kasp)`: the AS stage gates its own self-complementarity |
| `as:tier:tier0` | `50b0adab` | 2026-12-05 | `feat(select)`: prefer a clean AS pair over discrimination (R2-T.4) |
| `pair:tier:tier0` | `dd154835` | 2026-12-06 | `feat(select)`: prefer a multiplex-clean AS+COM trio (R2-T.6) |

So 213 is not an exclusion of three unlisted rows and not an approximation:
it is the count at an older commit. The slide says 216.

### 134 sources — matches

`inst/extdata/scientific_sources.csv` holds 134 registered sources. One row is
`DOI-UNRESOLVED` (`lamp_mismatch_scan_negative`), a documented negative search
rather than a paper, which is why the count is 134 and not 133.

### 369 provenance rows — stale (377 now)

`inst/extdata/science_ledger.csv` is the source → extract → use → test ledger.
369 was true through `d82260e7` (2026-11-26); two later commits added rows in
the same day: `6f4e4496` (375) and `1ae5d660` (377). The slide's 369 is a
snapshot, not a defect — but it is eight rows behind, so the sentence "369
ledger rows" understates the evidence base and is corrected to 377.

The ledger is not the same thing as `criterion_provenance.csv` (216 rows):
the first records which extract each source contributes and which test reads
it; the second records where each criterion's bar comes from. Quoting one
number for both would be wrong in either direction.

### 149 tests — not reproducible

The tree has 192 `tests/testthat/test-*.R` files and 1749 `test_that()`
blocks. Historical file counts bracket 149 without hitting it: 130 files at
`01751f38` (2026-11-06) and 161–163 files at the 2026-11-26 commits that held
the 369-row ledger. So 149 is either a much older snapshot or a subset count
(for example one family's files), and this audit cannot name which. The slide
should quote the count it can source — 192 test files, or the per-run
`[ FAIL | WARN | SKIP | PASS ]` line from the release leg — and drop 149.

### 38 MCP tools — matches

`Rscript dev/check-mcp-parity.R` reports `annotations: 37 read-only,
1 mutating`, and every handler calls a documented package export. 38 is the
number of registered tools, which is what the slide means.

### 0.4.1 — unreleased

`DESCRIPTION` says `Version: 0.4.0`. `NEWS.md` opens at `0.4.1 (в работе)`,
so 0.4.1 is the version under development, not a released one. The slide can
say "0.4.1 (in development)" or quote 0.4.0; a bare 0.4.1 reads as a release.

## What the corrected slide says

- 20 schemes across 17 registered families (five prose groups of convenience).
- 216 criteria, each with a provenance row.
- 134 sources, 377 ledger rows (as of 2026-11-30).
- 192 test files; per-run test totals are quoted from the release leg.
- 38 MCP tools: 37 read-only, 1 mutating.
- version 0.4.1 in development over released 0.4.0.

## Boundaries

- The audit reads the working tree at `0bd993e9`; the ledger and source counts
  move with every extract commit, so the numbers in the table are dated.
- "Five families" is not declared wrong as a scientific grouping — it is
  unverifiable from the package, which is why it cannot stand next to a
  `marker_schemes()` count without a note.
- Nothing in this audit changes a threshold, a criterion or a validation
  claim; it only decides which numbers the repository can defend.
