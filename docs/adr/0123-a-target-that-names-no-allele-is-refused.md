# ADR 0123 — A target that names no allele is refused, not dropped

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0045 (a position is judged by the value the caller gave), ADR
  0086 (a proportion is judged before it is used), ADR 0113 (one chromosome
  name), ADR 0116 (a requested region is judged before the request)

## Context

`screen_snp_targets()` documents "one row per target SNP" and is the cheap gate
in front of the expensive steps: a gene that scores `0/n` is skipped before
`pick_target_snp()` or `assemble_kasp_assay()` runs. It built its row set with

```r
is_snp <- nchar(ref) == 1L & nchar(alt) == 1L
```

`nchar(NA)` is `NA`, and `which()` treats `NA` as unset. Measured before the fix
on the bundled example region:

| variant table | answer |
|---|---|
| `ref = c("A")` (as read) | 1 row, `n_ok = 16` |
| `ref = NA_character_` | **0 × 0 tibble**, no message |
| `alt = NA_character_` | **0 × 0 tibble**, no message |
| `alt = ""` | **0 × 0 tibble**, no message |
| `pos = NA_integer_` | `check_coord()` error naming `start`, not `pos` |

The first three are the dangerous ones. A variant table is the package's own
schema (`chrom`, `pos`, `ref`, `alt`, one row per ALT), and a missing allele is
a reader or a hand-built table losing a field — exactly the `need_cols()`
situation on the other axis. `need_cols()` checks the key is there; a key with
no value passed. The screen then answered "no SNP is designable here", which is
the same verdict a genuinely hopeless gene gets, so a caller reading `verdict`
cannot tell "nothing to screen" from "screened, doomed". The 0 × 0 shape also
drops the documented columns, so downstream `dplyr` verbs fail on a missing
column rather than on the real problem.

Two smaller copies of the same defect live in the same call:

- `chrom = NA` and `chrom = ""` reached `v$chrom == ch`, which is `NA` or a
  comparison with no rows, so the chromosome was silently skipped.
- A chromosome the genome does not have (`"chr4"` against a `"Chr4"` FASTA)
  reached `genome_seq()`, whose bare-`DNAStringSet` branch indexed by name,
  got `NULL`, and failed inside the S4 dispatcher:
  `unable to find an inherited method for function 'subseq' for signature 'x = "NULL"'`.
  The `marker_genome` branch below it already answered
  `Unknown sequence: <chrom>`; only the set branch did not.

## Decision

- `screen_snp_targets()` judges its variant table before the genome request and
  refuses, naming the row and the column:
  - a `pos` that is not a positive whole number (`bad_position()`, the one
    rule; a numeric spelling such as `"200"` is read, as elsewhere);
  - an `NA`, blank or whitespace-only `chrom`;
  - an `NA` or blank `ref`/`alt` **when the column is present**. The Ensembl
    shape (`ref_genome`, no `ref`/`alt` columns) is untouched: a site with an
    empty ALT set there is monomorphic, not missing.
- `genome_seq()` answers `Unknown sequence: <chrom>` for a bare `DNAStringSet`
  as it already did for a `marker_genome`. A name the genome does not have is
  named, not left to the dispatcher.
- Case is not normalised here. The screen accepts an arbitrary genome FASTA,
  not only TAIR10, so the package's chromosome normaliser would be a rule it
  cannot keep; the message names the name it could not find.

## Consequences

- The screen's answer is one row per input row, or a refusal that names the
  row; "0 × 0" is no longer a possible verdict.
- `screen_snp_targets()` with a well-formed table, including the bundled
  example and the `ref_genome` shape, is unchanged: the new tests run the same
  16 placements and the same `promising` verdict.
- `genome_seq()` has one refusal path for both genome shapes; `test-screen.R`
  pins the message for a `DNAStringSet`.
