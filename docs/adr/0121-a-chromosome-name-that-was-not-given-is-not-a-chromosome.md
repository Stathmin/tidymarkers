# ADR 0121 — A chromosome name that was not given is not a chromosome

- Status: accepted
- Date: 2026-11-30
- Builds on: ADR 0113 (one chromosome rule), ADR 0117/0118 (an allele is
  compared without case), ADR 0116 (a requested region is judged before the
  request), ZV158 (one guard for the chromosome argument)

## Context

`ath_chrom()` is the one place a chromosome name is decided: the VCF readers,
the depth reader, the GRanges bridge, the locale/homeolog tables and the
Ensembl getters all call it. Its documented range is
`"Chr1".."Chr5"`, `"ChrM"`, `"ChrC"`, and it already reads the `chr`/
`chromosome` prefix without case.

Measured before the fix:

| input | `ath_chrom()` |
|---|---|
| `NA_character_` | `"ChrNA"` |
| `""` | `"Chr"` |
| `" 4 "` | `"Chr 4 "` (the prefix is not at the start) |
| `"mt"` / `"MT"` | `"Chrmt"` / `"ChrMT"` (the alias map is case-sensitive) |
| `"Mt"` | `"ChrM"` |

The first two are the dangerous ones: the normaliser **invents** a contig for a
name the caller never gave. Two measured consequences:

- `ensembl_gene()` on a record whose `seq_region_name` is `""` returned a row
  with `chrom = "Chr"` — a gene on a chromosome that does not exist.
- `ensembl_gene()` on a record whose `seq_region_name` is JSON `null` returned
  a **zero-row tibble** with no message: `need_cols()` checks that the key is
  there, and the key *is* there with no value; `tibble()` then drops the row.

Because the normaliser cannot be trusted with a missing name, every reader
repeats the guard it should have inherited: `read_variants_vcf_vroom()` refuses
a blank `CHROM` (`R/marker_io.R`), `read_variants_vcf_va()` refuses a missing
seqname, `as_variant_row()` refuses a blank `chrom`, `read_variant_depth()`
does the same. That is four local copies of one rule — exactly the shape ZV158
removed from the argument side.

The alias case is the same defect at a smaller scale: `"mt"` and `"MT"` are
spellings of the mitochondrial chromosome everywhere else in biology, and the
package already compares the *prefix* without case. A normaliser that answers
`"Chrmt"` for one of them answers with a name outside its own declared range.

## Decision

- `ath_chrom()` returns `NA` for a name that was not given: `NA`, `""` and a
  whitespace-only string. It never fabricates a contig, and it never returns a
  name outside `"Chr1".."Chr5"`/`"ChrM"`/`"ChrC"` for an alias it knows.
- The alias lookup is case-insensitive (`"mt"`, `"Mt"`, `"MT"`, `"ChrMt"`,
  `"chromosomeM"` → `"ChrM"`), and surrounding whitespace is trimmed before the
  prefix is removed, so `" Chr4 "` is `"Chr4"`.
- An unknown name keeps its spelling with the prefix added (`"6"` → `"Chr6"`,
  `"ChrUn"` → `"ChrUn"`): the package does not police a genome it does not
  own, and `"Chr6"` is a user's contig, not an invention.
- `ATH_CHROM_MAP` keeps the case of the TAIR10 deflines, because it is also the
  whitelist `ath_genome()` filters those deflines with; only the lookup is
  case-blind, not the map.
- The Ensembl getters refuse a record with no chromosome name instead of
  returning a row on `"Chr"` or an empty table: `ensembl_gene()` and
  `ensembl_variants()` name the record and the value.
- The readers that already guard keep their message (`no chromosome name`):
  they are now a second line of defence, not the only one.

## Alternatives rejected

- **Keep the invention and rely on the readers' guards.** The Ensembl getters
  are readers too, and they had no guard; a missing name there is the *normal*
  way a schema change arrives (a key whose value is `null`). A guard per reader
  is the duplication ZV158 removed.
- **Return `""` for a missing name.** `""` is not a name either, and every
  downstream `paste()` would build the key `"|250"` — a valid-looking locus.
  `NA` is the value R already has for "absent".
- **Lower-case the map keys.** `ath_genome()` matches Ensembl deflines against
  `names(ATH_CHROM_MAP)`; lower-casing the keys silently drops `ChrM`/`ChrC`
  (the measured failure this change produced on its first attempt). The lookup
  is case-blind instead.
- **Trim inside `check_chrom_name()` only.** The selector is one caller of the
  normaliser; a table's `chrom` column reaches `ath_chrom()` without it.

## Consequences

- A record or a table row with no chromosome is now visible as `NA` or as a
  refusal, never as `"ChrNA"`/`"Chr"`. Nothing else about `ath_chrom()` changed
  for a name that was given.
- `ensembl_gene()` on a `null` field is a refusal instead of a silent empty
  table — one message instead of a table of 0 rows.
- The readers' guards stay (cheap, and their messages are the ones tests pin);
  the normaliser is now safe for a future caller that forgets one.
- A boundary that *filters* by a chromosome name refuses a blank one instead of
  matching nothing: `annotate_variants(gene = list(chrom = ""))` used to return
  an empty table, which reads as "this gene has no variants" (ZV169), and
  `marker_locus_dossier()` blamed a *disagreement* on a dossier whose locus
  simply named no chromosome (ZV168).
- `" 4 "` normalises instead of producing `"Chr 4 "`; `"mt"`/`"MT"` reach
  `ChrM` like `"Mt"` already did.

## Verification

- `tests/testthat/test-ath-genome-cache.R` — "the chromosome normaliser names
  only what it is given": the alias table, `NA`/blank/whitespace, the unknown
  pass-through and idempotency.
- `tests/testthat/test-target.R` — "the Ensembl getters refuse a record with no
  chromosome": `""`, JSON `null`, and the absent-key path.
- `Rscript dev/test.R 'target|ath-genome'` — `[ FAIL 0 | WARN 0 | SKIP 0 |
  PASS 76 ]`.
- `tests/testthat/test-locus-crate.R` — "a dossier that names no chromosome is
  refused, not compared" (`""` and `" "`).
- `tests/testthat/test-annotate.R` — "annotate_variants refuses a gene filter
  with no chromosome" (`""`, `" "`, `NA`).
- `Rscript dev/test.R 'io|depth|annotate|homeolog'` — `[ FAIL 0 | WARN 0 |
  SKIP 8 | PASS 31394 ]`, so no reader that guarded around the normaliser
  changed its verdict.
