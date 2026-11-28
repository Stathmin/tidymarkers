# ADR 0117 — A site class judges the reference allele

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0071 (a region bound is a coordinate before the cast),
  ADR 0083 (the Ensembl record is judged before the cast)

## Context

`marker_site_class(ref, alts)` is exported, documented as "@param ref REF allele
(a single base)", and its answer is not a comment: `assemble_kasp_assay()` writes
it to `out$site` (`R/marker_assemble_kasp.R:629`), `marker_checks()` reads
`site$n_alt`, and the marker's exported `site$class` is what the report says
about the site.

The function judged the ALT roster and took `ref` as given:

```r
ref <- as.character(ref)[1L]
alts <- as.character(alts)
alts <- alts[!is.na(alts) & nzchar(alts)]
alts <- alts[alts != ref]
```

Measured on the committed helper:

- `marker_site_class("AC", "A")` — a one-base deletion — returned
  `class = "biallelic", disc = TRUE`. The design code routes the same locus to
  the indel path (`is_indel <- ref_len != alt_len`), so a deletion was designed
  as an indel and reported as a SNP site.
- `marker_site_class("AC", c("A", "GT"))` did the same.
- `marker_site_class("a", "A")` returned `biallelic`: a REF-only site (lower
  case is the same allele as upper case) was read as a SNP site. `toupper()` on
  alleles is the house rule everywhere else (`marker_io.R`, `marker_haplotypes.R`,
  `marker_hrm.R`, `marker_informativeness.R`, `marker_locus_crate.R`).
- `marker_site_class(NA_character_, "G")` returned `indel, disc = TRUE`, and
  `R/marker_contracts.R` carried a comment that relied on that wart ("reads an
  `NA` REF as an indel and so would pass it").

## Decision

- The REF allele is judged before the ALT roster is read. An allele is compared
  case-insensitively: `toupper()` on both sides, as the rest of the package does.
- A REF that is one `A`/`C`/`G`/`T` base is the SNP reference, as before.
- A multi-base REF is a deletion: it takes the existing non-SNP bucket
  (`"indel"`, designable by the junction path) and is never reported as
  `"biallelic"`.
- An unset or empty REF names no site: `class = "none"`, `disc = FALSE`.
- ALTs are deduplicated after `toupper()`, so `c("g", "G")` is one allele and
  `n_alt` counts distinct ALTs, not spellings.
- The function still returns a class instead of aborting: `marker_screen()` maps
  it over every variant row and masks the result with `is_snp`, so one unusable
  row must not fail the screen.

## Alternatives rejected

- **Abort on a REF that is not one base.** Callers pass tables
  (`marker_screen()`, `marker_checks()`); a refusal there would stop a whole
  screen for a row the caller already masks out.
- **A new class for a multi-base REF (`"mnp"`, `"unknown"`).** The `class`
  vocabulary is read by the checks and written into reports; a new value is a
  schema change for a case the indel bucket already names truthfully enough
  (the junction path designs it).
- **Leave REF unjudged and document the wart.** That is the state the measured
  calls above came from: the exported class of a deletion said SNP.

## Consequences

- `marker$site$class` of a deletion is `"indel"`, matching how the design code
  routes it; reports no longer claim a SNP site for a length change.
- Lower-case REF/ALT classify as the same allele as upper case, and a REF-only
  site is `"none"` regardless of spelling.
- `site_n_alt` no longer counts the same ALT twice because of case.
- The `contract_assay_input()` comment that relied on an `NA` REF reading as an
  indel is corrected; the guard itself stays, because it names the allele.

## Verification

- `tests/testthat/test-alleles.R`: "marker_site_class judges the REF allele, not
  only the ALTs" — a multi-base REF (alone and with two ALTs) is `indel`/
  designable, lower-case `ref = "a", alts = "A"` is `none`, lower-case ALT is
  `biallelic`, `c("g", "G")` counts one ALT, and an unset REF is `none`.
- `Rscript dev/test.R allele` — 33 pass / 0 fail.
- `Rscript dev/test.R kasp` / `screen` / `mnp` / `decision` — green.
