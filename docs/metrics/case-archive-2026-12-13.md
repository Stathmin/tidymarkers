# Case archive — five literature cases and the partials they expose

- Date: 2026-12-13
- Decision: [ADR 0231](../adr/0231-literature-cases-are-a-validation-contour.md)
- Tables: `inst/extdata/case_archive.csv`, `case_alleles.csv`,
  `case_published_primers.csv`
- Builder: `Rscript dev/rht-case-build.R <case_id>`
- Outputs: `dev/out/case-<id>.rds` and `dev/out/case-agreement.csv`

## What a case is

A case is the row a paper states: genome and build, region, the alleles the
paper claims to tell apart, the chemistry and the published primer trio.  Three
verdicts are recorded, and the paper's claim is written before the run:

| verdict | what it is |
| --- | --- |
| `published_ok` | the paper's claim, verbatim in `published_outcome`, as a logical |
| `in_silico_ok` | the published trio assembled on the claimed alleles: both AS arms carry a claimed allele and the ALT arm covers the ALT |
| `redesigned_ok` | `design_system()` on the same allele set leaves `uncovered` empty |

`assemble_primer_assay()` assembles the published trio; `design_system()` gets
the same alleles through the plan grammar.  A disagreement is a finding: the
row names the field it suspects.

## Complete cases

| case | source | genome / build | region | published_ok | in_silico_ok | redesigned_ok | agree | suspected field |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `bhoite2023_yd52` | Bhoite 2023, Table 2 | Triticum aestivum / IWGSCv1.0 | chr1B:411,775,114–411,775,614 | TRUE | TRUE | TRUE | TRUE | |
| `tair10_oracle` | documented example trio, `R/marker_assemble_fixed.R` | Arabidopsis thaliana / TAIR10 | Chr4:2,718,593–2,719,093 | TRUE | TRUE | TRUE | TRUE | |
| `bhoite2023_yd6` | Bhoite 2023, Table 2 | Triticum aestivum / IWGSCv1.0 | chr2B:34,083,544–34,084,044 | TRUE | TRUE | TRUE | TRUE | |
| `bhoite2023_pm2` | Bhoite 2023, Table 2 | Triticum aestivum / IWGSCv1.0 | chr1B:53,737,402–53,737,902 | TRUE | TRUE | TRUE | TRUE | |
| `bhoite2023_pm7` | Bhoite 2023, Table 2 | Triticum aestivum / IWGSCv1.0 | chr6B:486,517,587–486,518,087 | TRUE | TRUE | TRUE | TRUE | |

The wheat claims are the paper's own sentence: "YD52 produced allele-specific
polymorphic clusters" and the same sentence for the other three markers
(Section 2.3, `10.1002_pld3.520`).  The TAIR10 case is the oracle locus: the
example trio is the documented one from `assemble_primer_assay()`, and the
specificity of the locus is enumerated by `dev/specificity-oracle.R`.

## Partial and abstract-only cases

A case without a build or coordinates is `status = partial`; it names the
missing field and is never run.  An abstract-only case is listed too.

| case | source | access | missing field(s) | why it does not run |
| --- | --- | --- | --- | --- |
| `maize_kasp2020_mkam_01_001` | Jagtap 2020 | fulltext | `genome_build`, `region`, `alleles` | the extract has the assay and a chromosome but no maize build and no start/end; the local resolver has no maize genome |
| `celegans2018_tetra_arms` | tetra-primer ARMS | fulltext | `genome_build`, `region`, `alleles` | the extract has the ARMS primers but no assembly or coordinate |
| `kwok1990_terminal_mismatch` | Kwok 1990 | abstract | `genome_build`, `region`, `alleles`, `published_primers` | abstract only; the ledger already refuses to let an abstract calibrate a rule |

## Partial cases added by the evidence conversion

The evidence conversion (`dev/evidence-buckets.csv`, bucket 4) turned every
ledger row that reports an outcome rate into an archive row: 27 further partial
cases now sit in `inst/extdata/case_archive.csv`, each carrying the paper's claim
in `published_outcome` and naming `genome_build`, `region` and `alleles` as the
missing fields.  They are listed and counted, never run, exactly as the section
above states.  `tests/testthat/test-case-archive.R` checks that such a case still
carries the three verdict columns with `NA` values and a reason that names the
missing field.

## Falsifiability

The disagreement test uses a published trio whose two AS arms are identical at
their 3' base.  `assemble_primer_assay()` refuses that pair, so
`in_silico_ok = FALSE` and the agreement row names `published_primers`.  To
show the test is falsifiable, the comparison is stubbed to `TRUE` in a scratch
copy (`assignInNamespace("case_published", function(...) list(ok = TRUE, ...))`):
the same test then fails with `actual = TRUE` against `expected = FALSE` and
`suspected_field = NA` against `published_primers` (4 failures, run
2026-12-13).  The stub is not committed; the test runs the real comparison.

## Gates

- `Rscript dev/test.R case-archive` — 24 pass, 0 fail.
- `Rscript dev/test.R science-ledger` — 902 pass, 0 fail.
- `Rscript dev/check.R --no-render --no-artifacts` — all checks passed
  (styler, lintr, rosters, docs, examples, install smoke).
- `dev/check-artifacts.R` still reports every figure input hash stale; the
  same report is produced from base `9ce2d55d` in a clean worktree, so the
  stale hashes predate ADR 0231 and are not changed here.

## Reproduce

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
Rscript dev/rht-case-build.R bhoite2023_yd52
Rscript dev/rht-case-build.R tair10_oracle
Rscript dev/rht-case-build.R bhoite2023_yd6
Rscript dev/rht-case-build.R bhoite2023_pm2
Rscript dev/rht-case-build.R bhoite2023_pm7
Rscript dev/rht-case-build.R all
```
