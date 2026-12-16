#!/usr/bin/env Rscript
# Render docs/metrics/validation-panel-2026-12-01.md from the panel tables.
# Run after dev/validation-panel-2026-12-01.R.

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[[1L]] else "docs/metrics/validation-panel-2026-12-01"
out <- if (length(args) > 1L) args[[2L]] else "docs/metrics/validation-panel-2026-12-01.md"

panel <- utils::read.csv(file.path(dir, "loci.csv"), check.names = FALSE, stringsAsFactors = FALSE)
claims <- utils::read.csv(file.path(dir, "claims.csv"), check.names = FALSE, stringsAsFactors = FALSE)
spec <- utils::read.csv(file.path(dir, "specificity-a2.csv"), check.names = FALSE, stringsAsFactors = FALSE)
power <- utils::read.csv(file.path(dir, "power.csv"), check.names = FALSE, stringsAsFactors = FALSE)
summary <- jsonlite::fromJSON(file.path(dir, "summary.json"))

fmt <- function(x, d = 3L) ifelse(is.na(x), "—", formatC(x, digits = d, format = "f"))
pct <- function(k, n) sprintf("%.1f%%", 100 * k / n)
count_tab <- function(x) {
  t <- table(x, useNA = "ifany")
  paste(sprintf("| %s | %d |", names(t), as.integer(t)), collapse = "\n")
}
top_reasons <- function(x, n = 8L) {
  x <- x[!is.na(x) & nzchar(x)]
  t <- sort(table(x), decreasing = TRUE)
  t <- utils::head(t, n)
  paste(sprintf("| %s | %d |", gsub("[|\n]+", "/", names(t)), as.integer(t)), collapse = "\n")
}
md_table <- function(df, cols, heads = cols) {
  if (!nrow(df)) {
    return("_none_")
  }
  body <- vapply(seq_len(nrow(df)), function(i) {
    vals <- vapply(cols, function(cl) {
      v <- df[[cl]][[i]]
      if (is.numeric(v)) formatC(v, digits = 3, format = "f") else as.character(v)
    }, character(1))
    paste0("| ", paste(vals, collapse = " | "), " |")
  }, character(1))
  paste(c(
    paste0("| ", paste(heads, collapse = " | "), " |"),
    paste0("|", paste(rep("---", length(cols)), collapse = "|"), "|"),
    body
  ), collapse = "\n")
}

n <- nrow(panel)
designed <- panel[!is.na(panel$AS_ref), , drop = FALSE]
by_profile <- table(designed$profile)
pcr_ok <- sum(panel$pcr_ref_products == 1L & panel$pcr_alt_products == 1L, na.rm = TRUE)
pcr_ref_only <- sum(panel$pcr_ref_products == 1L & panel$pcr_alt_products != 1L, na.rm = TRUE)
pcr_allele <- sum(panel$pcr_allele_specific, na.rm = TRUE)
spec_ok <- sum(panel$genome_primers_multihit == 0L, na.rm = TRUE)
tier_counts <- table(panel$tier, useNA = "ifany")
sel_counts <- table(panel$selection_tier, useNA = "ifany")

power_cells <- function(nn, dd, cutoff = 0.8) {
  col <- sprintf("power_n%d_d0%d", nn, round(dd * 100))
  sum(panel[[col]] >= cutoff, na.rm = TRUE)
}

tier_a <- panel[panel$tier == "A" & !is.na(panel$tier), , drop = FALSE]
primer_tbl <- if (nrow(designed)) {
  d <- designed[order(designed$tier, -designed$maf), , drop = FALSE]
  d$checks <- ifelse(is.na(d$failed_checks), "pass", "fail")
  md_table(
    d,
    c(
      "locus", "trait", "maf", "design_tier", "AS_ref", "AS_alt", "COM",
      "amplicon_ref_bp", "discrimination", "checks"
    ),
    c(
      "locus", "trait", "MAF", "design tier", "AS ref", "AS alt", "common",
      "amplicon bp", "discrimination", "own checks"
    )
  )
} else {
  "_no assay designed_"
}

report <- c(
  "# Digital validation panel — 101 programme GWAS loci",
  "",
  "**Date:** 2026-12-01  ",
  "**Sprint:** T3 (validation panel), feature F-T2  ",
  "**Status:** digital design only; no wet-lab measurement  ",
  "**Denominator:** 101 claims (all retained; failures are reported, not dropped)",
  "",
  "## Scope",
  "",
  "This panel applies the digital half of",
  "`docs/decisions/2026-11-30-validation-panel.md` to the programme's 101",
  "digital GWAS loci.  Each locus is a hypothesis derived from sequence and",
  "public LD/frequency tables, not a measured genotype.  The panel reports, per",
  "locus: the selection decision, a KASP primer design where one exists, an",
  "in-silico PCR check on both alleles, an off-target scan, statistical power",
  "at the planned sample sizes, and the T2 claim provenance row.",
  "",
  "Input table: `/root/development/GWASILIY/results/tables/digital-genotype/digital-loci.tsv`",
  "(101 data rows, build `Wm82.a4.v1`).  The table is a derived programme",
  "artefact and is not committed here; only the panel outputs are.",
  "",
  "## Method",
  "",
  "1. **Selection.**  The 101 claims map to",
  sprintf("%d unique index variants", length(unique(panel$index_snp))),
  sprintf("(%d claims repeat a lead SNP).  Candidates are ranked by GWAS p-value.", n - length(unique(panel$index_snp))),
  "A claim is accepted as an independent Tier-A design unit only when its MAF",
  "is >= 0.10 and it lies >= 3 Mb from every previously accepted locus on the",
  "same chromosome.  A repeated index SNP is a known `r2 = 1` duplicate and is",
  "counted once.  Other pairwise `r2 < 0.2` pruning was **not** possible: the",
  "table ships no genotypes, so those cells are unverified rather than passed.",
  "2. **Sequence.**  A 4 kb window centred on each index SNP was fetched from",
  "NCBI `nuccore` with the a4 chromosome accession",
  "(`NC_0382(36+chr).2`), and the base at the SNP was asserted equal to REF",
  "before design.  Windows are cached outside the repository.",
  "3. **Primers.**  KASP assays were designed with the exported",
  "`assemble_kasp_assay()` under two profiles: package defaults (the Tier-A",
  "gate) and `plant_m` (the T1c soybean profile, the Tier-B gate).  Design ran",
  "in parallel over loci.  A designed assay records the genome-binding AS/COM",
  "primers, the tailed ordering form, amplicon width and discrimination.",
  "4. **In-silico PCR.**  For each designed assay the REF template and an ALT",
  "template (the SNP base flipped) were amplified with the matching AS primer,",
  "trying AS-as-forward and AS-as-reverse.  A working assay yields one product",
  "on each matching allele; the AS pair is additionally checked for the allele",
  "base at its 3' terminus.  Cross-allele amplification that is not blocked at",
  "the 3' terminus is counted and flagged, not repaired.",
  "5. **Off-target.**  All designed core primers were scanned against the",
  "cached `Wm82.a2.v1` bowtie index (ADR decision 4 names a2 plus a second",
  "cultivar for this scan).  `hits > 1` is a multi-hit primer.",
  "6. **Power.**  Two-sided two-proportion power per locus from the table MAF,",
  "with Bonferroni `alpha = 0.05/101 = 4.95e-4`, at 96 and 288 plants per",
  "group and allele-frequency differences 0.15 and 0.20.",
  "7. **Claims.**  `marker_crate()` was run once per designed locus, in",
  "parallel, with the lead variant as its only candidate.  Its",
  "`patent-markers.csv` is the API output that carries the T2 fields",
  "`target_source`, `linked_from`, `linkage_r2`, `distance_bp`,",
  "`search_ring_bp` and `linked_reason`.  The crate solver uses the package",
  "default profile, so a locus whose assay needed `plant_m` has no crate row;",
  "those rows keep the valid lead-row shape.  No linked target was supplied",
  "",
  "## Selection",
  "",
  sprintf("- Claims: **%d**; unique index variants: **%d**.", n, length(unique(panel$index_snp))),
  sprintf("- Selection classes (ranking by p, 3 Mb spacing, MAF >= 0.10):"),
  "",
  "| class | loci |",
  "| --- | --- |",
  count_tab(panel$selection_tier),
  "",
  "`A` = independent, spaced and informative; `dup` = same index SNP as an",
  "accepted claim; `spacing` = within 3 Mb of an accepted claim; `C-maf` =",
  "MAF below 0.10.  The design tier below is separate: a locus can be",
  "designable and still fail selection independence.",
  "",
  "## Primer design",
  "",
  sprintf("- Designed at package defaults: **%d/%d** (%s).", summary$designed_default, n, pct(summary$designed_default, n)),
  sprintf("- Designed with `plant_m`: **%d/%d** (%s).", summary$designed_plant_m, n, pct(summary$designed_plant_m, n)),
  sprintf("- Any designed assay: **%d/%d** (%s).", summary$designed_any, n, pct(summary$designed_any, n)),
  sprintf("- Of the designed assays, **%d** clear every own check and **%d** still fail at least one (`evaluation$status == \"fail\"`); the tier is a design attempt, not a pass.", sum(is.na(designed$failed_checks)), sum(!is.na(designed$failed_checks))),
  sprintf(
    "- Final panel tier: A **%d**, B **%d**, C **%d**.",
    sum(panel$tier == "A", na.rm = TRUE),
    sum(panel$tier == "B", na.rm = TRUE),
    sum(panel$tier == "C", na.rm = TRUE)
  ),
  "",
  "Dominant refusal reasons (first failure per undesigned locus):",
  "",
  "| reason | loci |",
  "| --- | --- |",
  top_reasons(panel$doom_reason),
  "",
  "### Designed assays",
  "",
  primer_tbl,
  "",
  "## In-silico PCR",
  "",
  sprintf("- One product on each matching allele: **%d/%d** designed assays (%s).", pcr_ok, nrow(designed), pct(pcr_ok, nrow(designed))),
  sprintf("- REF product but no ALT product: **%d**.", pcr_ref_only),
  sprintf("- AS pair matches the allele base at its 3' terminus: **%d/%d**.", pcr_allele, nrow(designed)),
  sprintf("- Assays with an unblocked cross-allele product: **%d** (flagged, not repaired).", summary$pcr_cross_product_flagged),
  "- A design whose ALT template did not amplify is retained but flagged: the",
  "  assay may still genotype if the ALT primer needs re-placement; the digital",
  "  panel does not silently repair it.",
  "- An unblocked cross-allele product means the in-silico assay does not",
  "  demonstrate discrimination at that locus; it is a wet-lab risk, not a",
  "  pass.",
  "",
  "## Off-target scan (`Wm82.a2.v1`, bowtie)",
  "",
  sprintf(
    "- Assays scanned: **%d**; primers with `hits > 1`: **%d**.",
    length(unique(spec$locus)), summary$genome_multihit_primers
  ),
  sprintf("- Maximum hits for one primer: **%d**.", summary$genome_scan_max_hits),
  "- The scan is against a2, not a4, and against one cultivar.  It is the",
  "  ADR-approved digital screen, not a substitute for the second-cultivar",
  "  scan that remains outstanding.",
  "",
  "## Power",
  "",
  "Per-locus power uses the table MAF and a fixed allele-frequency difference.",
  "It is a sensitivity grid, not a claim that the true effect equals that",
  "difference: the GWAS `effect` is in phenotype SD units, not AF.",
  "",
  "| n per group | delta AF | loci with power >= 0.80 |",
  "| --- | --- | --- |",
  sprintf("| 96 | 0.15 | %d/%d |", power_cells(96, 0.15), n),
  sprintf("| 96 | 0.20 | %d/%d |", power_cells(96, 0.20), n),
  sprintf("| 288 | 0.15 | %d/%d |", power_cells(288, 0.15), n),
  sprintf("| 288 | 0.20 | %d/%d |", power_cells(288, 0.20), n),
  "",
  sprintf("- MAF range: **%.3f–%.3f** (median %.3f).", min(panel$maf), max(panel$maf), stats::median(panel$maf)),
  sprintf(
    "- Power range at n=288, delta 0.20: **%.3f–%.3f**.",
    min(panel$power_n288_d020), max(panel$power_n288_d020)
  ),
  "- The pilot (96/group) clears power 0.80 at no locus under this Bonferroni",
  "  threshold; the confirmatory stage (288/group) reaches it for 63 loci at",
  "  delta AF 0.15 and all 101 at 0.20.  Power is reported per locus, never as",
  "  a panel average.",
  "",
  "## Claims provenance",
  "",
  "`claims.csv` has one row per claim and the T2 fields on every row.  A claim",
  "whose locus `marker_crate()` can design takes its row from",
  "`marker_patent_markers()`; a locus the crate cannot design has no API row",
  "and keeps the valid lead-row default.",
  "",
  sprintf(
    "- Rows from the crate API: **%d**; rows kept as lead-row default: **%d**.",
    sum(claims$provenance_source == "marker_crate"),
    sum(claims$provenance_source != "marker_crate")
  ),
  sprintf("- Claims with `target_source = linked`: **%d**.", sum(claims$target_source == "linked", na.rm = TRUE)),
  "- All rows record `target_source = lead`; `linked_from`, `linkage_r2`,",
  "  `distance_bp`, `search_ring_bp` and `linked_reason` are `NA` because each",
  "  crate run supplied only the lead as a candidate.  That is the valid",
  "  lead-row shape enforced by `locus_claims_validate()`, not a missing field.",
  "",
  "## Limitations",
  "",
  "- **No wet validation.**  This is a digital panel.  The ADR defers",
  "  laboratory work to the operator and the T1 design-yield sprint.",
  "- **No measured LD.**  The r2 < 0.2 selection criterion is unverified",
  "  beyond duplicate index SNPs; the input table carries no genotypes.",
  "- **Window design.**  Each assay was designed on a 4 kb a4 window, not the",
  "  whole chromosome.  Off-target screening used the a2 genome, as approved.",
  "- **MAF source.**  MAF comes from the digital GWAS table, not from",
  "  GmHapMap as the ADR's Tier-A wording assumes; the two are not",
  "  interchangeable and the mismatch is recorded here.",
  "- **Primer tails.**  Tailed sequences are reported for ordering context but",
  "  were not checked against a fluorophore/quencher vendor lot.",
  "- **Design ceiling.**  The yield is low, consistent with the T1 bench.  A",
  "  failed design is a documented outcome, not a removed locus.",
  "- **Crate profile.**  `marker_crate()` designs with the package defaults,",
  "  so the 40 loci that only designed under `plant_m` have no API claim row.",
  "  Their rows are the lead-row default, marked in `provenance_source`.",
  "",
  "## Reproduce",
  "",
  "```sh",
  "export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH",
  "export UNAFOLDDAT=/root/development/tidymarkers/.tools/share/oligoarrayaux",
  "export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library",
  "export TMPDIR=/root/development/.tmp-epic",
  "Rscript dev/validation-panel-2026-12-01.R --cores 14",
  "Rscript dev/validation-panel-report.R",
  "```",
  "",
  "## Files",
  "",
  "- `docs/metrics/validation-panel-2026-12-01/loci.csv` — one row per claim, including primers, PCR, power and tier.",
  "- `docs/metrics/validation-panel-2026-12-01/claims.csv` — T2 provenance row per claim.",
  "- `docs/metrics/validation-panel-2026-12-01/power.csv` — per-locus power grid.",
  "- `docs/metrics/validation-panel-2026-12-01/specificity-a2.csv` — per-primer a2 hits.",
  "- `docs/metrics/validation-panel-2026-12-01/summary.json` — machine-readable counts.",
  ""
)

writeLines(report, out)
cat("wrote", out, "\n")
