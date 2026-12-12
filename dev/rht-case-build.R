#!/usr/bin/env Rscript
# =============================================================================
#  rht-case-build.R  --  build one published marker case (ADR 0231)
# =============================================================================
#  A case is the row a paper states: genome and build, region, the alleles the
#  paper claims to tell apart, the chemistry and the published primer trio.
#  The builder joins the three case extracts, assembles the published trio,
#  designs the same allele set with `design_system()`, and writes the three
#  verdicts plus the reason whenever they disagree.
#
#  A partial or abstract-only case is written too: it is listed with the field
#  it is missing, never silently dropped.
#
#  Run:  Rscript dev/rht-case-build.R <case_id>
#        Rscript dev/rht-case-build.R all
# =============================================================================

suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  stop("usage: Rscript dev/rht-case-build.R <case_id|all>")
}
case_id <- args[[1L]]
cores <- as.integer(Sys.getenv("TIDYMARKERS_CORES", "1"))
OUT_DIR <- file.path("dev", "out")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

case <- tidymarkers:::case_build(case_id, cores = cores)
if (identical(case_id, "all")) {
  print(case[, c("case_id", "status", "missing", "run_status")])
  quit(save = "no", status = 0L)
}

rds <- file.path(OUT_DIR, paste0("case-", case_id, ".rds"))
saveRDS(case, rds)

agreement_path <- file.path(OUT_DIR, "case-agreement.csv")
row <- case$agreement
old <- if (file.exists(agreement_path)) {
  utils::read.csv(agreement_path, stringsAsFactors = FALSE)
} else {
  NULL
}
if (!is.null(old)) {
  row <- rbind(old[old$case_id != case_id, , drop = FALSE], row)
}
row <- row[order(row$case_id), , drop = FALSE]
utils::write.csv(row, agreement_path, row.names = FALSE)

cat("\ncase:", case_id, "\n")
cat("ran:", case$ran, "\n")
if (!is.na(case$reason) && nzchar(case$reason)) cat("reason:", case$reason, "\n")
cat("\nverdicts:\n")
print.data.frame(as.data.frame(case$verdicts))
cat("\nagreement:\n")
print.data.frame(case$agreement)
cat("\nwritten:", rds, "and", agreement_path, "\n")
