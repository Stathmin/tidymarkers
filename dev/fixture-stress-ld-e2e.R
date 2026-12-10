#!/usr/bin/env Rscript
# T-FIXTURE-STRESS: run the five failed fixture loci through the ladder with a
# callset, so the LD-proxy step is actually entered after every scheme refused.
# The fixture carries no haplotypes of its own, so the synthetic callset is the
# positive/negative control: none of these soybean loci has a lead row in it,
# every lookup must answer NULL, and the failure reason must say so.
#
#   Rscript dev/fixture-stress-ld-e2e.R
#
# The 53-locus set is a FIXTURE for large-genome debugging, not the programme
# panel.  Recorded output: docs/metrics/t-fixture-stress-2026-12-10.md §4.

pkgload::load_all(".", quiet = TRUE)
source("dev/panel-genome.R")

locus <- utils::read.csv(
  "docs/metrics/t-fixture-stress-2026-12-10.csv",
  stringsAsFactors = FALSE
)
candidates <- panel_candidates()$candidates
failed <- candidates[candidates$locus %in% locus$locus[locus$status == "failed"], ]
haplotypes <- utils::read.csv(
  "tests/testthat/fixtures/panel/haplotypes_ld.csv",
  stringsAsFactors = FALSE
)
out <- panel_design_primers(
  failed, panel_genome(),
  flank = 300L, on_failure = "collect",
  haplotypes = haplotypes, max_seconds_per_locus = 21600
)
print(as.data.frame(out$design[, c("locus", "status", "reason_code", "proxy", "elapsed")]))
cat("proxies:", sum(out$design$proxy), "\n")
cat("reason tails:\n")
cat(paste(sub(".*; ", "", out$design$reason), collapse = "\n"), "\n")
