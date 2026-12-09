#!/usr/bin/env Rscript
# PANEL-53-YIELD proof: design primers for one slice of the shipped GKASP panel
# and write the slice as RDS, so every locus is its own process and no external
# timeout has to bound the run. The design table is `panel_design_primers()`
# with `on_failure = "collect"`, so a failed locus stays in the counts.
#
#   Rscript dev/panel-primers-shard.R <from> <to> <out.rds>
#
# `from`/`to` are row indices into `panel$candidates` (1-based, inclusive).
# Recorded result: docs/metrics/panel-53-yield-unmeasured-2026-12-10.md.

pkgload::load_all(".", quiet = TRUE)
source("dev/panel-genome.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("usage: panel-primers-shard.R <from> <to> <out.rds>")
}
from <- as.integer(args[[1L]])
to <- as.integer(args[[2L]])
out <- args[[3L]]

panel <- panel_candidates()
loci <- panel$candidates[from:to, , drop = FALSE]

t0 <- proc.time()[["elapsed"]]
res <- panel_design_primers(loci, panel_genome(), flank = 300, on_failure = "collect")
elapsed <- round(proc.time()[["elapsed"]] - t0, 1)
cat("shard", from, to, "elapsed", elapsed, "s\n")

saveRDS(
  list(result = res, from = from, to = to, elapsed = elapsed),
  out
)
print(res$counts)
