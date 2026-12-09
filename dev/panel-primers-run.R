#!/usr/bin/env Rscript
# T-PANEL-PRIMERS proof: design primers for the shipped GKASP panel and show
# what the cross-dimer screen changes in optimize_panel().
#
#   TMPDIR=/root/development/.tmp-epic Rscript dev/panel-primers-run.R
#   TMPDIR=/root/development/.tmp-epic Rscript dev/panel-primers-report.R \
#     /root/development/.tmp-epic/panel-primers-design.rds
#
# Needs the soybean Wm82.a4.v1 FASTA (path in TIDYMARKERS_GENOME, default
# below). The design is one locus at a time against a 946 MB genome; expect
# hours, not minutes (the 2026-12-09 run designed loci in parallel). Recorded
# result: docs/metrics/t-panel-primers-2026-12-09.md.
#
# TIDYMARKERS_PANEL_LOCI bounds the probe to the first n loci (default: the
# whole panel). panel_design_primers() is fail-fast by default, so this run
# passes `on_failure = "collect"` explicitly to keep the design table whole.

pkgload::load_all(".", quiet = TRUE)
source("dev/panel-genome.R")

genome <- panel_genome()
panel <- panel_candidates()

n_loci <- as.integer(Sys.getenv("TIDYMARKERS_PANEL_LOCI", nrow(panel$candidates)))
loci <- utils::head(panel$candidates, n_loci)

t0 <- proc.time()[["elapsed"]]
out <- panel_design_primers(loci, genome, flank = 300, on_failure = "collect")
cat("design elapsed", round(proc.time()[["elapsed"]] - t0, 1), "s\n")
saveRDS(out, "/root/development/.tmp-epic/panel-primers-design.rds")
print(out)
print(out$design, n = n_loci)
print(out$counts)
