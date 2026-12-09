#!/usr/bin/env Rscript
# T-PANEL-PRIMERS probe: design the first three GKASP loci and show what the
# cross-dimer screen changes in optimize_panel().
#
#   TMPDIR=/root/development/.tmp-epic timeout 200s Rscript dev/panel-primers-run.R
#   Rscript dev/panel-primers-report.R /root/development/.tmp-epic/panel-primers-design.rds
#
# Needs the soybean Wm82.a4.v1 FASTA (path in TIDYMARKERS_GENOME, default
# below).  The default is three loci on purpose: a full-panel run is a
# separate, explicit decision, and `on_failure = "collect"` keeps the table
# complete for this bounded probe.

pkgload::load_all(".", quiet = TRUE)

fa <- Sys.getenv(
  "TIDYMARKERS_GENOME",
  "/root/.cache/R/tidymarkers/gm_v4/GCF_000004515.6_Glycine_max_v4.0_genomic.fna"
)
chrom_map <- c(
  NC_016088.4 = "1", NC_016089.4 = "2", NC_016090.4 = "3",
  NC_016091.4 = "4", NC_038241.2 = "5", NC_038242.2 = "6",
  NC_038243.2 = "7", NC_038244.2 = "8", NC_038245.2 = "9",
  NC_038246.2 = "10", NC_038247.2 = "11", NC_038248.2 = "12",
  NC_038249.2 = "13", NC_038250.2 = "14", NC_038251.2 = "15",
  NC_038252.2 = "16", NC_038253.2 = "17", NC_038254.2 = "18",
  NC_038255.2 = "19", NC_038256.2 = "20"
)

genome <- marker_genome(fa, chrom_map = chrom_map, build = "Wm82.a4.v1")
panel <- panel_from_gwas("tests/testthat/fixtures/gwas/g-kasp-export.tsv")
n_loci <- as.integer(Sys.getenv("TIDYMARKERS_PANEL_LOCI", "3"))
loci <- utils::head(panel$candidates, n_loci)

t0 <- proc.time()[["elapsed"]]
out <- panel_design_primers(loci, genome, flank = 300, on_failure = "collect")
cat("design elapsed",
    round(proc.time()[["elapsed"]] - t0, 1), "s\n")
saveRDS(out, "/root/development/.tmp-epic/panel-primers-design.rds")
print(out)
print(out$design, n = n_loci)
print(out$counts)
