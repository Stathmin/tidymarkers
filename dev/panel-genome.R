# Shared inputs for the panel-primer probes: the Wm82.a4.v1 genome handle and
# the shipped GKASP panel. Sourced by dev/panel-primers-run.R and
# dev/panel-primers-shard.R after `pkgload::load_all(".")`, from the repo root.
#
# A slice can be designed in its own process, so the probes never need an
# external timeout to bound a run (ROADMAP "PANEL-53-YIELD").

panel_genome <- function() {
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
  marker_genome(fa, chrom_map = chrom_map, build = "Wm82.a4.v1")
}

panel_candidates <- function() {
  panel_from_gwas("tests/testthat/fixtures/gwas/g-kasp-export.tsv")
}
