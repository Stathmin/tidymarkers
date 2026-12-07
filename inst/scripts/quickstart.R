# =============================================================================
#  quickstart.R  --  one SNP -> one assay, as fast as the cache allows
# =============================================================================
#  Run from the project root:   Rscript inst/scripts/quickstart.R
#  Needs: tidymarkers installed, OligoArrayAux on PATH, TAIR10 already cached
#  (ath_genome() downloads it once on first use).
# =============================================================================

suppressPackageStartupMessages({
  library(tidymarkers)
  library(here)
})

cli::cli_h1("tidymarkers quickstart")

genome <- ath_genome()                                   # cached after first run
gene   <- ensembl_gene("AT4G00650")                      # FRI

snp    <- pick_target_snp(ensembl_variants(gene$chrom, gene$start, gene$end),
                          genome, gene)
cli::cli_alert_info("Target: {snp$chrom}:{snp$pos} {snp$ref}>{snp$alt}")

plan  <- marker_plan(genome) +
  marker_targets(snp) +
  marker_tech(schemes = "snp")
assay <- marker_solve(plan, progress = FALSE)$report$marker[[1]]
print(assay)                                             # marker_assay print method

chk <- marker_design_checks(assay)
if (passes_all(assay)) {
  cli::cli_alert_success("{sum(chk$pass)}/{nrow(chk)} acceptance checks passed")
} else {
  cli::cli_alert_warning("{sum(!chk$pass)} of {nrow(chk)} checks failed")
}

invisible(assay)
