#!/usr/bin/env Rscript
# T-PANEL-PRIMERS proof: design primers for the shipped GKASP panel and show
# what the cross-dimer screen changes in optimize_panel().
#
#   TMPDIR=/root/development/.tmp-epic Rscript dev/panel-primers-run.R
#
# Needs the soybean Wm82.a4.v1 FASTA (path in TIDYMARKERS_GENOME, default
# below). The design is one locus at a time against a 946 MB genome; expect
# hours, not minutes (the 2026-12-09 run designed loci in parallel). Recorded
# result: docs/metrics/t-panel-primers-2026-12-09.md.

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

t0 <- Sys.time()
out <- panel_design_primers(panel, genome, flank = 300)
cat("design elapsed",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
print(out$counts)
print(out$design, n = 100)

cat("\n-- structural --\n")
struct <- optimize_panel(out$assays[, setdiff(names(out$assays), "primers")])
print(struct)

cat("\n-- cross_dimer --\n")
screened <- optimize_panel(out$assays)
print(screened)
stopifnot(identical(screened$screen, "cross_dimer"), isTRUE(screened$one_pot_ready))

# Pairs the structural pot held together but the cross-dimer cannot share.
asm <- out$assays
pots <- function(x) {
  x$selected$pot[match(asm$label, x$selected$label)]
}
pot_st <- pots(struct)
pot_sc <- pots(screened)
rows <- list()
for (i in seq_len(nrow(asm) - 1L)) {
  for (j in (i + 1L):nrow(asm)) {
    if (!identical(pot_st[i], pot_st[j])) next
    pooled <- c(
      stats::setNames(asm$primers[[i]], paste0(asm$label[i], ":", names(asm$primers[[i]]))),
      stats::setNames(asm$primers[[j]], paste0(asm$label[j], ":", names(asm$primers[[j]])))
    )
    cc <- primer_set_compatibility(pooled, min_cross_run = 6L)
    cross <- cc[cc$kind == "cross", , drop = FALSE]
    if (!nrow(cross) || all(cross$pass) || identical(pot_sc[i], pot_sc[j])) next
    rows[[length(rows) + 1L]] <- data.frame(
      pair_a = asm$label[i], pair_b = asm$label[j],
      worst_run = max(cross$run[!cross$pass]),
      pot = pot_st[i], new_pot_a = pot_sc[i], new_pot_b = pot_sc[j],
      stringsAsFactors = FALSE
    )
  }
}
cat("\n-- pairs split by the cross-dimer --\n")
if (length(rows)) {
  split <- do.call(rbind, rows)
  split <- split[order(-split$worst_run, split$pair_a, split$pair_b), , drop = FALSE]
  print(split, row.names = FALSE)
  cat("split pairs:", nrow(split), "\n")
} else {
  cat("none\n")
}
