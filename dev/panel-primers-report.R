#!/usr/bin/env Rscript
# Turn the saved panel_design_primers() result into the numbers quoted in
# docs/metrics/t-panel-primers-2026-12-09.md.  Split from the run so the
# expensive design is not repeated to recompute a table.
#
#   Rscript dev/panel-primers-report.R [design.rds]

pkgload::load_all(".", quiet = TRUE)

rds <- commandArgs(trailingOnly = TRUE)
rds <- if (length(rds)) rds[[1L]] else "/root/development/.tmp-epic/panel-primers-design.rds"
out <- readRDS(rds)

cat("## design counts\n\n")
print(out$counts)
cat("\n")

failed <- out$design[out$design$status != "designed", , drop = FALSE]
cat("## not designed\n\n")
print(as.data.frame(failed), right = FALSE)

assays <- out$assays
struct <- optimize_panel(assays[, setdiff(names(assays), "primers")])
screened <- optimize_panel(assays)

row <- function(x) {
  c(
    n_pots = x$n_pots, cost = x$cost, covered = x$coverage[["covered"]],
    proven = x$proven, screen = x$screen, n_primers = x$n_primers,
    ready = x$one_pot_ready
  )
}
cat("\n## before/after\n\n")
print(rbind(structural = row(struct), cross_dimer = row(screened)))

# pairs the structural matrix pools but the cross screen splits
labels <- as.character(assays$label)
pairs <- utils::combn(seq_along(labels), 2L)
split <- list()
for (k in seq_len(ncol(pairs))) {
  i <- pairs[1L, k]
  j <- pairs[2L, k]
  pooled <- c(
    stats::setNames(assays$primers[[i]], paste0(labels[i], ":", names(assays$primers[[i]]))),
    stats::setNames(assays$primers[[j]], paste0(labels[j], ":", names(assays$primers[[j]])))
  )
  cc <- primer_set_compatibility(pooled, min_cross_run = 6L)
  cross <- cc[cc$kind == "cross", , drop = FALSE]
  if (nrow(cross) && !all(cross$pass)) {
    worst <- cross[which.max(cross$run), , drop = FALSE]
    pot_a <- struct$selected$pot[match(labels[i], struct$selected$label)]
    pot_b <- struct$selected$pot[match(labels[j], struct$selected$label)]
    split[[length(split) + 1L]] <- data.frame(
      a = labels[i], b = labels[j],
      structural_pot = if (is.na(pot_a) || is.na(pot_b)) NA_integer_ else pot_a,
      co_potted = !is.na(pot_a) && !is.na(pot_b) && pot_a == pot_b,
      worst_cross_run = worst$run, worst_cross_bp = nchar(worst$a),
      dg = round(worst$dg, 2)
    )
  }
}
cat("\n## pairs split by cross-dimer\n\n")
if (length(split)) {
  print(do.call(rbind, split), row.names = FALSE)
} else {
  cat("none\n")
}

# selected assays per pot in each run
cat("\n## structural pots\n\n")
print(struct$selected[, c("pot", "label")], n = 100)
cat("\n## cross_dimer pots\n\n")
print(screened$selected[, c("pot", "label")], n = 100)
