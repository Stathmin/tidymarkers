#!/usr/bin/env Rscript
# Measurements behind the three 2026-12-10 ladder findings.  Each mode prints
# the numbers its artefact quotes; nothing here changes package behaviour.
#
#   Rscript dev/panel-ladder-probe.R memoise   # F-F2-MEMOISE (~150 s)
#   Rscript dev/panel-ladder-probe.R sanity    # F-LADDER-NO-SANITY-GATE (~9 min)
#   Rscript dev/panel-ladder-probe.R callers   # F-LADDER-FAILFAST-CALLERS (instant)
#
# Recorded output: docs/metrics/f-f2-memoise-2026-12-10.md,
# docs/metrics/f-ladder-failfast-callers-2026-12-10.md,
# docs/metrics/f-ladder-no-sanity-gate-2026-12-10.md.
# The genome handle and the shipped panel come from dev/panel-genome.R.

pkgload::load_all(".", quiet = TRUE)
source("dev/panel-genome.R")

mode <- commandArgs(trailingOnly = TRUE)
if (length(mode) != 1L || !mode %in% c("memoise", "sanity", "callers")) {
  stop("usage: panel-ladder-probe.R <memoise|sanity|callers>")
}
mode <- mode[[1L]]

screens <- 0L
screen_keys <- character()
screen_starts <- numeric()
grid_rows <- NA_integer_
grid_groups <- NA_integer_
trace(tidymarkers:::pair_screen_ok, tracer = quote({
  screens <<- screens + 1L
  screen_keys <<- c(screen_keys, paste(primer_f, primer_r, sep = "/"))
  screen_starts <<- c(screen_starts, proc.time()[["elapsed"]])
}), print = FALSE)

# F-F2-MEMOISE: how many genome screens the row-46 ARMS grid pays, and how many
# outer pairs that grid holds.
memoise <- function() {
  cands <- panel_candidates()$candidates
  row <- cands[cands$locus == "shared:plant_height_cm:L03", ]
  stopifnot(nrow(row) == 1L)
  genome <- panel_genome()
  cat("locus", row$locus, "chrom", row$chrom, "pos", row$pos, row$ref, ">", row$alt,
      "build", genome$build, "\n")

  trace(tidymarkers:::select_flanking_pair, tracer = quote({
    grid_rows <<- nrow(grid)
    if (!is.null(grid$.screen_group)) grid_groups <<- length(unique(grid$.screen_group))
  }), print = FALSE)

  snp <- tibble::tibble(
    chrom = row$chrom, pos = as.integer(row$pos), ref = row$ref, alt = row$alt
  )
  msgs <- character()
  t0 <- proc.time()[["elapsed"]]
  marker <- withCallingHandlers(
    design_arms_marker(genome, snp, flank = 300L, max_seconds = 21600),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  elapsed <- proc.time()[["elapsed"]] - t0

  cat(sprintf("grid rows: %d\n", grid_rows))
  cat(sprintf("distinct .screen_group: %d\n", grid_groups))
  cat(sprintf("rows per group: %d\n", grid_rows %/% grid_groups))
  cat(sprintf(
    "pair_screen_ok calls: %d (distinct outer pairs: %d, repeats: %d)\n",
    screens, length(unique(screen_keys)), screens - length(unique(screen_keys))
  ))
  cat("screen starts (s since design start):",
      paste(sprintf("%.2f", screen_starts - t0), collapse = " "), "\n")
  cat(sprintf("status: %s\n", if (is.null(marker)) "failed" else "designed"))
  cat(sprintf("elapsed: %.2f s\n", elapsed))
  cat("terminal message:", tail(msgs, 1L), "\n")
}

# F-LADDER-NO-SANITY-GATE: the physical gate's refusals on the 53-locus panel
# cost zero screens and name themselves; the locus it refuses is designed by
# another chemistry.
sanity <- function() {
  genome <- panel_genome()
  cands <- panel_candidates()$candidates
  out <- vector("list", nrow(cands))
  for (i in seq_len(nrow(cands))) {
    r <- cands[i, ]
    snp <- tibble::tibble(chrom = r$chrom, pos = as.integer(r$pos), ref = r$ref, alt = r$alt)
    msgs <- character()
    n0 <- screens
    t0 <- proc.time()[["elapsed"]]
    e <- tryCatch(
      withCallingHandlers(
        design_arms_marker(genome, snp, flank = 300L, max_seconds = 1),
        message = function(m) {
          msgs <<- c(msgs, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      ),
      error = function(e) e
    )
    secs <- proc.time()[["elapsed"]] - t0
    gate <- if (any(grepl("physical primer sanity gate", msgs))) {
      sub(".*gate \\((.*)\\).*", "\\1", msgs[grepl("physical primer sanity gate", msgs)][1])
    } else if (inherits(e, "marker_locus_timeout")) {
      "budget"
    } else if (any(grepl("No tetra-primer set cleared", msgs))) {
      "relaxed-gates"
    } else if (inherits(e, "condition")) {
      paste("error:", substr(conditionMessage(e), 1, 60))
    } else {
      "verdict-under-1s"
    }
    out[[i]] <- data.frame(
      locus = r$locus, gate = gate, secs = round(secs, 2), screens = screens - n0
    )
  }
  res <- do.call(rbind, out)
  utils::write.csv(res, "/tmp/opencode/panel-ladder-sanity-probe.csv", row.names = FALSE)
  cat("--- 53-locus ARMS probe (max_seconds = 1) ---\n")
  print(table(res$gate))
  homopolymer <- res$gate == "homopolymer"
  cat(sprintf(
    "homopolymer refusals: %d, screens paid: %d, secs range: %.2f-%.2f\n",
    sum(homopolymer), sum(res$screens[homopolymer]),
    min(res$secs[homopolymer]), max(res$secs[homopolymer])
  ))
  cat(sprintf("total screens in the probe: %d, probe seconds: %.1f\n",
              sum(res$screens), sum(res$secs)))

  cat("\n--- ARMS refuses on the homopolymer gate, CAPS designs the locus ---\n")
  r <- cands[cands$locus == "all:days_flowering_end_to_ripening_start:L01", ]
  n0 <- screens
  t0 <- proc.time()[["elapsed"]]
  out2 <- suppressMessages(panel_design_primers(
    r, genome, flank = 300L, on_failure = "collect",
    schemes = c("arms", "caps"), max_seconds_per_locus = 21600
  ))
  print(as.data.frame(out2$design[, c("locus", "status", "scheme", "elapsed")]))
  print(as.data.frame(out2$attempts[, c("scheme", "cost", "ok")]))
  print(as.data.frame(out2$assays[, c("scheme", "tm", "amplicon", "cost")]))
  cat(sprintf("screens paid: %d, wall: %.2f s\n",
              screens - n0, proc.time()[["elapsed"]] - t0))

  cat("\n--- the exhausted locus keeps the gate name in its reason ---\n")
  r <- cands[cands$locus == "all:plant_height_cm:L05", ]
  out3 <- suppressMessages(panel_design_primers(
    r, genome, flank = 300L, on_failure = "collect", schemes = "arms"
  ))
  cat(out3$design$reason[[1L]], "\n")
}

# F-LADDER-FAILFAST-CALLERS: the seam owns fail-fast; no caller can opt out.
callers <- function() {
  cat("select_flanking_pair formals:",
      paste(names(formals(tidymarkers:::select_flanking_pair)), collapse = " "), "\n")
  cat("select_with_ladder formals:",
      paste(names(formals(tidymarkers:::select_with_ladder)), collapse = " "), "\n")
  cat("KASP_CONFIRM_WALK:", tidymarkers:::KASP_CONFIRM_WALK, "\n")
  cat("clamp_confirm_walk: Inf ->", tidymarkers:::clamp_confirm_walk(Inf),
      "| 40 ->", tidymarkers:::clamp_confirm_walk(40),
      "| 0 ->", tidymarkers:::clamp_confirm_walk(0), "\n")
}

switch(mode, memoise = memoise(), sanity = sanity(), callers = callers())
