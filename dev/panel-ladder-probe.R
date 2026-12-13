#!/usr/bin/env Rscript
# Measurements behind the 2026-12-10 ladder findings.  Each mode prints
# the numbers its artefact quotes; nothing here changes package behaviour.
#
#   Rscript dev/panel-ladder-probe.R memoise   # F-F2-MEMOISE (~150 s)
#   Rscript dev/panel-ladder-probe.R sanity    # F-LADDER-NO-SANITY-GATE (~9 min)
#   Rscript dev/panel-ladder-probe.R callers   # F-LADDER-FAILFAST-CALLERS (instant)
#   Rscript dev/panel-ladder-probe.R cache     # F-LADDER-SCREEN-CACHE (~100 s)
#   Rscript dev/panel-ladder-probe.R budget    # F-F2-BUDGET (instant)
#
# Recorded output: docs/metrics/f-f2-memoise-2026-12-10.md,
# docs/metrics/f-ladder-failfast-callers-2026-12-10.md,
# docs/metrics/f-ladder-no-sanity-gate-2026-12-10.md,
# docs/metrics/f-ladder-screen-cache-2026-12-10.md,
# docs/metrics/f-f2-budget-2026-12-10.md.
# The genome handle and the shipped panel come from dev/panel-genome.R.

pkgload::load_all(".", quiet = TRUE)
source("dev/panel-genome.R")

mode <- commandArgs(trailingOnly = TRUE)
if (length(mode) != 1L ||
  !mode %in% c("memoise", "sanity", "callers", "cache", "budget")) {
  stop("usage: panel-ladder-probe.R <memoise|sanity|callers|cache|budget>")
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
  cat(
    "locus", row$locus, "chrom", row$chrom, "pos", row$pos, row$ref, ">", row$alt,
    "build", genome$build, "\n"
  )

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
    design_arms_marker_engine(genome, snp, flank = 300L, max_seconds = 21600),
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
  cat(
    "screen starts (s since design start):",
    paste(sprintf("%.2f", screen_starts - t0), collapse = " "), "\n"
  )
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
        design_arms_marker_engine(genome, snp, flank = 300L, max_seconds = 1),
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
  cat(sprintf(
    "total screens in the probe: %d, probe seconds: %.1f\n",
    sum(res$screens), sum(res$secs)
  ))

  cat("\n--- ARMS refuses on the homopolymer gate, CAPS designs the locus ---\n")
  r <- cands[cands$locus == "all:days_flowering_end_to_ripening_start:L01", ]
  n0 <- screens
  t0 <- proc.time()[["elapsed"]]
  out2 <- suppressMessages(panel_design_primers(
    r, genome,
    flank = 300L, on_failure = "collect",
    schemes = c("arms", "caps"), max_seconds_per_locus = 21600
  ))
  print(as.data.frame(out2$design[, c("locus", "status", "scheme", "elapsed")]))
  print(as.data.frame(out2$attempts[, c("scheme", "cost", "ok")]))
  print(as.data.frame(out2$assays[, c("scheme", "tm", "amplicon", "cost")]))
  cat(sprintf(
    "screens paid: %d, wall: %.2f s\n",
    screens - n0, proc.time()[["elapsed"]] - t0
  ))

  cat("\n--- the exhausted locus keeps the gate name in its reason ---\n")
  r <- cands[cands$locus == "all:plant_height_cm:L05", ]
  out3 <- suppressMessages(panel_design_primers(
    r, genome,
    flank = 300L, on_failure = "collect", schemes = "arms"
  ))
  cat(out3$design$reason[[1L]], "\n")
}

# F-LADDER-FAILFAST-CALLERS: the seam owns fail-fast; no caller can opt out.
callers <- function() {
  cat(
    "select_flanking_pair formals:",
    paste(names(formals(tidymarkers:::select_flanking_pair)), collapse = " "), "\n"
  )
  cat(
    "select_with_ladder formals:",
    paste(names(formals(tidymarkers:::select_with_ladder)), collapse = " "), "\n"
  )
  cat("KASP_CONFIRM_WALK:", tidymarkers:::KASP_CONFIRM_WALK, "\n")
  cat(
    "clamp_confirm_walk: Inf ->", tidymarkers:::clamp_confirm_walk(Inf),
    "| 40 ->", tidymarkers:::clamp_confirm_walk(40),
    "| 0 ->", tidymarkers:::clamp_confirm_walk(0), "\n"
  )
}

# F-LADDER-SCREEN-CACHE: the pair verdict lives in genome$cache, so the next
# caller on the same genome pays no screen.
cache <- function() {
  cands <- panel_candidates()$candidates
  row <- cands[cands$locus == "shared:plant_height_cm:L03", ]
  stopifnot(nrow(row) == 1L)
  targets <- tibble::tibble(
    locus = row$locus, chrom = row$chrom, pos = as.integer(row$pos),
    ref = row$ref, alt = row$alt
  )
  run_panel <- function(genome) {
    n0 <- tidymarkers:::genome_screen_count(genome)
    t0 <- proc.time()[["elapsed"]]
    out <- suppressMessages(panel_design_primers(
      row, genome,
      flank = 300L, on_failure = "collect",
      max_seconds_per_locus = 21600
    ))
    list(
      out = out, seconds = proc.time()[["elapsed"]] - t0,
      screens = tidymarkers:::genome_screen_count(genome) - n0
    )
  }
  show <- function(label, run) {
    cat(sprintf(
      "%-12s status=%s scheme=%s s=%.2f screens=%d\n",
      label, run$out$design$status[[1L]], run$out$design$scheme[[1L]],
      run$seconds, run$screens
    ))
  }

  cat("--- cold cache: one panel run, fresh genome ---\n")
  cold <- run_panel(panel_genome())
  show("cold", cold)

  cat("--- warm cache: hrm pass, then the same panel run ---\n")
  genome <- panel_genome()
  plan <- marker_plan(genome, targets = targets)
  pass_cache <- new.env(parent = emptyenv())
  n0 <- tidymarkers:::genome_screen_count(genome)
  t0 <- proc.time()[["elapsed"]]
  hrm <- solve_one(
    plan, plan$targets[1, ], "hrm", list(max_seconds = 21600), pass_cache
  )
  cat(sprintf(
    "hrm pass     ok=%s s=%.2f screens=%d\n",
    isTRUE(hrm$ok), proc.time()[["elapsed"]] - t0,
    tidymarkers:::genome_screen_count(genome) - n0
  ))
  warm <- run_panel(genome)
  show("warm", warm)
  cat(sprintf("cut: %.1f %%\n", 100 * (1 - warm$seconds / cold$seconds)))

  cat("--- unit: same pair, two callers, one screen ---\n")
  unit <- marker_genome(
    "tests/testthat/fixtures/panel/plant_height_cm-L03-flank300.fa"
  )
  f <- "ACGTACGTACGTACGTACGT"
  r <- "TGCATGCATGCATGCATGCA"
  n0 <- tidymarkers:::genome_screen_count(unit)
  a <- tidymarkers:::pair_screen_ok(unit, f, r, family = "arms")
  b <- tidymarkers:::pair_screen_ok(unit, f, r, family = "arms")
  cat(sprintf(
    "same family: identical=%s screens=%d\n", identical(a, b),
    tidymarkers:::genome_screen_count(unit) - n0
  ))
  tidymarkers:::pair_screen_ok(unit, f, r, family = "hrm")
  cat(sprintf(
    "different family: screens=%d\n",
    tidymarkers:::genome_screen_count(unit) - n0
  ))
}

# F-F2-BUDGET: the all-failed grid is charged by projection before any screen.
budget <- function() {
  ns <- asNamespace("tidymarkers")
  original_screen <- get("pair_screen_ok", envir = ns)
  original_select <- get("select_flanking_pair", envir = ns)
  on.exit(
    {
      assignInNamespace("pair_screen_ok", original_screen, "tidymarkers")
      assignInNamespace("select_flanking_pair", original_select, "tidymarkers")
    },
    add = TRUE
  )
  grid_rows <- NA_integer_
  assignInNamespace("select_flanking_pair", function(grid, ...) {
    grid_rows <<- nrow(grid)
    original_select(grid, ...)
  }, "tidymarkers")
  fixture <- function(name) {
    read_genome_fasta(file.path(
      "tests/testthat/fixtures/panel", paste0(name, "-flank300.fa")
    ))
  }
  run_case <- function(label, genome, panel, max_seconds, fail_screen = TRUE,
                       schemes = "arms") {
    assignInNamespace(
      "pair_screen_ok",
      if (fail_screen) function(...) FALSE else function(...) TRUE,
      "tidymarkers"
    )
    n0 <- tidymarkers:::genome_screen_count(genome)
    t0 <- proc.time()[["elapsed"]]
    out <- suppressMessages(panel_design_primers(
      panel, genome,
      flank = 300L, on_failure = "collect",
      max_seconds_per_locus = max_seconds, schemes = schemes
    ))
    cat(sprintf(
      "%-22s status=%-15s s=%6.2f screens=%d grid=%s reason=%s\n",
      label, out$design$status[[1L]], proc.time()[["elapsed"]] - t0,
      tidymarkers:::genome_screen_count(genome) - n0, grid_rows,
      substr(out$design$reason[[1L]], 1L, 100L)
    ))
    invisible(out)
  }

  cat(sprintf(
    "ARMS_SCREEN_SECONDS=%d, projected grid=384 x %d=%d s\n",
    tidymarkers:::ARMS_SCREEN_SECONDS, tidymarkers:::ARMS_SCREEN_SECONDS,
    384 * tidymarkers:::ARMS_SCREEN_SECONDS
  ))
  row46 <- data.frame(
    locus = "row46", chrom = "7", pos = 301L, ref = "A", alt = "G"
  )
  cat("--- row 46 grid, every screen rejected ---\n")
  run_case("budget 4000 s", fixture("plant_height_cm-L03"), row46, 4000)
  run_case("budget 21600 s", fixture("plant_height_cm-L03"), row46, 21600)

  cat("--- a locus that can design at a 1 s budget ---\n")
  designed <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  run_case(
    "budget 1 s", designed,
    data.frame(locus = "designed", chrom = "Chr4", pos = 2844L, ref = "T", alt = "C"),
    1,
    fail_screen = FALSE, schemes = NULL
  )

  cat("--- the 1818.5 s locus: selection-level verdict, no clock ---\n")
  selection <- new.env()
  assignInNamespace("select_flanking_pair", function(grid, ...) {
    res <- original_select(grid, ...)
    selection$best <- res$best
    res
  }, "tidymarkers")
  assignInNamespace("pair_screen_ok", function(...) FALSE, "tidymarkers")
  genome <- fixture("productivity_g_per_plant-L01")
  snp <- data.frame(chrom = "6", pos = 301L, ref = "A", alt = "T")
  msgs <- character()
  t0 <- proc.time()[["elapsed"]]
  marker <- withCallingHandlers(
    design_arms_marker_engine(genome, snp, flank = 300L, max_seconds = 21600),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  cat(sprintf(
    "marker NULL=%s best NULL=%s s=%.2f message=%s\n",
    is.null(marker), is.null(selection$best),
    proc.time()[["elapsed"]] - t0,
    any(grepl("No tetra-primer set cleared even the relaxed constraints.", msgs))
  ))
}

switch(mode,
  memoise = memoise(),
  sanity = sanity(),
  callers = callers(),
  cache = cache(),
  budget = budget()
)
