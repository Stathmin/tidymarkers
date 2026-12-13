test_that("panel_design_primers designs arms assays and keeps unsequenceable loci visible", {
  genome <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  panel <- data.frame(
    locus = c("designed", "unknown", "edge"),
    chrom = c("Chr4", "Chr9", "Chr4"),
    pos = c(2844L, 100L, 10L),
    ref = c("T", "A", "A"),
    alt = c("C", "G", "G")
  )
  lines <- capture.output(
    out <- panel_design_primers(
      panel, genome,
      flank = 300L, on_failure = "collect", schemes = "arms"
    )
  )
  expect_true(any(grepl("locus 1/3 .* status=designed", lines)))

  expect_s3_class(out, "marker_panel_assays")
  expect_equal(
    out$counts,
    c(designed = 1L, failed = 0L, timeout = 0L, no_sequence = 2L)
  )
  expect_identical(out$design$status, c("designed", "no_sequence", "no_sequence"))
  expect_match(out$design$reason[[2L]], "unknown sequence Chr9")
  expect_match(out$design$reason[[3L]], "outside Chr4")

  expect_equal(nrow(out$assays), 1L)
  expect_identical(out$assays$label, "designed")
  expect_identical(out$assays$scheme, "arms")
  expect_true(out$assays$amplicon > 0)
  expect_length(out$assays$primers[[1L]], 4L)
  expect_true(all(nzchar(names(out$assays$primers[[1L]]))))

  # the designed panel reaches the cross-dimer branch, so it is a real
  # one-pot claim rather than a structural one
  fit <- optimize_panel(out$assays)
  expect_identical(fit$screen, "cross_dimer")
  expect_equal(fit$n_primers, 4L)
  expect_true(fit$one_pot_ready)
})

test_that("panel_design_primers stops at the first locus without an assay", {
  genome <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  panel <- data.frame(
    locus = "unknown", chrom = "Chr9", pos = 100L, ref = "A", alt = "G"
  )
  expect_error(
    panel_design_primers(panel, genome),
    "stopped at locus 1/1 \\(unknown\\): no_sequence - unknown sequence Chr9"
  )
  expect_error(
    panel_design_primers(panel, genome),
    "designed=0, failed=0, timeout=0, no_sequence=1"
  )
})

test_that("panel_design_primers keeps the design reason when it stops", {
  genome <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  panel <- data.frame(
    locus = "mock", chrom = "Chr4", pos = 2844L, ref = "T", alt = "C"
  )
  local_mocked_bindings(
    design_arms_marker_engine = function(...) {
      message("An inner primer is missing on one strand.")
      NULL
    },
    .package = "tidymarkers"
  )
  expect_error(
    panel_design_primers(panel, genome, schemes = "arms"),
    "An inner primer is missing on one strand"
  )
})

test_that("panel_design_primers refuses a panel from another build", {
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">Chr4", strrep("ACGT", 50L)), fa)
  genome <- marker_genome(fa, build = "TAIR10")
  panel <- data.frame(
    locus = "x", chrom = "Chr4", pos = 100L, ref = "A", alt = "C",
    build = "Wm82.a4.v1"
  )
  expect_error(panel_design_primers(panel, genome), "not the genome build")
})

# --- T-PANEL-PRIMERS-F2: bounded per-locus grid work -------------------------

arms_fixture <- function(name) {
  read_genome_fasta(testthat::test_path("fixtures", "panel", paste0(name, "-flank300.fa")))
}

test_that("a 384-candidate grid screens each outer pair once, not once per candidate", {
  genome <- arms_fixture("plant_height_cm-L03")
  snp <- data.frame(chrom = "7", pos = 301L, ref = "A", alt = "G")
  calls <- 0L
  grid_rows <- NA_integer_
  original <- get("select_flanking_pair", envir = asNamespace("tidymarkers"))
  local_mocked_bindings(
    pair_screen_ok = function(...) {
      calls <<- calls + 1L
      FALSE
    },
    select_flanking_pair = function(grid, ...) {
      grid_rows <<- nrow(grid)
      original(grid, ...)
    },
    .package = "tidymarkers"
  )
  expect_null(suppressMessages(design_arms_marker_engine(genome, snp, flank = 300L)))
  expect_identical(grid_rows, 384L)
  # one screen per rejected outer pair, never one per candidate: fail-fast may
  # stop before all six groups are walked, it may not repeat a group
  expect_lte(calls, 6L)
  expect_gt(calls, 0L)
})

test_that("the 1818.5 s locus fails on its own gates, not on a clock", {
  genome <- arms_fixture("productivity_g_per_plant-L01")
  snp <- data.frame(chrom = "6", pos = 301L, ref = "A", alt = "T")
  selection <- new.env()
  original <- get("select_flanking_pair", envir = asNamespace("tidymarkers"))
  local_mocked_bindings(
    pair_screen_ok = function(...) FALSE,
    select_flanking_pair = function(grid, ...) {
      result <- original(grid, ...)
      selection$best <- result$best
      result
    },
    .package = "tidymarkers"
  )
  expect_message(
    marker <- design_arms_marker_engine(genome, snp, flank = 300L, max_seconds = 21600),
    "No tetra-primer set cleared even the relaxed constraints."
  )
  expect_null(marker)
  expect_null(selection$best)
})

test_that("a crossed budget is timeout, never failed", {
  genome <- arms_fixture("plant_height_cm-L03")
  panel <- data.frame(locus = "row46", chrom = "7", pos = 301L, ref = "A", alt = "G")
  local_mocked_bindings(
    pair_screen_ok = function(...) {
      FALSE
    },
    .package = "tidymarkers"
  )
  started <- proc.time()[["elapsed"]]
  out <- suppressMessages(panel_design_primers(
    panel, genome,
    flank = 300L, on_failure = "collect", schemes = "arms",
    max_seconds_per_locus = 1
  ))
  wall <- proc.time()[["elapsed"]] - started
  expect_identical(out$design$status, "timeout")
  expect_match(out$design$reason[[1L]], "max_seconds_per_locus")
  expect_true(is.finite(out$design$elapsed[[1L]]))
  expect_identical(out$counts[["failed"]], 0L)
  expect_identical(out$counts[["timeout"]], 1L)
  expect_lt(wall, 60)
})

test_that("the arms screen budget does not cut a locus that can design", {
  # max_seconds is a projection budget for the candidate screen only: a design
  # that passes the screen finishes even when the budget is one second.
  genome <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  snp <- data.frame(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
  local_mocked_bindings(
    pair_screen_ok = function(...) TRUE,
    .package = "tidymarkers"
  )
  marker <- suppressMessages(
    design_arms_marker_engine(genome, snp, flank = 300L, max_seconds = 1)
  )
  expect_s3_class(marker, "marker_arms")
})

test_that("L02 is failed on an inner primer, and that is not a data gap", {
  genome <- arms_fixture("days_flowering_to_ripening-L02")
  panel <- data.frame(locus = "L02", chrom = "1", pos = 301L, ref = "A", alt = "G")
  out <- suppressMessages(panel_design_primers(
    panel, genome,
    flank = 300L, on_failure = "collect", schemes = "arms"
  ))
  expect_identical(out$design$status, "failed")
  expect_identical(out$design$reason_code, "no_inner_primer")
  expect_match(out$design$reason[[1L]], "inner primer")
  expect_identical(out$counts[["no_sequence"]], 0L)
  expect_identical(out$reason_counts[["no_inner_primer"]], 1L)
  expect_identical(sum(out$reason_counts), 1L)
})

test_that("the 53 collected shards split into reason codes that sum to 53", {
  shards <- utils::read.csv(
    testthat::test_path("fixtures", "panel", "panel53-reasons.csv"),
    stringsAsFactors = FALSE
  )
  codes <- table(shards$reason_code)
  expect_identical(nrow(shards), 53L)
  expect_identical(sum(codes), 53L)
  expect_identical(as.integer(codes[["designed"]]), 26L)
  expect_identical(as.integer(codes[["no_inner_primer"]]), 23L)
  expect_identical(as.integer(codes[["no_tetra_set"]]), 3L)
  expect_identical(as.integer(codes[["no_outer_pair"]]), 1L)
  expect_false("no_sequence" %in% names(codes))
  expect_identical(sum(shards$status == "designed"), 26L)
  expect_true(all((shards$status == "designed") == (shards$reason_code == "designed")))
})

# --- PANEL-CHEMISTRY-LADDER: fail-fast default, sanity gate, ladder, proxy ----

sane_grid <- function(n = 1L) {
  tibble::tibble(
    primer_f = rep("ACGTACGTACGTACGTACGTAC", n),
    primer_r = rep("ACGTACGTACGTACGTACGTAG", n),
    tm_f = rep(60, n), tm_r = rep(60, n),
    gc_f = rep(0.5, n), gc_r = rep(0.5, n),
    m = rep(1, n)
  )
}

test_that("a new caller inherits fail-fast: nothing clean means best = NULL", {
  # no `skip_on_failure` argument exists any more, so inheriting it is not a
  # choice the caller makes: a ladder with no passing row returns NULL and the
  # confirm is never paid for
  grid <- sane_grid()
  grid$m <- -1
  calls <- 0L
  sel <- select_flanking_pair(
    grid,
    gates = "m", relax = character(0), tiers = "m",
    margins = c(m = "m"), floors = c(m = 0),
    confirm = function(b) {
      calls <<- calls + 1L
      TRUE
    }
  )
  expect_null(sel$best)
  expect_identical(calls, 0L)
})

test_that("the confirmation walk is capped at 8, never Inf", {
  grid <- sane_grid(40L)
  calls <- 0L
  sel <- select_flanking_pair(
    grid,
    gates = "m", relax = character(0), tiers = "m",
    margins = c(m = "m"), floors = c(m = 0),
    confirm = function(b) {
      calls <<- calls + 1L
      FALSE
    },
    max_alternatives = Inf
  )
  expect_null(sel$best)
  expect_lte(calls, 8L)
})

test_that("a Tm-99 candidate costs zero genome screens and names its gate", {
  grid <- sane_grid(3L)
  grid$tm_f[[1L]] <- 99
  calls <- 0L
  sel <- select_flanking_pair(
    grid,
    gates = "m", relax = character(0), tiers = "m",
    margins = c(m = "m"), floors = c(m = 0),
    confirm = function(b) {
      calls <<- calls + 1L
      TRUE
    }
  )
  # only the two sane rows are ranked: one screen, not three
  expect_identical(calls, 1L)
  expect_identical(sel$sanity_gate, "tm")
  expect_equal(sel$sanity$n, 1L)
  expect_equal(nrow(sel$best), 1L)
  expect_match(sanity_refusal(sel), "tm")

  # when every candidate is outside the window, nothing is designed and the
  # refusal names the gate instead of a blanket "no primer set"
  grid$tm_f <- 99
  calls <- 0L
  sel <- select_flanking_pair(
    grid,
    gates = "m", relax = character(0), tiers = "m",
    margins = c(m = "m"), floors = c(m = 0),
    confirm = function(b) {
      calls <<- calls + 1L
      TRUE
    }
  )
  expect_null(sel$best)
  expect_identical(calls, 0L)
  expect_match(sanity_refusal(sel), "physical primer sanity gate \\(tm\\)")
})

test_that("homopolymer and GC outside the physical window are rejected too", {
  grid <- sane_grid(2L)
  grid$primer_f[[1L]] <- "AAAAAAAAAAAAAAAAAAAAC"
  grid$gc_f[[2L]] <- 0.02
  sel <- select_flanking_pair(
    grid,
    gates = "m", relax = character(0), tiers = "m",
    margins = c(m = "m"), floors = c(m = 0),
    confirm = function(b) TRUE
  )
  expect_setequal(sel$sanity_gate, c("homopolymer", "gc"))
  expect_null(sel$best)
})

test_that("a locus is designed by another chemistry after ARMS is exhausted", {
  genome <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  panel <- data.frame(locus = "ladder", chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
  fake <- structure(
    list(
      primers = list(
        forward = "ACGTACGTACGTACGTACGTAC",
        reverse = "ACGTACGTACGTACGTACGTAG"
      ),
      amplicon = tibble::tibble(start = 2700L, end = 2900L)
    ),
    class = c("marker_ssr", "marker")
  )
  local_mocked_bindings(
    design_arms_marker_engine = function(...) NULL,
    design_sanger_marker_engine = function(...) fake,
    .package = "tidymarkers"
  )
  out <- suppressMessages(panel_design_primers(
    panel, genome,
    flank = 300L, on_failure = "collect",
    schemes = c("arms", "sanger")
  ))
  expect_identical(out$design$status, "designed")
  expect_identical(out$design$scheme, "sanger")
  expect_identical(nrow(out$attempts), 2L)
  expect_identical(out$attempts$ok, c(FALSE, TRUE))
  expect_identical(out$counts[["failed"]], 0L)
})

test_that("the LD proxy is measured from the callset, not invented", {
  haps <- utils::read.csv(
    testthat::test_path("fixtures", "panel", "haplotypes_ld.csv"),
    colClasses = "character"
  )
  haps$pos <- as.integer(haps$pos)
  haps$freq <- as.numeric(haps$freq)
  locus <- list(chrom = "Chr1", pos = 300L, ref = "A", alt = "C")
  proxy <- panel_ld_proxy(locus, haps, ld_min = 0.8, ld_window = 50000L)
  expect_identical(proxy$pos, 500L)
  expect_equal(proxy$r2, 1)
  expect_identical(proxy$distance, 200L)

  # a locus the callset does not carry has no measured r2: no proxy
  expect_null(panel_ld_proxy(
    list(chrom = "Chr1", pos = 900L, ref = "A", alt = "T"),
    haps, 0.8, 50000L
  ))
  # the r2 = 0.5 neighbour is below a 0.9 bound
  expect_null(panel_ld_proxy(locus, haps, ld_min = 0.9, ld_window = 50L))
})

test_that("an exhausted locus is designed on its proxy and records r2 and distance", {
  genome <- read_genome_fasta(testthat::test_path("fixtures", "panel", "genome.fa"))
  haps <- utils::read.csv(
    testthat::test_path("fixtures", "panel", "haplotypes_ld.csv"),
    colClasses = "character"
  )
  haps$pos <- as.integer(haps$pos)
  haps$freq <- as.numeric(haps$freq)
  fake <- structure(
    list(
      primers = list(
        forward = "ACGTACGTACGTACGTACGTAC",
        reverse = "ACGTACGTACGTACGTACGTAG"
      ),
      amplicon = tibble::tibble(start = 400L, end = 600L)
    ),
    class = c("marker_ssr", "marker")
  )
  local_mocked_bindings(
    solve_one = function(plan, row, schemes, dots, cache, all = FALSE) {
      ok <- row$pos[[1L]] == 500L
      list(
        scheme = if (ok) "kasp" else NA_character_, cost = 1, ok = ok,
        marker = if (ok) fake else NULL, tried = "kasp",
        attempts = tibble::tibble(
          scheme = "kasp", cost = 1, ok = ok,
          cause = if (ok) NA_character_ else "no primer"
        )
      )
    },
    .package = "tidymarkers"
  )
  panel <- data.frame(locus = "proxy", chrom = "Chr1", pos = 300L, ref = "A", alt = "C")
  out <- suppressMessages(panel_design_primers(
    panel, genome,
    flank = 100L, on_failure = "collect",
    schemes = "kasp", haplotypes = haps
  ))
  expect_identical(out$design$status, "designed")
  expect_true(out$design$proxy)
  expect_equal(out$design$ld_r2, 1)
  expect_equal(out$design$ld_distance, 200)
  expect_identical(out$assays$pos, 500L)
  expect_identical(out$assays$locus, "proxy")
  # both the lead attempt and the proxy attempt are recorded
  expect_identical(nrow(out$attempts), 2L)
})

test_that("a genome without an index names the missing index, not an error (F-PANEL-YIELD-LEDGER-2)", {
  # the ledger used to print the designer wrapper 'it may have errored' for an
  # unindexed genome, which reads like a broken locus instead of a missing build
  fa <- withr::local_tempfile(fileext = ".fa")
  file.copy(tm_extdata("example_region.fa"), fa)
  genome <- marker_genome(fa)
  pos <- 4000L
  base <- toupper(as.character(Biostrings::getSeq(
    Rsamtools::FaFile(fa),
    GenomicRanges::GRanges("Chr4", IRanges::IRanges(pos, pos))
  )))
  loci <- tibble::tibble(
    locus = "probe:L01", chrom = "Chr4", pos = pos,
    ref = base, alt = setdiff(c("A", "C", "G", "T"), base)[[1L]]
  )
  res <- panel_design_primers(
    loci, genome,
    flank = 300, schemes = c("kasp", "lax"), on_failure = "collect"
  )
  expect_identical(res$design$status[[1L]], "failed")
  expect_identical(res$design$reason_code[[1L]], "no_index")
  expect_match(
    res$design$reason[[1L]],
    "neither a bowtie index nor a BLAST database",
    fixed = TRUE
  )
  expect_false(grepl("it may have errored", res$design$reason[[1L]], fixed = TRUE))
})

test_that("a per-locus budget that cuts the panel sets the bounded flag", {
  genome <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  panel <- data.frame(
    locus = "budget", chrom = "Chr4", pos = 2844L, ref = "T", alt = "C"
  )
  out <- suppressWarnings(
    panel_design_primers(
      panel, genome,
      flank = 300L, on_failure = "collect", schemes = "arms",
      max_seconds_per_locus = 1e-9
    )
  )
  expect_true(out$bounded$cut)
  expect_true(out$counts[["timeout"]] >= 1L)
  expect_match(out$bounded$reasons, "max_seconds_per_locus")
})
