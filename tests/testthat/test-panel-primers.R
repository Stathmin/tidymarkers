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
    out <- panel_design_primers(panel, genome, flank = 300L, on_failure = "collect")
  )
  expect_true(any(grepl("locus 1/3 .* status=designed", lines)))

  expect_s3_class(out, "marker_panel_assays")
  expect_equal(out$counts, c(designed = 1L, failed = 0L, timeout = 0L, no_sequence = 2L))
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
    design_arms_marker = function(...) {
      message("An inner primer is missing on one strand.")
      NULL
    },
    .package = "tidymarkers"
  )
  expect_error(
    panel_design_primers(panel, genome),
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
  expect_null(suppressMessages(design_arms_marker(genome, snp, flank = 300L)))
  expect_identical(grid_rows, 384L)
  expect_identical(calls, 6L)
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
    marker <- design_arms_marker(genome, snp, flank = 300L, max_seconds = 21600),
    "No tetra-primer set cleared even the relaxed constraints."
  )
  expect_null(marker)
  expect_null(selection$best)
})

test_that("a 4000 s budget cuts the all-failed row-46 grid as timeout", {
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
    flank = 300L, on_failure = "collect",
    max_seconds_per_locus = 4000
  ))
  wall <- proc.time()[["elapsed"]] - started
  expect_identical(out$design$status, "timeout")
  expect_match(out$design$reason[[1L]], "exceeds max_seconds_per_locus")
  expect_lt(wall, 4002)
})

test_that("a locus that can design is not cut by the screen budget", {
  genome <- read_genome_fasta(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  panel <- data.frame(locus = "designed", chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
  local_mocked_bindings(
    pair_screen_ok = function(...) TRUE,
    .package = "tidymarkers"
  )
  out <- suppressMessages(panel_design_primers(
    panel, genome,
    flank = 300L, on_failure = "collect",
    max_seconds_per_locus = 1
  ))
  expect_identical(out$design$status, "designed")
})
