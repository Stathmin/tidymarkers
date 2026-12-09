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
  expect_equal(out$counts, c(designed = 1L, failed = 0L, no_sequence = 2L))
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
    "designed=0, failed=0, no_sequence=1"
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
