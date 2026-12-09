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
  out <- panel_design_primers(panel, genome, flank = 300L)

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
