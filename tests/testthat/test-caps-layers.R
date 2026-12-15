caps_fixture_system <- function() {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  design_system(
    alleles,
    context = marker_plan(genome), chemistries = "caps",
    task = "codominant", flank = 150L, cores = 1L, progress = FALSE
  )
}

test_that("caps screen fills off_target_classes and counts per primer", {
  sys <- caps_fixture_system()
  m <- sys$markers[["alt|caps"]]
  expect_true(length(m$off_target_classes) >= 1L)
  expect_true(all(c("forward", "reverse") %in% names(m$off_target_classes)))
  expect_named(m$off_target_counts, c("forward", "reverse"))
  ev <- marker_design_checks(m)
  row <- ev[ev$criterion == "off-target exact primer hits (n)", , drop = FALSE]
  expect_false(is.na(row$observed[[1L]]))
  expect_false(as.character(row$status[[1L]]) %in% "not_applicable")
  expect_true(all(c("off-target body sites (n)", "off-target seed-mismatch sites (n)") %in% ev$criterion))
})

test_that("a caps marker stores its evaluation like kasp", {
  sys <- caps_fixture_system()
  m <- sys$markers[["alt|caps"]]
  expect_false(is.null(m$evaluation))
  stored <- as.data.frame(m$evaluation)[, c("criterion", "status")]
  live <- as.data.frame(marker_design_checks(m))[, c("criterion", "status")]
  expect_equal(stored, live)
})
