# =============================================================================
#  T12: the system's provenance carries the run's stamps
# =============================================================================
#  An RDS must say what produced it: package version, R version, the engine
#  versions that were probed, the UTC run time and the host.  A field that could
#  not be measured is named ("unknown (<label> unavailable)"), never silently NA.

test_that("a designed system carries non-empty provenance stamps", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  st <- sys$provenance$stamps
  expect_named(st, c("package", "r_version", "engines", "run_time_utc", "host"))
  expect_true(all(nzchar(unlist(st[c("package", "r_version", "run_time_utc", "host")]))))
  expect_true(length(st$engines) >= 1L)
  expect_true(all(nzchar(names(st$engines))))
  expect_true(all(nzchar(as.character(st$engines))))
  expect_false(anyNA(st$engines))
  expect_true(nzchar(st$package))
})

test_that("an absent provenance field is named, never a silent NA", {
  expect_equal(
    tidymarkers:::provenance_stamp_text(NA_character_, "host"),
    "unknown (host unavailable)"
  )
  expect_equal(
    tidymarkers:::provenance_stamp_text("", "package version"),
    "unknown (package version unavailable)"
  )
  expect_equal(tidymarkers:::provenance_stamp_text("2.16.0", "blastn version"), "2.16.0")
})
