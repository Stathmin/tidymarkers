# ADR 0229 §9: one validated settings list per design intent.  These tests hold
# the object's round trip and the two split entries on the 8 kb demo region,
# including the promise that identical settings give identical primers.

kasp_options_fixture <- function() {
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  loci <- utils::read.csv(
    system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
    colClasses = "character"
  )[, c("chrom", "pos", "ref", "alt")]
  loci$pos <- as.integer(loci$pos)
  list(genome = genome, snp = loci[1L, ])
}

test_that("settings objects round-trip their validated values", {
  opts <- kasp_options(
    flank = 250L, min_gc = 0.25, max_gc = 0.75, as_lengths = 18:26,
    strands = "+", scheme = "kasp"
  )
  expect_s3_class(opts, "kasp_options")
  expect_identical(opts$flank, 250L)
  expect_identical(opts$as_lengths, 18:26)
  round_trip <- do.call(kasp_options, as.list(opts))
  expect_identical(unclass(round_trip), unclass(opts))

  as_opts <- as_options(lengths = 20:22, stab_ats = NA, strands = "+")
  expect_s3_class(as_opts, "as_options")
  expect_identical(
    unclass(do.call(as_options, as.list(as_opts))),
    unclass(as_opts)
  )
})

test_that("a settings list refuses an unknown or malformed knob", {
  expect_error(kasp_options(no_such_knob = 1), "Unknown KASP setting")
  expect_error(kasp_options(flank = 150.5), "whole number")
  expect_error(as_options(no_such_knob = 1), "Unknown AS setting")
  expect_error(as_options(stab_ats = -3L), "positive")
})

test_that("kasp_design and kasp_assemble return a marker_assay on the 8 kb fixture", {
  skip_if_no_oligoarrayaux()
  f <- kasp_options_fixture()
  opts <- kasp_options(cores = 1L, as_stab_ats = NA)
  designed <- suppressWarnings(kasp_design(f$genome, f$snp, options = opts))
  expect_s3_class(designed, "marker_assay")
  expect_true(all(
    c("as_ref", "as_alt", "com") %in% names(designed$assay)
  ))
  expect_equal(designed$scheme, "kasp")

  primers <- c(
    AS_ref = designed$assay$as_ref[[1L]],
    AS_alt = designed$assay$as_alt[[1L]],
    COM = designed$assay$com[[1L]]
  )
  assembled <- suppressWarnings(kasp_assemble(f$genome, f$snp, primers, options = opts))
  expect_s3_class(assembled, "marker_assay")
  expect_identical(
    c(AS_ref = assembled$assay$as_ref[[1L]], COM = assembled$assay$com[[1L]]),
    c(AS_ref = primers[["AS_ref"]], COM = primers[["COM"]])
  )
})

test_that("identical settings give an identical primer set", {
  skip_if_no_oligoarrayaux()
  f <- kasp_options_fixture()
  opts <- kasp_options(cores = 1L)
  first <- suppressWarnings(kasp_design(f$genome, f$snp, options = opts))
  second <- suppressWarnings(kasp_design(f$genome, f$snp, options = opts))
  expect_identical(first$assay$as_ref[[1L]], second$assay$as_ref[[1L]])
  expect_identical(first$assay$as_alt[[1L]], second$assay$as_alt[[1L]])
  expect_identical(first$assay$com[[1L]], second$assay$com[[1L]])
})

test_that("as_design reads one options list for design_as_primers", {
  skip_if_no_oligoarrayaux()
  W <- Biostrings::DNAString(paste(rep("ACGT", 20L), collapse = ""))
  opts <- as_options(strands = "+", lengths = 20:21, stab_ats = NA)
  out <- as_design(W, 40L, ref = "T", alt = "A", options = opts)
  expect_s3_class(out, "primer_candidates")
  expect_true(all(c("ref_primer", "alt_primer", "discrimination") %in% names(out)))
})
