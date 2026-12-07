# Whole-amplicon/target folding (Z10.1): the raw engine answer plus the limits a
# LAMP/RPA/Cas13-RNA or GC-rich HRM design has to live with, or "unknown".

test_that("a lower-case oligo has the same melting temperature", {
  # TmCalculator cleans bases case-sensitively: the lower-case spelling of one
  # molecule came back NA ("fewer than two A/C/G/T/I bases remained"), so a
  # pasted lower-case primer scored as unreadable (ADR 0124).
  upper <- "ACGTTGCAACGTTGCAACGT"
  tm <- primer_tm(upper)
  expect_true(is.finite(tm))
  expect_equal(primer_tm(tolower(upper)), tm)
  expect_equal(primer_tm("AcGtTgCaAcGtTgCaAcGt"), tm)
  expect_equal(primer_tm(c(upper, tolower(upper))), c(tm, tm))
})

test_that("a character outside the Tm alphabet is refused, not dropped", {
  # TmCalculator keeps only A/C/G/T/I and drops the rest, so `ACGT1ACGTAC`
  # answered 22.06 -- the Tm of `ACGTACGTAC`, a molecule nobody gave -- and an
  # RNA base or a typo did the same; `NA` reached IRanges as "start or end
  # cannot contain NAs" (ADR 0128).  An IUPAC degeneracy is no longer in this
  # class: it is read as the mixture it is (the test below).  Case is still
  # irrelevant for a DNA oligo, which the test above pins.
  expect_error(primer_tm("ACGT1ACGTAC"), "Tm alphabet")
  expect_error(primer_tm("ACGTUACGTAC"), "`U`")
  expect_error(primer_tm("acgtz"), "`Z`")
  expect_error(primer_tm(NA_character_), "is NA")
  expect_error(primer_tm(c("ACGTACGTAC", "ACGT-ACGTAC")), "Oligo 2")
  # I is in the dependency's alphabet: it is read, and it changes the answer
  expect_true(is.finite(primer_tm("ACGTIACGTAC")))
  expect_false(primer_tm("ACGTIACGTAC") == primer_tm("ACGTACGTAC"))
})

test_that("a degenerate oligo melts at the mean of the molecules it stands for", {
  # A physical primer carrying an IUPAC code is a mixture; TmCalculator drops
  # the code and would score a shorter molecule (ADR 0128), so the boundary
  # averages the Tm of every concrete molecule instead (ADR 0222).
  expect_equal(
    primer_tm("ACGTYACGTAC"),
    mean(primer_tm(c("ACGTCACGTAC", "ACGTTACGTAC")))
  )
  expect_equal(
    primer_tm("ACGTRACGTAC"),
    mean(primer_tm(c("ACGTAACGTAC", "ACGTGACGTAC")))
  )
  expect_equal(
    primer_tm("ACGTNACGTAC"),
    mean(primer_tm(c(
      "ACGTAACGTAC", "ACGTCACGTAC", "ACGTGACGTAC", "ACGTTACGTAC"
    )))
  )
  # one value per oligo, in input order, concrete and degenerate alike
  expect_equal(
    primer_tm(c("ACGTNACGTAC", "ACGTACGTAC")),
    c(
      mean(primer_tm(c(
        "ACGTAACGTAC", "ACGTCACGTAC", "ACGTGACGTAC", "ACGTTACGTAC"
      ))),
      primer_tm("ACGTACGTAC")
    )
  )
  # lower-case is the same molecule (ADR 0124)
  expect_equal(primer_tm("acgtyacgtac"), primer_tm("ACGTYACGTAC"))
  # past the cap the mixture is refused, not truncated
  expect_error(primer_tm(strrep("N", 7L)), "variants")
})

test_that("fold_amplicon() folds a GC-rich target and returns dG and structure", {
  skip_if_no_oligoarrayaux()
  # `$ss` is the probe oligoarrayaux_paths() already made, including the ".exe"
  # suffix Windows needs; spelling the file name here skipped this test there
  skip_if_not(isTRUE(tidymarkers:::oligoarrayaux_paths()$ss), "hybrid-ss-min not installed")
  # a two-helix GC-rich target, as HRM/LAMP amplicons are
  res <- fold_amplicon(paste0("GCGCGCGCGCGGGGCCCCCAATT", "GCGCGCGCGCGGGGCCCCCAATT"))
  expect_identical(res$status, "ok")
  expect_true(is.finite(res$mfe))
  expect_lt(res$mfe, 0) # a stem that long is stabilising
  expect_identical(nchar(res$structure), res$length)
  expect_false(grepl("[^().]", res$structure))
  expect_true(any(strsplit(res$structure, "")[[1L]] != "."))
  # the whole sequence was folded, not a primer prefix
  expect_identical(res$length, 46L)
})

test_that("fold_amplicon() answers unknown, never a number, without the engine", {
  local_mocked_bindings(has_oligoarrayaux = function() FALSE, .package = "tidymarkers")
  expect_identical(capabilities(marker_engines()$thermo, "fold"), FALSE)
  res <- fold_amplicon("GCGCGCGCGCGGGGCCCCCAATTGCGCGCGCGCGGGGCCCCCAATT")
  expect_identical(res$status, "unknown")
  expect_true(is.na(res$mfe))
  expect_true(is.na(res$structure))
  expect_match(res$note, "unknown")
})

test_that("an RNA target is labelled RNA, never silently folded as DNA", {
  skip_if_no_oligoarrayaux()
  res <- fold_amplicon("ACGUACGUACGUGGCAUGCUAGC", kind = "RNA")
  # this OligoArrayAux build has no RNA energy tables: the honest answer is
  # unknown, and it is reported as an RNA result rather than a DNA one
  expect_identical(res$kind, "RNA")
  expect_false(isTRUE(res$salt_modelled))
  if (identical(res$status, "ok")) {
    expect_true(is.finite(res$mfe))
    # folded as RNA: the U-alphabet target is accepted (a DNA-only engine rejects it)
    expect_identical(res$length, 23L)
  } else {
    expect_identical(res$status, "unknown")
    expect_true(is.na(res$mfe))
    expect_match(res$note, "not folded as DNA", fixed = TRUE)
  }
  # even when unknown, the label says which alphabet was asked for
  local_mocked_bindings(has_oligoarrayaux = function() FALSE, .package = "tidymarkers")
  expect_identical(fold_amplicon("ACGUACGU", kind = "RNA")$kind, "RNA")
})

test_that("fold_amplicon() rejects a bad alphabet and an empty sequence", {
  expect_error(fold_amplicon("ACGT", kind = "protein"), "arg")
  expect_error(fold_amplicon("  "), "sequence")
})

# Z10.1: the amplicon fold check.  The whole amplicon is folded, not a primer.
AMP <- paste0(
  "ACGTTGCAAGGCTTACGATCGATCGGATCCGTTACGGATCCTAGCATCGATGGCATCG",
  "GATCGTAGCTAGGCATCGGATCCAAGCTTAGCGATCGATCGGATCCGATGCTAGCAT"
)

test_that("amplicon_fold_check() is unknown, never a number, without the engine", {
  local_mocked_bindings(has_oligoarrayaux = function() FALSE, .package = "tidymarkers")
  expect_identical(capabilities(marker_engines()$thermo, "fold"), FALSE)
  res <- amplicon_fold_check(AMP)
  expect_identical(nrow(res), 1L)
  expect_identical(res$status, "unknown")
  expect_true(is.na(res$mfe))
  expect_true(is.na(res$single_stranded))
  expect_match(res$note, "unknown")
})

test_that("amplicon_fold_check() folds the whole amplicon, not the primer", {
  skip_if_no_oligoarrayaux()
  skip_if_not(isTRUE(capabilities(marker_engines()$thermo, "fold")), "fold engine absent")
  res <- amplicon_fold_check(AMP)
  expect_identical(res$status %in% c("pass", "warn"), TRUE)
  expect_identical(res$length, nchar(AMP))
  # the oligo engine would fold the first 20 nt only: a different question
  expect_gt(res$length, 20L)
  expect_true(is.finite(res$mfe))
  expect_true(is.finite(res$single_stranded))
  expect_true(res$single_stranded >= 0 && res$single_stranded <= 1)
})

test_that("an RNA target is unknown, not a DNA folding number", {
  local_mocked_bindings(has_oligoarrayaux = function() FALSE, .package = "tidymarkers")
  res <- amplicon_fold_check("ACGUACGUACGUGGCAUGCUAGC", kind = "RNA")
  expect_identical(nrow(res), 1L)
  expect_identical(res$kind, "RNA")
  expect_identical(res$status, "unknown")
  expect_true(is.na(res$mfe))
})

test_that("amplicon_fold_check() is unknown past max_length and empty input errors", {
  local_mocked_bindings(has_oligoarrayaux = function() FALSE, .package = "tidymarkers")
  res <- amplicon_fold_check(c(short = AMP, long = paste(rep("ACGT", 100L), collapse = "")),
    max_length = 200L
  )
  expect_identical(res$length, c(nchar(AMP), 400L))
  expect_identical(res$status, c("unknown", "unknown"))
  expect_error(amplicon_fold_check(c("ACGT", "")), "sequence")
  expect_error(amplicon_fold_check(character(0)), "sequence")
})

test_that("amplicon_fold_check() judges both fold limits before folding", {
  local_mocked_bindings(has_oligoarrayaux = function() FALSE, .package = "tidymarkers")
  for (bad in list(NA_real_, c(0.1, 0.9), 2, -1)) {
    expect_error(
      amplicon_fold_check(AMP, min_single_stranded = bad),
      "min_single_stranded",
      info = paste(deparse(bad), collapse = " ")
    )
  }
  for (bad in list(NA_integer_, c(300L, 400L), 30.5, 0L, "300")) {
    expect_error(
      amplicon_fold_check(AMP, max_length = bad),
      "max_length",
      info = paste(deparse(bad), collapse = " ")
    )
  }
})

test_that("pcr_efficiency() names the cores count before the engine", {
  for (bad in list(1.5, 0, -1, Inf, c(1, 2), "2")) {
    expect_error(
      pcr_efficiency("ACGT", "ACGT", cores = bad),
      "positive whole number of workers",
      fixed = TRUE
    )
  }
  local_mocked_bindings(has_oligoarrayaux = function() FALSE, .package = "tidymarkers")
  expect_error(pcr_efficiency("ACGT", "ACGT", cores = 1L), "OligoArrayAux", fixed = TRUE)
})

test_that("pcr_efficiency() refuses a temperature that is not one number", {
  # a pair used to be recycled across the primer/target rows, so the call
  # answered two efficiencies; -300 C came back as a plausible 0
  for (bad in list(NA_real_, c(37, 60), "37", -300)) {
    expect_error(
      pcr_efficiency("ACGT", "ACGT", temp = bad),
      "temp",
      info = paste(deparse(bad), collapse = " ")
    )
  }
  skip_if_not(has_oligoarrayaux())
  expect_equal(
    pcr_efficiency("GAAGGTGACCAAGTTCATGCT", "AGCATGAACTTGGTCACCTTC"),
    0.9672243,
    tolerance = 1e-4
  )
})

test_that("pcr_efficiency() keeps one hybrid-min command below the Windows cap", {
  # DECIPHER batches 1000 pairs (~40k characters of sequence) into one
  # `system()` call. Windows refuses a command line past ~8k, and the
  # R2-T.11 wide AS grid made every batch that long; 6000 leaves room for
  # the fixed arguments.
  primers <- rep("ACGTACGTACGTACGTACGT", 400)
  targets <- rep("TGCATGCATGCATGCATGCA", 400)
  win <- tidymarkers:::pcr_batch_size(primers, targets, windows = TRUE)
  expect_identical(win, 146L)
  expect_lte(win * (20L + 1L + 20L), 6000L)
  expect_identical(
    tidymarkers:::pcr_batch_size(primers, targets, windows = FALSE),
    1000L
  )
})
