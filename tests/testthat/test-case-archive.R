# =============================================================================
#  A published marker is a case (ADR 0231)
# =============================================================================
#  The case archive is the join of the shipped case tables to the science
#  ledger.  These tests keep the contour honest: a complete case is run and
#  returns the three verdicts, a partial case names its missing field and does
#  not run, a disagreement names a suspected field, and the object can be
#  written and read back.

case_fixture <- function(primers = NULL) {
  row <- data.frame(
    case_id = "fixture",
    source_key = "corpus_shared",
    doi = NA_character_,
    genome_species = "Arabidopsis thaliana",
    genome_build = "TEST1",
    chrom = "Chr4",
    start = 2694L, end = 2994L,
    chemistry = "kasp",
    access = "source",
    status = "complete",
    missing = NA_character_,
    published_outcome = "the fixture trio carries T and C",
    published_ok = TRUE,
    published_alt = "fixture-C",
    source_file = "fixture",
    source_table = "fixture",
    run_status = "runnable",
    runnable = TRUE,
    stringsAsFactors = FALSE
  )
  alleles <- data.frame(
    case_id = "fixture",
    allele = c("fixture-T", "fixture-C"),
    chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C"),
    role = c("ref", "alt"),
    stringsAsFactors = FALSE
  )
  if (is.null(primers)) {
    primers <- data.frame(
      case_id = "fixture",
      primer = c("AS_ref", "AS_alt", "COM"),
      role = c("AS_ref", "AS_alt", "COM"),
      sequence = c(
        "GACGATTACTCTTGAGGTGGAGAGT",
        "GACGATTACTCTTGAGGTGGAGAGC",
        "TCCGGCGAAGATCAGCCTCTGCTGG"
      ),
      stringsAsFactors = FALSE
    )
  }
  structure(
    list(
      id = "fixture", row = row, alleles = alleles, primers = primers,
      ran = FALSE, reason = NA_character_, published = NULL, system = NULL,
      verdicts = case_verdicts_empty(), agreement = NULL
    ),
    class = "marker_case"
  )
}

case_fixture_genome <- function() {
  genome <- marker_genome(
    system.file("extdata", "example_region.fa", package = "tidymarkers"),
    build = "TEST1"
  )
  genome$bowtie_index <- marker_bowtie_index(
    genome,
    basename = tempfile("case-fixture-bowtie-"),
    threads = 1L
  )
  genome
}

test_that("the archive lists every case and names each partial field", {
  archive <- tidymarkers:::case_build("all")
  expect_true(all(c("case_id", "status", "missing", "runnable") %in% names(archive)))
  expect_identical(anyDuplicated(archive$case_id), 0L)
  partial <- archive$status == "partial"
  expect_true(any(partial))
  expect_true(all(nzchar(archive$missing[partial])))
  expect_false(any(archive$runnable[partial]))
  abstract <- archive$access == "abstract"
  expect_false(any(archive$runnable[abstract]))
  # the case tables are the extracts the ledger names; a test that stopped
  # reading them would leave the ledger row claiming a consumer that is gone
  expect_true(all(c(
    "case_archive.csv", "case_alleles.csv", "case_published_primers.csv"
  ) %in% list.files(system.file("extdata", package = "tidymarkers"))))
})

test_that("a complete case runs and returns the three verdicts", {
  skip_if_no_oligoarrayaux()
  case <- tidymarkers:::case_run(
    case_fixture(),
    genome = case_fixture_genome(), cores = 1L
  )
  expect_true(case$ran)
  expect_true(all(c(
    "published_ok", "in_silico_ok", "redesigned_ok"
  ) %in% names(case$verdicts)))
  expect_true(isTRUE(case$verdicts$in_silico_ok))
  expect_true(isTRUE(case$verdicts$redesigned_ok))
  expect_true(isTRUE(case$agreement$agree))
})

test_that("a partial case is reported with its missing field and does not run", {
  case <- tidymarkers:::case_build("maize_kasp2020_mkam_01_001")
  expect_false(case$ran)
  expect_match(case$reason, "partial: missing genome_build")
  expect_true(grepl("region", case$reason, fixed = TRUE))
  expect_false(case$row$runnable[[1L]])
})

test_that("a disagreement names a suspected field", {
  skip_if_no_oligoarrayaux()
  case <- case_fixture()
  # one AS arm for both alleles: the published trio cannot tell T from C
  case$primers$sequence[case$primers$role == "AS_alt"] <-
    case$primers$sequence[case$primers$role == "AS_ref"]
  case <- tidymarkers:::case_run(case, genome = case_fixture_genome(), cores = 1L)
  expect_false(isTRUE(case$verdicts$in_silico_ok))
  expect_false(isTRUE(case$agreement$agree))
  expect_identical(case$agreement$suspected_field, "published_primers")
  expect_true(nzchar(case$agreement$reason))
})

test_that("the case object round-trips through saveRDS/readRDS", {
  skip_if_no_oligoarrayaux()
  case <- tidymarkers:::case_run(
    case_fixture(),
    genome = case_fixture_genome(), cores = 1L
  )
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(case, path)
  back <- readRDS(path)
  expect_s3_class(back, "marker_case")
  expect_identical(back$id, case$id)
  expect_equal(back$verdicts, case$verdicts)
  expect_equal(back$agreement, case$agreement)
})

test_that("a converted partial case carries all three verdict columns with a reason", {
  # the evidence conversion records a bucket-4 row as a case even when the
  # extract prints no build/region/alleles: ADR 0231 keeps it as a partial with
  # the missing field named, and the object still carries the three verdicts
  case <- tidymarkers:::case_build("makhoul2020")
  expect_false(case$ran)
  expect_true(all(c(
    "published_ok", "in_silico_ok", "redesigned_ok"
  ) %in% names(case$verdicts)))
  expect_true(is.na(case$verdicts$in_silico_ok))
  expect_true(is.na(case$verdicts$redesigned_ok))
  expect_match(case$reason, "missing genome_build")
  expect_match(case$reason, "alleles")
})
