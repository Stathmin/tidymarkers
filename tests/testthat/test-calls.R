# =============================================================================
#  Wet-lab call ledger: import, call rate, concordance
# =============================================================================
#  The report must keep the three quantities apart: how many wells were loaded
#  (call rate), how many calls agree with a truth genotype (concordance), and
#  whether both exist (validated).  A marker with no call rate is not
#  validated, and a call rate without truth is not concordance.

write_calls <- function(x) {
  path <- tempfile(fileext = ".csv")
  utils::write.csv(x, path, row.names = FALSE)
  path
}

calls_fixture <- function() {
  data.frame(
    plate = c("P1", "P1", "P1", "P1", "P1", "P1"),
    well = c("A1", "A2", "A3", "A4", "B1", "B2"),
    sample = c("S1", "S2", "S3", "S4", "S5", "S6"),
    marker = c("M1", "M1", "M1", "M1", "M2", "M2"),
    call = c("A/A", "A/B", "B/B", "NC", "", "NC"),
    stringsAsFactors = FALSE
  )
}

truth_fixture <- function() {
  data.frame(
    sample = c("S1", "S2", "S3"),
    marker = "M1",
    genotype = c("REF", "ALT", "ALT"),
    stringsAsFactors = FALSE
  )
}

test_that("import normalises the accepted call spellings", {
  calls <- marker_calls_import(write_calls(calls_fixture()))
  expect_named(calls, c("plate", "well", "sample", "marker", "call"))
  expect_equal(calls$call, c("REF", "HET", "ALT", "UNCALLED", "UNCALLED", "UNCALLED"))
  expect_equal(nrow(calls), 6L)
})

test_that("import accepts the KASP cluster spellings", {
  clusters <- data.frame(
    plate = "P1", sample = c("S1", "S2", "S3"), marker = "M1",
    call = c("A:A", "A:B", "B:B"), stringsAsFactors = FALSE
  )
  calls <- marker_calls_import(write_calls(clusters))
  expect_equal(calls$call, c("REF", "HET", "ALT"))
})

test_that("call rate counts every loaded well, not only the called ones", {
  report <- marker_validation_report(c("M1", "M2"), calls_fixture())
  m1 <- report[report$marker == "M1", ]
  m2 <- report[report$marker == "M2", ]
  expect_equal(m1$wells, 4L)
  expect_equal(m1$called, 3L)
  expect_equal(m1$call_rate, 3 / 4)
  expect_equal(m2$wells, 2L)
  expect_equal(m2$called, 0L)
  expect_equal(m2$call_rate, 0)
  # no truth was supplied, so neither marker is validated
  expect_false(m1$validated)
  expect_false(m2$validated)
  expect_equal(m1$missing_input, "truth genotypes: sample, marker, genotype for the called samples")
})

test_that("concordance is measured only against a truth genotype", {
  report <- marker_validation_report(c("M1", "M2"), calls_fixture(), truth_fixture())
  m1 <- report[report$marker == "M1", ]
  expect_equal(m1$comparable, 3L)
  expect_equal(m1$concordant, 2L) # S2 is HET against an ALT truth
  expect_equal(m1$concordance, 2 / 3)
  expect_true(m1$validated)
  # an uncalled well cannot be concordant, so M2 has no comparable call
  m2 <- report[report$marker == "M2", ]
  expect_equal(m2$comparable, 0L)
  expect_true(is.na(m2$concordance))
  expect_false(m2$validated)
})

test_that("a designed marker with no call is reported as missing, not dropped", {
  report <- marker_validation_report(c("M1", "M2", "M3"), calls_fixture(), truth_fixture())
  m3 <- report[report$marker == "M3", ]
  expect_equal(nrow(m3), 1L)
  expect_true(is.na(m3$plate))
  expect_equal(m3$wells, 0L)
  expect_true(is.na(m3$call_rate))
  expect_false(m3$validated)
  expect_equal(m3$missing_input, "calls: plate, sample, marker, call")
})

test_that("a called marker that was not designed stays visible", {
  calls <- rbind(
    calls_fixture(),
    data.frame(
      plate = "P1", well = "C1", sample = "S9", marker = "M9",
      call = "REF", stringsAsFactors = FALSE
    )
  )
  report <- marker_validation_report(c("M1", "M2"), calls)
  m9 <- report[report$marker == "M9", ]
  expect_equal(nrow(m9), 1L)
  expect_false(m9$designed)
  expect_equal(m9$called, 1L)
})

test_that("one marker on two plates has two call rates", {
  calls <- data.frame(
    plate = c("P1", "P1", "P2", "P2"),
    sample = c("S1", "S2", "S1", "S2"),
    marker = "M1",
    call = c("REF", "UNCALLED", "HET", "HET"),
    stringsAsFactors = FALSE
  )
  report <- marker_validation_report("M1", calls)
  expect_equal(nrow(report), 2L)
  expect_equal(report$call_rate[report$plate == "P1"], 0.5)
  expect_equal(report$call_rate[report$plate == "P2"], 1)
})

test_that("no laboratory run leaves every designed marker unvalidated", {
  report <- marker_validation_report(c("M1", "M2"))
  expect_equal(nrow(report), 2L)
  expect_true(all(report$designed))
  expect_true(all(report$wells == 0L))
  expect_true(all(is.na(report$call_rate)))
  expect_false(any(report$validated))
  expect_true(all(grepl("^calls:", report$missing_input)))
})

test_that("an unknown call word names the bad row instead of becoming a no-call", {
  bad <- calls_fixture()
  bad$call[[2L]] <- "maybe"
  expect_error(
    marker_calls_import(write_calls(bad)),
    "Unknown call value"
  )
})

test_that("the importer names a missing required column", {
  bad <- calls_fixture()[, c("plate", "sample", "marker")]
  expect_error(marker_calls_import(write_calls(bad)), "missing column.*call")
})

test_that("a repeated well is refused, while a repeated sample on two wells is kept", {
  bad <- calls_fixture()
  bad$well[[2L]] <- bad$well[[1L]]
  expect_error(marker_calls_import(write_calls(bad)), "repeats a well")

  rerun <- rbind(
    calls_fixture()[1L, ],
    transform(calls_fixture()[1L, ], well = "C1")
  )
  calls <- marker_calls_import(write_calls(rerun))
  expect_equal(nrow(calls), 2L)
})

test_that("truth cannot be an uncalled genotype and must be unique", {
  bad <- truth_fixture()
  bad$genotype[[1L]] <- "UNCALLED"
  expect_error(
    marker_validation_report("M1", calls_fixture(), bad),
    "Unknown truth genotype"
  )
  dup <- rbind(truth_fixture(), truth_fixture()[1L, ])
  expect_error(
    marker_validation_report("M1", calls_fixture(), dup),
    "repeats a \\(sample, marker\\)"
  )
})
