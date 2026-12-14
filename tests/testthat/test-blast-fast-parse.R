# =============================================================================
#  T19: the BLAST report parser and the policy cache
# =============================================================================

test_that("the readr BLAST parser returns the same table as the rBLAST reader", {
  fields <- tidymarkers:::blast_out_fields()
  tf <- tempfile(fileext = ".tsv")
  rows <- c(
    paste(
      c(
        "p1", "chr1", "100", "20", "0", "0", "1", "20", "100", "119",
        "0.01", "40.5", "ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"
      ),
      collapse = "\t"
    ),
    paste(
      c(
        "p2", "chr2", "93.3", "15", "1", "0", "1", "20", "500", "486",
        "0.5", "22.0", "ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGA"
      ),
      collapse = "\t"
    )
  )
  writeLines(rows, tf)
  old <- utils::read.table(
    tf,
    sep = "\t", quote = "", col.names = fields,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  new <- tidymarkers:::screen_blast_parse(tf, fields)
  expect_equal(as.data.frame(new), old, check.attributes = FALSE)
  expect_equal(nrow(new), 2L)

  empty <- tempfile(fileext = ".tsv")
  file.create(empty)
  got <- tidymarkers:::screen_blast_parse(empty, fields)
  expect_equal(nrow(got), 0L)
  expect_named(got, fields)
})

test_that("specificity_policy() answers a cached object for the same arguments", {
  a <- tidymarkers:::specificity_policy("pcr")
  testthat::local_mocked_bindings(
    specificity_policy_build = function(...) stop("policy rebuilt"),
    .package = "tidymarkers"
  )
  b <- tidymarkers:::specificity_policy("pcr")
  expect_identical(a, b)
})
