# =============================================================================
#  T13: a saturated screen is an evaluation row (warning), not a side field
# =============================================================================

test_that("a saturated screen adds a warning evaluation row and turns the verdict warn", {
  base <- tibble::tibble(
    stage = "assay",
    criterion = c("in-silico PCR products (n)", "in-silico PCR (REF 1 / ALT 0)"),
    observed = c(1, 1),
    limit = c("1", "REF=1, ALT=0"),
    status = marker_check_status(c("pass", "pass"))
  )
  saturated <- list(saturated = "max_target_seqs (500) reached; screen is saturated, not clean")
  out <- marker_with_saturation(base, saturated)
  row <- out[out$criterion == "screen saturated", , drop = FALSE]
  expect_equal(nrow(row), 1L)
  expect_equal(as.character(row$status), "fail")
  expect_equal(as.character(row$severity), "warning")
  expect_match(row$detail, "max_target_seqs")
  expect_equal(evaluation_verdict(out), "warn")

  clean <- marker_with_saturation(base, list(saturated = character()))
  expect_false("screen saturated" %in% clean$criterion)
  expect_equal(evaluation_verdict(clean), "usable")
})
