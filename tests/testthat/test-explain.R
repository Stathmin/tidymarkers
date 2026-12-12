# `marker_explain()` is a view over the acceptance table, and the table it may
# be handed has two layouts: `status` (current) or `pass` alone (legacy, where
# `NA` was unknown). Both are resolved by the shared resolver (ADR 0205, 0207).

test_that("a legacy check table is explained, not refused (ZV276)", {
  legacy <- tibble::tibble(
    criterion = c("AS GC", "off-target exact primer hits (n)"),
    observed = c(70, NA_real_),
    limit = c("40-60", "0"),
    pass = c(FALSE, NA)
  )
  ex <- NULL
  expect_no_warning(ex <- marker_explain(legacy))
  expect_equal(nrow(ex), 2L)
  expect_equal(ex$status, c("fail", "unknown"))
  expect_equal(attr(ex, "headline"), "0 passed, 1 failed, 1 unknown")
  expect_match(ex$reason[1L], "outside 40-60", fixed = TRUE)
  expect_match(ex$reason[2L], "not evaluated", fixed = TRUE)
})

test_that("a legacy all-pass table explains every row as a pass (ZV276)", {
  legacy <- tibble::tibble(
    criterion = c("AS GC", "amplicon (bp)"),
    observed = c(50, 120),
    limit = c("40-60", "60-200"),
    pass = c(TRUE, TRUE)
  )
  ex <- marker_explain(legacy)
  expect_equal(ex$status, c("pass", "pass"))
  expect_equal(attr(ex, "headline"), "2 passed, 0 failed, 0 unknown")
})

test_that("the artefact writer reaches the view with a legacy table (ZV276)", {
  # marker_artefact() calls marker_explain(artefact_checks(solved)), and a solved
  # object written before statuses existed carries a pass-only evaluation; the
  # writer must still produce why.csv instead of erroring
  legacy <- tibble::tibble(
    criterion = c("AS GC", "off-target exact primer hits (n)"),
    observed = c(70, NA_real_),
    limit = c("40-60", "0"),
    pass = c(FALSE, NA)
  )
  solved <- list(report = tibble::tibble(
    ok = TRUE, label = "1:1:A>G", scheme = "kasp",
    marker = list(list(evaluation = legacy))
  ))
  checks <- tidymarkers:::artefact_checks(solved)
  expect_equal(nrow(checks), 2L) # one row per check, each stamped with the target
  expect_true(all(checks$target == "1:1:A>G"))
  expect_false("status" %in% names(checks))
  ex <- marker_explain(checks)
  expect_equal(ex$status, c("fail", "unknown"))
  expect_equal(attr(ex, "headline"), "0 passed, 1 failed, 1 unknown")
})
