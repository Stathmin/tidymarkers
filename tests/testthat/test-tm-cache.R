test_that("primer_tm caches repeated oligos by sequence and conditions", {
  seqs <- c("GAAGGTGACCAAGTTCATGCT", "GAAGGTGACCAAGTTCATGCT", "TTTTGGCGCGCCGATATATAT")
  state <- tidymarkers:::.marker_state
  rm(list = ls(state$tm_cache, all.names = TRUE), envir = state$tm_cache)
  perf_reset()
  a <- primer_tm(seqs)
  calls1 <- perf_snapshot()$TmCalculator$calls
  expect_equal(calls1, 2L)
  b <- primer_tm(seqs)
  expect_identical(a, b)
  expect_equal(perf_snapshot()$TmCalculator$calls, calls1)
  expect_equal(primer_tm(seqs[1]), a[1])
})
