# =============================================================================
#  T11: a warning criterion that fails does not doom a marker
# =============================================================================
#  The registry declares each acceptance check's severity (blocking | warning);
#  evaluation_verdict() reads it as data: only a blocking failure is "doomed",
#  only a blocking unknown is "unknown"; warning failures or unknowns make the
#  verdict "warn".  system_verdict() follows the same map.

ev_table <- function(criterion, status) {
  tibble::tibble(
    stage = "assay",
    criterion = criterion,
    observed = 1,
    limit = "1",
    status = status
  )
}

test_that("a marker whose only failure is a warning criterion is warn", {
  ev <- ev_table(
    c("in-silico PCR products (n)", "inverted repeat (arms>=4, loop<=6)"),
    c("pass", "fail")
  )
  expect_equal(evaluation_verdict(ev), "warn")
})

test_that("a blocking failure dooms a marker even with warning passes", {
  ev <- ev_table(
    c("in-silico PCR products (n)", "off-target exact primer hits (n)"),
    c("fail", "pass")
  )
  expect_equal(evaluation_verdict(ev), "doomed")
})

test_that("a blocking unknown keeps the verdict unknown", {
  ev <- ev_table(
    c("in-silico PCR (REF 1 / ALT 0)", "inverted repeat (arms>=4, loop<=6)"),
    c("unknown", "pass")
  )
  expect_equal(evaluation_verdict(ev), "unknown")
})

test_that("an unknown on a warning criterion stays warn, not unknown-blocking", {
  ev <- ev_table(
    c("in-silico PCR (REF 1 / ALT 0)", "AS 3' mismatch base pair"),
    c("pass", "unknown")
  )
  expect_equal(evaluation_verdict(ev), "warn")
})

test_that("warning fail plus blocking pass is warn", {
  ev <- ev_table(
    c(
      "in-silico PCR products (n)",
      "in-silico PCR (REF 1 / ALT 0)",
      "off-target exact primer hits (n)"
    ),
    c("pass", "pass", "fail")
  )
  expect_equal(evaluation_verdict(ev), "warn")
})

test_that("system_verdict maps the same evaluation to warn and fail", {
  warn_ev <- ev_table(
    c("in-silico PCR (REF 1 / ALT 0)", "inverted repeat (arms>=4, loop<=6)"),
    c("pass", "fail")
  )
  fail_ev <- ev_table(
    c("in-silico PCR products (n)", "in-silico PCR (REF 1 / ALT 0)"),
    c("fail", "pass")
  )
  warn_marker <- structure(
    list(scheme = "kasp", evaluation = warn_ev),
    class = c("marker_assay", "marker")
  )
  fail_marker <- structure(
    list(scheme = "kasp", evaluation = fail_ev),
    class = c("marker_assay", "marker")
  )
  expect_equal(system_verdict(warn_marker, TRUE), "warn")
  expect_equal(system_verdict(fail_marker, TRUE), "fail")
})
