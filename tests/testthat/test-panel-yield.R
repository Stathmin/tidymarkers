# The panel-yield contract: a panel-level number is 53 locus rows, or a stated
# pilot that names the command for the rest. dev/check-panel-yield.R makes that
# scope executable. R CMD check ships neither dev/ nor docs/, so these
# subprocess cases skip in the built package.

script <- testthat::test_path("..", "..", "dev", "check-panel-yield.R")
artifact <- testthat::test_path(
  "..", "..", "docs", "metrics", "panel-53-yield-unmeasured-2026-12-10.md"
)
panel <- testthat::test_path(
  "..", "..", "docs", "metrics", "t-panel-primers-2026-12-09.md"
)

run_gate <- function(artifact_path = NULL, panel_path = NULL) {
  args <- shQuote(script)
  if (!is.null(artifact_path)) args <- c(args, shQuote(artifact_path))
  if (!is.null(panel_path)) args <- c(args, shQuote(panel_path))
  out <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"), args,
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(out, "status")
  list(
    status = if (is.null(status)) 0L else as.integer(status),
    output = paste(out, collapse = "\n")
  )
}

test_that("a 53-row panel table passes and prints the split", {
  testthat::skip_if_not(file.exists(script), "dev/check-panel-yield.R is not shipped")
  testthat::skip_if_not(file.exists(artifact), "the measurement artifact is not shipped")
  res <- run_gate()
  expect_identical(res$status, 0L)
  expect_match(res$output, "53 loci", fixed = TRUE)
  expect_match(res$output, "designed=26 failed=27 no_sequence=0", fixed = TRUE)
})

test_that("deleting one locus row fails naming the missing locus", {
  testthat::skip_if_not(file.exists(script), "dev/check-panel-yield.R is not shipped")
  testthat::skip_if_not(file.exists(artifact), "the measurement artifact is not shipped")
  lines <- readLines(artifact, warn = FALSE, encoding = "UTF-8")
  keep <- !grepl("`shared:plant_height_cm:L03`", lines, fixed = TRUE)
  mutated <- withr::local_tempfile(fileext = ".md")
  writeLines(lines[keep], mutated, useBytes = TRUE)
  res <- run_gate(mutated)
  expect_false(identical(res$status, 0L))
  expect_match(res$output, "missing locus shared:plant_height_cm:L03", fixed = TRUE)
})

test_that("a 3-row table labelled full panel fails", {
  testthat::skip_if_not(file.exists(script), "dev/check-panel-yield.R is not shipped")
  pilot <- withr::local_tempfile(fileext = ".md")
  writeLines(c(
    "# Full panel yield",
    "",
    "| locus | status | seconds |",
    "|---|---|---|",
    "| L01 | designed | 46.4 |",
    "| L02 | failed | 1.1 |",
    "| L03 | designed | 36.7 |"
  ), pilot)
  res <- run_gate(pilot, panel)
  expect_false(identical(res$status, 0L))
  expect_match(res$output, "fail", fixed = TRUE)
})
