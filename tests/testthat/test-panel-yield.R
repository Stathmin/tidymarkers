# The panel-yield contract: a panel-level number is 53 locus rows, or a stated
# pilot that names the command for the rest. dev/check-panel-yield.R makes that
# scope executable. R CMD check ships neither dev/ nor docs/, so these
# subprocess cases skip in the built package.

script <- testthat::test_path("..", "..", "dev", "check-panel-yield.R")
artifact <- testthat::test_path(
  "..", "..", "docs", "metrics", "panel-yield-ledger-2026-12-10.md"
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
  expect_match(res$output, "designed=48 failed=5 no_sequence=0", fixed = TRUE)
})

test_that("a hand-edited ledger number fails against the committed measurement", {
  testthat::skip_if_not(file.exists(script), "dev/check-panel-yield.R is not shipped")
  testthat::skip_if_not(file.exists(artifact), "the ledger is not shipped")
  lines <- readLines(artifact, warn = FALSE, encoding = "UTF-8")
  line <- grep("shared:plant_height_cm:L03", lines, fixed = TRUE)[[1L]]
  lines[[line]] <- sub("49.8", "49.9", lines[[line]], fixed = TRUE)
  mutated <- withr::local_tempfile(fileext = ".md")
  writeLines(lines, mutated, useBytes = TRUE)
  res <- run_gate(mutated)
  expect_false(identical(res$status, 0L))
  expect_match(res$output, "not the committed measurement", fixed = TRUE)
})

test_that("a stale published panel number is refused", {
  testthat::skip_if_not(file.exists(script), "dev/check-panel-yield.R is not shipped")
  stale <- withr::local_tempfile(fileext = ".md")
  text <- readLines(panel, warn = FALSE, encoding = "UTF-8")
  writeLines(sub("48 designed,", "26 designed,", text, fixed = TRUE), stale, useBytes = TRUE)
  res <- run_gate(artifact, stale)
  expect_false(identical(res$status, 0L))
  expect_match(res$output, "does not carry the measured `48 designed`", fixed = TRUE)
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
