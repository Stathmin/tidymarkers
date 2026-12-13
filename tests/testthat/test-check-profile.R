# The profile gate is a promise, not a convention: a speed-labelled wave with
# no dated stage table must fail, and the older waves that predate the recorder
# must not be retro-fitted.

test_that("a speed wave without a profile artifact fails, with one passes", {
  script <- testthat::test_path("..", "..", "dev", "check-profile.R")
  skip_if_not(
    file.exists(script),
    "dev/check-profile.R is not shipped in the installed package"
  )
  root <- withr::local_tempdir()
  dir.create(file.path(root, "docs", "metrics", "profile"), recursive = TRUE)
  writeLines(
    c(
      "# news", "", "## 0.5.0 (2026-12-13)", "", "### Speed", "",
      "- one screen per system"
    ),
    file.path(root, "NEWS.md")
  )
  run <- function(...) {
    out <- system2(
      file.path(R.home("bin"), "Rscript"),
      c(script, "--root", root, ...),
      stdout = TRUE, stderr = TRUE
    )
    list(status = if (is.null(attr(out, "status"))) 0L else attr(out, "status"), text = paste(out, collapse = "\n"))
  }

  missing <- run()
  expect_identical(missing$status, 1L)
  expect_match(missing$text, "no complete profile artifact", fixed = TRUE)

  dir <- file.path(root, "docs", "metrics", "profile", "2026-12-13-design-kasp")
  dir.create(dir, recursive = TRUE)
  for (f in c("stages.csv", "top.csv", "counters.json")) {
    writeLines("x", file.path(dir, f))
  }
  present <- run()
  expect_identical(present$status, 0L)
  expect_match(present$text, "ok: every speed-labelled wave", fixed = TRUE)
})

test_that("a speed wave older than the recorder is not required", {
  script <- testthat::test_path("..", "..", "dev", "check-profile.R")
  skip_if_not(
    file.exists(script),
    "dev/check-profile.R is not shipped in the installed package"
  )
  root <- withr::local_tempdir()
  writeLines(
    c("# roadmap", "", "## OLD (2026-12-12)", "", "- [x] **Speed.** old run"),
    file.path(root, "ROADMAP.md")
  )
  out <- system2(
    file.path(R.home("bin"), "Rscript"),
    c(script, "--root", root),
    stdout = TRUE, stderr = TRUE
  )
  expect_identical(if (is.null(attr(out, "status"))) 0L else attr(out, "status"), 0L)
})
