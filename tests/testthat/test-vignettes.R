# Vignette sources stay self-describing: the YAML title and VignetteIndexEntry
# agree (so R CMD build emits no mismatch warning) and every R chunk parses.
vignette_r_chunks <- function(lines) {
  inside <- FALSE
  chunks <- list()
  current <- character()
  for (line in lines) {
    if (!inside) {
      if (grepl("^\\s*```\\{r[ ,}]", line)) {
        inside <- TRUE
        current <- character()
      }
      next
    }
    if (grepl("^\\s*```\\s*$", line)) {
      chunks[[length(chunks) + 1L]] <- current
      inside <- FALSE
      next
    }
    current <- c(current, line)
  }
  chunks
}

test_that("all vignettes have matching title/index entry and parsable R chunks", {
  dir <- testthat::test_path("..", "..", "vignettes")
  skip_if_not(dir.exists(dir), "vignette sources are not present (installed check)")
  files <- list.files(dir, pattern = "[.]Rmd$", full.names = TRUE)
  expect_length(files, 9L)
  for (path in files) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    title_line <- grep("^title:", lines, value = TRUE)
    index_line <- grep("VignetteIndexEntry", lines, value = TRUE)
    expect_equal(length(title_line), 1L, info = basename(path))
    expect_equal(length(index_line), 1L, info = basename(path))
    title <- trimws(sub('^title:\\s*"?([^"]*)"?\\s*$', "\\1", title_line[[1L]]))
    index <- sub("^.*VignetteIndexEntry\\{([^}]*)\\}.*$", "\\1", index_line[[1L]])
    expect_identical(title, index, info = basename(path))
    chunks <- vignette_r_chunks(lines)
    for (i in seq_along(chunks)) {
      expect_error(
        parse(text = paste(chunks[[i]], collapse = "\n")),
        NA,
        info = paste(basename(path), "chunk", i)
      )
    }
  }
})

test_that("reading-results documents the marker system and shared readout layer", {
  dir <- testthat::test_path("..", "..", "vignettes")
  skip_if_not(file.exists(file.path(dir, "reading-results.Rmd")), "vignette sources absent")
  txt <- paste(readLines(file.path(dir, "reading-results.Rmd"), warn = FALSE), collapse = "\n")
  expect_match(txt, "design_system\\(", all = FALSE)
  expect_match(txt, "marker_readout\\(", all = FALSE)
  expect_match(txt, "readout_signal", fixed = TRUE)
  expect_match(txt, "adverse_effect", fixed = TRUE)
  expect_match(txt, "marker_traps", fixed = TRUE)
})
