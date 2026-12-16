#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-gallery.R  --  render every gallery scheme into a temp dir and fail
#  if the render list contains any PLOT FAIL or SKIP.
# =============================================================================
#  The gallery SVGs are committed artefacts; this check renders the same list
#  into a temporary directory so it never touches the tree, and relies on
#  dev/render-gallery.R's own failure guard.  A missing OligoArrayAux skips.
#
#  Run:  Rscript dev/check-gallery.R
# =============================================================================
root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

suppressMessages(pkgload::load_all(root, quiet = TRUE))
tool <- tryCatch(tidymarkers:::oligoarrayaux_paths(), error = function(e) NULL)
if (is.null(tool)) {
  message("gallery render list: skip (OligoArrayAux not available)")
  quit(status = 0L)
}
env <- c(
  paste0("PATH=", tool$bin, .Platform$path.sep, Sys.getenv("PATH")),
  if (!is.na(tool$dat)) paste0("UNAFOLDDAT=", tool$dat)
)
out <- tempfile("tm-gallery-")
dir.create(out)
on.exit(unlink(out, recursive = TRUE), add = TRUE)
log <- tempfile(fileext = ".log")
status <- system2(
  file.path(R.home("bin"), "Rscript"),
  c("dev/render-gallery.R", paste0("--out=", out)),
  stdout = log, stderr = log,
  env = env
)
lines <- readLines(log, warn = FALSE)
skip <- lines[grepl("^gallery render list: skip", lines)]
if (length(skip)) {
  message(skip[[1L]])
  quit(status = 0L)
}
if (any(grepl("PLOT FAIL|^SKIP ", lines))) {
  cat(lines[grepl("PLOT FAIL|^SKIP ", lines)], sep = "\n")
  stop("gallery render list contains a failed or skipped scheme", call. = FALSE)
}
if (!identical(as.integer(status), 0L)) {
  tail <- utils::tail(lines, 20L)
  cat(tail, sep = "\n")
  stop("gallery render script exited with status ", status, call. = FALSE)
}
done <- lines[grepl("^done: ", lines)]
message("gallery render list: ok (", tail(done, 1L), ")")
