#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-idioms.R  --  a claim about the build is measured, not remembered
# =============================================================================
#  `AGENTS.md` ("R behaviour on this build that has bitten real work") is the
#  list every agent trusts before touching a slicer, a lookup or a reducer.  It
#  is prose: nothing re-ran it.  On 2026-11-29 five of its five base-R members
#  were re-measured on R 4.6.1 and every one was wrong or misleading as
#  written - `substr()` was called non-vectorised (it is, over `x`), `c()` on a
#  matrix was said to count columns (it counts every cell), `x[cbind()]` was
#  said to cross-product (only for an atomic `x`), `%in%` was said to give a
#  length-4 logical (it gives `length(x)` and maps `NA` to `FALSE`), and
#  `x[NA]` was said to read out of range (it answers `NA` in place).  The sixth
#  member, `paste0()` on a zero-length argument, was added the same day: it
#  answered `"x: "` and made this gate print one bare failure for no subset.
#
#  This gate makes the list executable: each member is a row here, quoted
#  verbatim from `AGENTS.md`, and re-measured on every run.  The doc may not
#  drop a quoted expression, and the build may not stop agreeing with one.
#
#  Fails when:
#    - a quoted expression no longer appears in AGENTS.md  (doc drift)
#    - the build disagrees with the documented answer        (wrong claim)
#  Passes a built-in self-test on every run, so a comparator that stopped
#  discriminating is caught.
#
#  Run:  Rscript dev/check-idioms.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

m <- matrix(1:6, 2L)
v <- c(10, 20, 30, 40, 50, 60)

# `expr` is the code span the doc quotes; `want` is what that span must answer.
claims <- list(
  list(expr = 'NA %in% c("A", "C")', want = FALSE),
  list(expr = 'match(NA, c("A", "C"))', want = NA_integer_),
  list(expr = '"AC" %in% c("A", "C")', want = FALSE),
  list(expr = "which(c(TRUE, NA, TRUE))", want = c(1L, 3L)),
  list(expr = "c(1, 2, 3)[NA]", want = c(NA_real_, NA_real_, NA_real_)),
  list(expr = "c(1, 2, 3)[c(TRUE, NA, TRUE)]", want = c(1, NA, 3)),
  list(expr = 'substr(c("abcd", "efgh"), 1, 2)', want = c("ab", "ef")),
  list(expr = 'substr("ACGT", 1:3, 2:4)', want = "AC"),
  list(expr = 'substring("ACGT", 1:3, 2:4)', want = c("AC", "CG", "GT")),
  list(expr = "length(c(matrix(1:6, 2), TRUE, FALSE))", want = 8L),
  list(expr = 'paste0("x: ", character(0))', want = "x: "),
  list(expr = 'length(paste0("x: ", character(0)))', want = 1L),
  list(expr = "m[cbind(c(1, 1), c(1, 2))]", want = c(1L, 3L)),
  list(expr = "v[cbind(c(1, 1), c(1, 2))]", want = c(10, 10, 10, 20))
)

measure <- function(claim) {
  tryCatch(eval(parse(text = claim$expr)[[1L]]), error = function(e) e)
}

agrees <- function(claim) identical(measure(claim), claim$want)

# self-test: the comparator must reject a claim the build contradicts
self_test <- !agrees(list(expr = "1 + 1", want = 3L)) &&
  agrees(list(expr = "1 + 1", want = 2))

doc <- paste(readLines("AGENTS.md", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
quoted <- vapply(claims, function(cl) grepl(cl$expr, doc, fixed = TRUE), logical(1))
wrong <- !vapply(claims, agrees, logical(1))

failures <- character()
if (!self_test) {
  failures <- c(failures, "self-test failed: the comparator no longer discriminates")
}
if (any(!quoted)) {
  failures <- c(
    failures,
    paste0("AGENTS.md no longer quotes: ", vapply(claims[!quoted], `[[`, "", "expr"))
  )
}
if (any(wrong)) {
  detailed <- vapply(claims[wrong], function(cl) {
    paste0(
      "build disagrees with AGENTS.md: ", cl$expr,
      " (documented ", paste(deparse(cl$want), collapse = ""),
      ", measured ", paste(deparse(measure(cl)), collapse = ""), ")"
    )
  }, "")
  failures <- c(failures, detailed)
}

if (length(failures)) {
  for (f in failures) {
    message("  fail ", f)
  }
  message("fail: ", length(failures), " R-idiom problem(s) on ", R.version.string)
  quit(status = 1L)
}

message(
  "  ok   ", length(claims), " claim(s) re-measured on ", R.version.string,
  ", every one quoted in AGENTS.md; self-test passed"
)
