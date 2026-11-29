#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-empty-schema.R  --  an empty answer keeps its documented columns
# =============================================================================
#  ADR 0136, 0140, 0141, 0152 and 0153 named the rule one member at a time: a
#  result with no rows still answers the columns its populated call returns.
#  The mechanism that broke each one was the same: an empty path answered
#  `tibble::tibble()`, a 0x0 table that `nrow()` and `print()` hide, while
#  `$column` reads `NULL` and `dplyr::filter()` fails on a missing column.
#
#  This gate makes the roster checked, not remembered: a top-level function in
#  R/ whose body contains a bare `tibble::tibble()` must be registered in
#  `dev/empty-schema.yml` with a reason, or answer a schema instead.  The call
#  is matched regardless of the whitespace inside its parentheses (ADR 0171):
#  the same call split over two lines is the same 0x0 answer.
#
#  The scan is textual, over the block a top-level `name <- function` opens
#  (column 0; the style the tree already uses).  A literal assembled through a
#  variable or `rlang::exec()` is outside it.
#
#  Fails when:
#    - a bare `tibble::tibble()` has no ledger entry   (new 0x0 answer)
#    - a ledger entry no longer has a site            (stale justification)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-empty-schema.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

if (!requireNamespace("yaml", quietly = TRUE)) {
  message("skip (yaml not installed)")
  quit(status = 0L)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# The blocks one file opens with a top-level `name <- function`; a definition
# ends where the next one starts.  Indented helpers inside a function are part
# of that function's block.
function_blocks <- function(lines) {
  starts <- grep("^[A-Za-z_.][A-Za-z0-9_.]*[[:space:]]*<-[[:space:]]*function", lines)
  if (!length(starts)) {
    return(list())
  }
  ends <- c(starts[-1L] - 1L, length(lines))
  out <- vector("list", length(starts))
  for (i in seq_along(starts)) {
    name <- sub("[[:space:]]*<-.*$", "", lines[[starts[[i]]]])
    out[[i]] <- list(name = name, text = paste(lines[starts[[i]]:ends[[i]]], collapse = "\n"))
  }
  out
}

# The names of the blocks that answer a bare 0x0 tibble.
empty_sites <- function(lines) {
  blocks <- function_blocks(lines)
  nms <- vapply(blocks, function(b) b$name, character(1))
  nms[vapply(blocks, function(b) grepl("tibble::tibble\\(\\s*\\)", b$text, perl = TRUE), logical(1))]
}

# --- self-test ---------------------------------------------------------------
probe <- c(
  "empty_answer <- function(x) {",
  "  if (!length(x)) return(tibble::tibble())",
  "  tibble::tibble(a = 1)",
  "}",
  "with_schema <- function(x) tibble::tibble(a = character())",
  "space_spelling <- function(x) {",
  "  if (!length(x)) return(tibble::tibble( ))",
  "  tibble::tibble(a = 1)",
  "}",
  "newline_spelling <- function(x) {",
  "  if (!length(x)) return(tibble::tibble(",
  "  ))",
  "  tibble::tibble(a = 1)",
  "}"
)
stopifnot(identical(
  sort(empty_sites(probe)),
  c("empty_answer", "newline_spelling", "space_spelling")
))

# --- the scan ---------------------------------------------------------------
files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
sites <- unlist(lapply(files, function(f) empty_sites(readLines(f, warn = FALSE))), use.names = FALSE)
sites <- sort(unique(sites))

ledger <- yaml::read_yaml("dev/empty-schema.yml")$entries
if (is.null(ledger)) {
  ledger <- list()
}
declared <- vapply(ledger, function(e) e$symbol %||% NA_character_, character(1))
reasons <- vapply(ledger, function(e) e$reason %||% "", character(1))

failures <- character()
undeclared <- setdiff(sites, declared)
if (length(undeclared)) {
  failures <- c(failures, paste0("undeclared 0x0 answer: ", undeclared, "()"))
}
stale <- setdiff(declared, sites)
if (length(stale)) {
  failures <- c(failures, paste0("ledger entry has no site: ", stale, "()"))
}
blank <- declared[nzchar(declared) & !nzchar(reasons)]
if (length(blank)) {
  failures <- c(failures, paste0("ledger entry has no reason: ", blank, "()"))
}
duplicated <- declared[duplicated(declared)]
if (length(duplicated)) {
  failures <- c(failures, paste0("ledger entry is listed twice: ", unique(duplicated), "()"))
}

if (length(failures)) {
  for (f in failures) {
    message("  fail ", f)
  }
  message("fail: ", length(failures), " empty-schema problem(s)")
  quit(status = 1L)
}

message(
  "  ok   ", length(sites), " empty answer(s), ",
  length(declared), " registered with a reason; self-test passed"
)
