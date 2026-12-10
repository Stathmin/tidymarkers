#!/usr/bin/env Rscript
# =============================================================================
#  dev/panel-yield-ledger.R  --  regenerate the 53-locus panel-yield ledger
# =============================================================================
#  One command, one table: the measured status, wall time and genome-screen
#  count of every shipped GKASP locus, plus the driver's failure reason
#  verbatim.  The measurement is committed beside the artefact:
#
#    docs/metrics/panel-yield-ledger-2026-12-10.csv
#      locus, status, reason_code, reason, seconds, screens
#
#  The table between the `ledger:start` / `ledger:end` markers in
#  docs/metrics/panel-yield-ledger-2026-12-10.md is a pure function of that
#  CSV, so a clean checkout reproduces the table byte for byte.
#
#  Run:  Rscript dev/panel-yield-ledger.R            # rewrite marker region
#        Rscript dev/panel-yield-ledger.R --table    # print the region only
#        Rscript dev/panel-yield-ledger.R --check    # exit 1 if it would change
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})

csv_path <- file.path(root, "docs", "metrics", "panel-yield-ledger-2026-12-10.csv")
doc_path <- file.path(root, "docs", "metrics", "panel-yield-ledger-2026-12-10.md")
csv_sha256 <- "4eb6916f3765a63dff5420a2e718bea5785b7ef1b995847f5a6be6c9b1de7d59"
start_marker <- "<!-- ledger:start -->"
end_marker <- "<!-- ledger:end -->"

sha256 <- function(path) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("the `digest` package is needed to verify the fixture sha256")
  }
  digest::digest(file = path, algo = "sha256")
}

read_ledger <- function(path = csv_path) {
  rows <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  needed <- c("locus", "status", "reason_code", "reason", "seconds", "screens")
  if (!identical(names(rows), needed)) {
    stop("ledger CSV must have columns ", paste(needed, collapse = ", "))
  }
  rows
}

# The table cell carries the driver reason's own opening clause; the full
# multi-line reason is reproduced verbatim in the appendix below it.
reason_cell <- function(reason) {
  if (is.na(reason) || !nzchar(reason)) {
    return("\u2014")
  }
  sub(":.*$", "", reason)
}

table_region <- function(rows) {
  counts <- table(factor(rows$status, levels = c("designed", "failed", "no_sequence")))
  total <- sum(as.numeric(rows$seconds), na.rm = TRUE)
  out <- c(
    sprintf(
      "Measured %d loci: %d designed, %d failed, %d no_sequence; total locus",
      nrow(rows), counts[["designed"]], counts[["failed"]], counts[["no_sequence"]]
    ),
    sprintf("wall time %.1f s, worst locus %.1f s.", total, max(rows$seconds, na.rm = TRUE)),
    "",
    "| locus | status | reason_code | seconds | screens | failure reason (driver) |",
    "|---|---|---|---:|---:|---|",
    sprintf(
      "| `%s` | %s | %s | %.1f | %d | %s |",
      rows$locus, rows$status, rows$reason_code, rows$seconds, rows$screens,
      vapply(rows$reason, reason_cell, character(1))
    ),
    "",
    "### Appendix A. Failure reasons verbatim",
    "",
    "The driver's `reason` for every `failed` locus, unchanged from the ledger CSV.",
    ""
  )
  failed <- rows[rows$status == "failed", , drop = FALSE]
  for (i in seq_len(nrow(failed))) {
    out <- c(
      out,
      sprintf("#### `%s`", failed$locus[[i]]),
      "",
      "````text",
      strsplit(failed$reason[[i]], "\n", fixed = TRUE)[[1L]],
      "````",
      ""
    )
  }
  out
}

replace_region <- function(doc, region) {
  lines <- strsplit(doc, "\n", fixed = TRUE)[[1L]]
  start <- which(lines == start_marker)
  end <- which(lines == end_marker)
  if (length(start) != 1L || length(end) != 1L || end < start) {
    stop("the ledger document needs exactly one ", start_marker, " and one ", end_marker)
  }
  paste(c(lines[seq_len(start)], region, lines[end:length(lines)]), collapse = "\n")
}

main <- function(args) {
  actual <- sha256(csv_path)
  if (!identical(actual, csv_sha256)) {
    stop("ledger CSV sha256 is ", actual, ", expected ", csv_sha256)
  }
  rows <- read_ledger()
  region <- table_region(rows)
  if ("--table" %in% args) {
    cat(region, sep = "\n")
    return(invisible(0L))
  }
  doc <- paste(readLines(doc_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  updated <- replace_region(doc, region)
  if ("--check" %in% args) {
    if (!identical(updated, doc)) {
      stop("the ledger table is stale; run `Rscript dev/panel-yield-ledger.R`")
    }
    message("  ok   ledger table matches the committed measurement")
    return(invisible(0L))
  }
  writeLines(updated, doc_path, useBytes = TRUE)
  message("  ok   rewrote the ledger table from ", basename(csv_path), " (", nrow(rows), " loci)")
  invisible(0L)
}

if (sys.nframe() == 0L) {
  main(commandArgs(trailingOnly = TRUE))
}
