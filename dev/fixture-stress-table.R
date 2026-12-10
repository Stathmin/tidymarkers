#!/usr/bin/env Rscript
# =============================================================================
#  dev/fixture-stress-table.R  --  regenerate the fixture-stress tables
# =============================================================================
#  The 53-locus set is a FIXTURE for large-genome debugging and consistency
#  checks, not the programme panel.  The tables between the
#  `fixture-stress:start` / `fixture-stress:end` markers in
#  docs/metrics/t-fixture-stress-2026-12-10.md are a pure function of the three
#  committed measurements beside it, so a clean checkout reproduces them byte
#  for byte:
#
#    t-fixture-stress-2026-12-10.csv            one row per locus
#    t-fixture-stress-2026-12-10-attempts.csv   one row per (locus, scheme)
#    t-fixture-stress-2026-12-10-sanity.csv     the physical-gate probe
#
#  Run:  Rscript dev/fixture-stress-table.R            # rewrite the region
#        Rscript dev/fixture-stress-table.R --table    # print the region
#        Rscript dev/fixture-stress-table.R --check    # exit 1 if it would change
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})

metrics <- file.path(root, "docs", "metrics")
doc_path <- file.path(metrics, "t-fixture-stress-2026-12-10.md")
locus_path <- file.path(metrics, "t-fixture-stress-2026-12-10.csv")
attempt_path <- file.path(metrics, "t-fixture-stress-2026-12-10-attempts.csv")
sanity_path <- file.path(metrics, "t-fixture-stress-2026-12-10-sanity.csv")
start_marker <- "<!-- fixture-stress:start -->"
end_marker <- "<!-- fixture-stress:end -->"

sha256 <- function(path) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("the `digest` package is needed to verify a measurement sha256")
  }
  digest::digest(file = path, algo = "sha256")
}
expected_sha256 <- c(
  locus = "0b7370126c6a3b10f723ac7b18f4b25a74b828f8de8444067e0310bf1d95e6f2",
  attempts = "5c9dfcd801dfcc42c3c1707b361436f3d5c930840240fed2597bc8b33882a184",
  sanity = "cb410c2cc39899155727bcc352691318ddf833534fd2e227b1069ee4ce186e82"
)
for (kind in names(expected_sha256)) {
  path <- switch(kind,
    locus = locus_path,
    attempts = attempt_path,
    sanity = sanity_path
  )
  actual <- sha256(path)
  if (!identical(actual, expected_sha256[[kind]])) {
    stop(basename(path), " sha256 is ", actual, ", expected ", expected_sha256[[kind]])
  }
}

locus <- utils::read.csv(locus_path, stringsAsFactors = FALSE, check.names = FALSE)
attempts <- utils::read.csv(attempt_path, stringsAsFactors = FALSE, check.names = FALSE)
sanity <- utils::read.csv(sanity_path, stringsAsFactors = FALSE, check.names = FALSE)

cell <- function(x) ifelse(is.na(x) | !nzchar(x), "\u2014", x)
fmt <- function(x, digits = 1L) sprintf(paste0("%.", digits, "f"), x)
range_text <- function(x, digits = 2L) {
  sprintf(paste0("%.", digits, "f\u2013%.", digits, "f"), min(x), max(x))
}

region <- function() {
  counts <- table(factor(locus$status, levels = c("designed", "failed", "no_sequence")))
  scheme_tbl <- do.call(rbind, lapply(unique(attempts$scheme), function(s) {
    rows <- attempts[attempts$scheme == s, , drop = FALSE]
    data.frame(
      scheme = s, cost = unique(rows$cost)[[1L]],
      reached = nrow(rows), designed = sum(rows$ok), stringsAsFactors = FALSE
    )
  }))
  gate_order <- c("length", "gc", "tm", "homopolymer")
  gate_tbl <- do.call(rbind, lapply(gate_order, function(g) {
    rows <- sanity[sanity$gate == g, , drop = FALSE]
    if (!nrow(rows)) {
      return(NULL)
    }
    data.frame(
      gate = g, loci = nrow(rows), screens = sum(rows$screens),
      seconds = range_text(rows$secs), stringsAsFactors = FALSE
    )
  }))
  sanity_n <- sum(sanity$gate %in% gate_order)

  out <- c(
    sprintf(
      paste0(
        "Measured %d fixture loci: %d designed, %d failed, %d no_sequence; ",
        "total locus wall time %s s, median %s s, worst `%s` at %s s; ",
        "%d genome screens."
      ),
      nrow(locus), counts[["designed"]], counts[["failed"]], counts[["no_sequence"]],
      fmt(sum(locus$seconds)), fmt(stats::median(locus$seconds)),
      locus$locus[[which.max(locus$seconds)]], fmt(max(locus$seconds)),
      sum(locus$screens)
    ),
    "",
    "| locus | status | scheme | seconds | screens | ladder verdicts |",
    "|---|---|---|---:|---:|---:|",
    sprintf(
      "| `%s` | %s | %s | %s | %d | %d |",
      locus$locus, locus$status, cell(locus$scheme),
      fmt(locus$seconds), locus$screens, locus$attempts
    ),
    "",
    "### Per-scheme verdicts",
    "",
    sprintf(
      paste0(
        "The ladder walked %d (locus, scheme) verdicts. `reached` is how many ",
        "loci the ladder reached the scheme on; `designed` is how many it won. ",
        "A designed locus stops at its winner, so a scheme below it is not a ",
        "refusal by that scheme."
      ),
      nrow(attempts)
    ),
    "",
    "| scheme | cost | reached | designed | refused |",
    "|---|---:|---:|---:|---:|",
    sprintf(
      "| %s | %s | %d | %d | %d |",
      scheme_tbl$scheme, format(scheme_tbl$cost, trim = TRUE),
      scheme_tbl$reached, scheme_tbl$designed, scheme_tbl$reached - scheme_tbl$designed
    ),
    "",
    "### Physical sanity gate",
    "",
    sprintf(
      paste0(
        "`PRIMER_SANITY` refused %d of %d ARMS grids before a genome screen: ",
        "%s, %d screens total."
      ),
      sanity_n, nrow(sanity),
      paste(sprintf("%d %s", gate_tbl$loci, gate_tbl$gate), collapse = ", "),
      sum(gate_tbl$screens)
    ),
    "",
    "| gate | loci | screens | seconds |",
    "|---|---:|---:|---|",
    sprintf(
      "| %s | %d | %d | %s |",
      gate_tbl$gate, gate_tbl$loci, gate_tbl$screens, gate_tbl$seconds
    )
  )
  out
}

replace_region <- function(doc, region) {
  lines <- strsplit(doc, "\n", fixed = TRUE)[[1L]]
  start <- which(lines == start_marker)
  end <- which(lines == end_marker)
  if (length(start) != 1L || length(end) != 1L || end < start) {
    stop("the fixture-stress document needs exactly one ", start_marker, " and one ", end_marker)
  }
  paste(c(lines[seq_len(start)], region, lines[end:length(lines)]), collapse = "\n")
}

main <- function(args) {
  body <- region()
  if ("--table" %in% args) {
    cat(body, sep = "\n")
    return(invisible(0L))
  }
  doc <- paste(readLines(doc_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  updated <- replace_region(doc, body)
  if ("--check" %in% args) {
    if (!identical(updated, doc)) {
      stop("the fixture-stress tables are stale; run `Rscript dev/fixture-stress-table.R`")
    }
    message("  ok   fixture-stress tables match the committed measurements")
    return(invisible(0L))
  }
  writeLines(updated, doc_path, useBytes = TRUE)
  message("  ok   rewrote the fixture-stress tables from ", basename(locus_path))
  invisible(0L)
}

if (sys.nframe() == 0L) {
  main(commandArgs(trailingOnly = TRUE))
}
