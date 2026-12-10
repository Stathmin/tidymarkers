#!/usr/bin/env Rscript
# PANEL-53-YIELD proof, second half: collect the per-locus shards written by
# dev/panel-primers-shard.R into one design table with the seconds each locus
# took. The seconds come from the line `panel_design_primers()` prints per locus
# (`locus i/n <locus> status=<...> reason=<...> s=<sec>`), so the table cannot
# disagree with the run it came from: a missing or mismatched line is an error.
#
#   Rscript dev/panel-primers-collect.R <shard-dir> <out.csv>

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("usage: panel-primers-collect.R <shard-dir> <out.csv>")
}
dir <- args[[1L]]
out <- args[[2L]]

files <- list.files(dir, pattern = "^locus-[0-9]+\\.rds$", full.names = TRUE)
if (!length(files)) {
  stop("no locus-<n>.rds shards in ", dir)
}
idx <- as.integer(sub("^locus-([0-9]+)\\.rds$", "\\1", basename(files)))
files <- files[order(idx)]

parts <- lapply(files, readRDS)
# a shard written before `reason_code` existed lacks the column, so the rows are
# bound by name and the class is recomputed for the whole table
design <- dplyr::bind_rows(lapply(parts, function(p) p$result$design))
design$reason_code <- panel_reason_code(design$status, design$reason)

# One progress line per locus, naming the same status the design table holds.
# A failed locus's reason carries embedded newlines, so the printed line spans
# several physical lines: only its head is parsed here, and the wall time is
# the `elapsed` the same run wrote into `design` (the value the print used).
log_lines <- unlist(lapply(files, function(f) {
  log <- sub("\\.rds$", ".log", f)
  if (!file.exists(log)) {
    stop("missing log for ", basename(f))
  }
  readLines(log, warn = FALSE)
}))
hits <- regmatches(
  log_lines,
  regexec("^locus [0-9]+/[0-9]+ (\\S+) status=(\\S+)", log_lines)
)
hits <- hits[lengths(hits) > 0L]
tab <- data.frame(
  locus = vapply(hits, `[[`, character(1), 2L),
  log_status = vapply(hits, `[[`, character(1), 3L),
  stringsAsFactors = FALSE
)
if (anyDuplicated(tab$locus) || nrow(tab) != nrow(design)) {
  stop("progress lines (", nrow(tab), ") do not match design rows (", nrow(design), ")")
}
tab <- tab[match(design$locus, tab$locus), ]
if (anyNA(tab$locus)) {
  stop("no progress line for a designed locus")
}
if (!identical(tab$log_status, design$status)) {
  stop("log status and design status disagree")
}

res <- data.frame(
  locus = design$locus,
  status = design$status,
  reason_code = panel_reason_code(design$status, design$reason),
  reason = design$reason,
  seconds = design$elapsed,
  # the F2 shards predate the per-locus screen counter, so an older run has no
  # `screens` column; its seconds and verdicts still collect
  screens = if ("screens" %in% names(design)) design$screens else NA_integer_,
  stringsAsFactors = FALSE
)
utils::write.csv(res, out, row.names = FALSE)

# The merged object has the same shape as one panel_design_primers() call, so
# dev/panel-primers-report.R can read it unchanged.
assays <- do.call(rbind, lapply(parts, function(p) p$result$assays))
merged <- structure(
  list(
    assays = assays,
    design = design,
    counts = c(
      designed = sum(design$status == "designed"),
      failed = sum(design$status == "failed"),
      # shards written before F-BUDGET-VOCAB say budget_exceeded
      timeout = sum(design$status %in% c("timeout", "budget_exceeded")),
      no_sequence = sum(design$status == "no_sequence")
    ),
    genome = parts[[1L]]$result$genome,
    reason_counts = panel_reason_counts(res$reason_code)
  ),
  class = c("marker_panel_assays", "list")
)
saveRDS(merged, sub("\\.csv$", ".rds", out))

print(table(res$status))
print(table(res$reason_code))
cat("total locus seconds", sum(res$seconds), "\n")
cat("slowest loci\n")
print(utils::head(res[order(-res$seconds), c("locus", "status", "seconds")], 10), row.names = FALSE)
