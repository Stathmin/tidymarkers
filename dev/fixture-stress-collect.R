#!/usr/bin/env Rscript
# =============================================================================
#  dev/fixture-stress-collect.R  --  collect the 53-locus fixture-stress shards
# =============================================================================
#  The 53-locus set is a FIXTURE for large-genome debugging and consistency
#  checks, not the programme panel.  One shard per slice, written by
#  dev/panel-primers-shard.R, holds the verdict, wall time, genome-screen
#  count and every (locus, scheme) ladder verdict of each locus.  This script
#  merges the shards and refuses to write a table the ladder cannot explain:
#
#    * every locus's attempts are a prefix of the full ladder, and the last
#      attempt is the scheme recorded as the winner (fail-fast);
#    * a failed locus carries one verdict per ladder scheme, no more, no less;
#    * an attempt the physical sanity gate refused paid zero screens.
#
#  Run:  Rscript dev/fixture-stress-collect.R <shard-dir> [sanity-csv]
#  Writes docs/metrics/t-fixture-stress-2026-12-10.csv and -attempts.csv,
#  and copies [sanity-csv] to -sanity.csv beside them.
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L) {
  stop("usage: fixture-stress-collect.R <shard-dir> [sanity-csv]")
}
shard_dir <- args[[1L]]
sanity_csv <- if (length(args) == 2L) args[[2L]] else NULL

files <- list.files(shard_dir, pattern = "^s[0-9]+\\.rds$", full.names = TRUE)
if (!length(files)) {
  stop("no s<n>.rds shards in ", shard_dir)
}
files <- files[order(as.integer(sub("^s([0-9]+)\\.rds$", "\\1", basename(files))))]
parts <- lapply(files, readRDS)

design <- do.call(rbind, lapply(parts, function(p) as.data.frame(p$result$design)))
attempts <- do.call(rbind, lapply(parts, function(p) as.data.frame(p$result$attempts)))
if (is.null(attempts) || !nrow(attempts)) {
  stop("the shards carry no per-scheme attempts")
}
if (anyDuplicated(design$locus)) {
  stop("a locus appears in more than one shard")
}

ladder <- unique(attempts$scheme)
if (nrow(attempts) < length(ladder) * sum(design$status == "failed")) {
  stop("a failed locus has fewer ladder verdicts than the ladder has schemes")
}
for (i in seq_len(nrow(design))) {
  locus <- design$locus[[i]]
  seen <- attempts$scheme[attempts$locus == locus]
  if (!identical(seen, ladder[seq_along(seen)])) {
    stop(locus, ": the ladder walk is not a prefix of ", paste(ladder, collapse = " "))
  }
  if (identical(design$status[[i]], "designed") &&
    !identical(tail(seen, 1L), design$scheme[[i]])) {
    stop(locus, ": the last verdict is not the recorded winning scheme")
  }
  if (identical(design$status[[i]], "failed") && length(seen) != length(ladder)) {
    stop(locus, ": failed without a verdict from every scheme")
  }
}

# the sanity probe names the gate an ARMS grid failed under a 1 s budget; a
# gate refusal must have paid no genome screen
if (!is.null(sanity_csv)) {
  sanity <- utils::read.csv(sanity_csv, stringsAsFactors = FALSE)
  gate_rows <- sanity$secs >= 0 & sanity$gate %in% c("length", "gc", "tm", "homopolymer")
  if (any(sanity$screens[gate_rows] != 0L)) {
    stop("a physical sanity gate refusal paid a genome screen")
  }
  utils::write.csv(
    sanity, file.path(root, "docs", "metrics", "t-fixture-stress-2026-12-10-sanity.csv"),
    row.names = FALSE
  )
}

attempt_n <- vapply(design$locus, function(l) sum(attempts$locus == l), integer(1))
locus_tbl <- data.frame(
  locus = design$locus,
  status = design$status,
  scheme = design$scheme,
  reason_code = design$reason_code,
  seconds = design$elapsed,
  screens = design$screens,
  attempts = attempt_n,
  stringsAsFactors = FALSE
)
attempt_tbl <- data.frame(
  locus = attempts$locus,
  scheme = attempts$scheme,
  cost = attempts$cost,
  ok = attempts$ok,
  stringsAsFactors = FALSE
)
utils::write.csv(
  locus_tbl, file.path(root, "docs", "metrics", "t-fixture-stress-2026-12-10.csv"),
  row.names = FALSE
)
utils::write.csv(
  attempt_tbl, file.path(root, "docs", "metrics", "t-fixture-stress-2026-12-10-attempts.csv"),
  row.names = FALSE
)
cat(sprintf(
  "collected %d loci, %d ladder verdicts, %.1f locus seconds, %d screens\n",
  nrow(locus_tbl), nrow(attempt_tbl), sum(locus_tbl$seconds), sum(locus_tbl$screens)
))
print(table(locus_tbl$status))
