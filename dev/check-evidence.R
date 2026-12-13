#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-evidence.R  --  every ledger test row is classified and finished
# =============================================================================
#  `inst/extdata/science_ledger.csv` says which paper a test consumes.  A row
#  whose test only asserts arithmetic inside the extracted table tests the
#  paper, not the package; this gate makes the decision explicit and keeps
#  `dev/evidence-buckets.csv` honest.
#
#  Fails when: a ledger `test` row is missing from the buckets file or appears
#  twice; a vocabulary value is unknown; `convert` has no target; `done` has no
#  evidence; `delete` has no matching row in the claims audit; a bucket-3 row
#  names no parameter source; a file target does not exist.
#
#  Run:  Rscript dev/check-evidence.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else normalizePath(getwd())
})
setwd(root)

fail <- character()
note <- function(...) fail <<- c(fail, paste0(...))

ledger <- utils::read.csv("inst/extdata/science_ledger.csv", stringsAsFactors = FALSE)
tests <- ledger[ledger$use == "test", , drop = FALSE]
buckets_path <- "dev/evidence-buckets.csv"
if (!file.exists(buckets_path)) {
  note("missing dev/evidence-buckets.csv")
} else {
  b <- utils::read.csv(buckets_path, stringsAsFactors = FALSE)
  need <- c("source_key", "extract", "test_file", "bucket", "action", "target", "status", "evidence")
  miss <- setdiff(need, names(b))
  if (length(miss)) note("buckets file lacks column(s): ", paste(miss, collapse = ", "))
  if (!length(miss)) {
    if (any(!b$bucket %in% 1:5)) note("bucket outside 1-5: ", paste(unique(b$bucket[!b$bucket %in% 1:5]), collapse = ","))
    if (any(!b$action %in% c("convert", "delete"))) note("action outside convert|delete")
    if (any(!b$status %in% c("todo", "done"))) note("status outside todo|done")
    key <- paste(b$source_key, b$extract, b$test_file, sep = "|")
    led <- paste(tests$source_key, tests$extract, tests$test_file, sep = "|")
    for (k in setdiff(led, key)) note("ledger test row missing from buckets: ", k)
    for (k in unique(key[duplicated(key)])) note("duplicate buckets row: ", k)
    for (i in seq_len(nrow(b))) {
      if (b$action[[i]] == "convert" && (is.na(b$target[[i]]) || !nzchar(b$target[[i]]))) {
        note("convert without target: ", key[[i]])
      }
      if (b$status[[i]] == "done" && (is.na(b$evidence[[i]]) || !nzchar(b$evidence[[i]]))) {
        note("done without evidence: ", key[[i]])
      }
      if (b$action[[i]] == "delete" && b$status[[i]] == "done") {
        audit <- Sys.glob(file.path("docs/metrics", "claims-audit-*.md"))
        hit <- any(vapply(audit, function(f) any(grepl(b$extract[[i]], readLines(f, warn = FALSE), fixed = TRUE)), logical(1)))
        if (!hit) note("deleted row has no claims-audit entry: ", key[[i]])
      }
      tgt <- b$target[[i]]
      if (!is.na(tgt) && nzchar(tgt) && !startsWith(tgt, "planned:")) {
        if (grepl("^[A-Z][A-Z0-9_]+$", tgt)) {
          ps <- "inst/extdata/parameter_sources.csv"
          if (!file.exists(ps)) note("bucket-3 parameter with no parameter_sources.csv: ", tgt)
        } else if (!file.exists(tgt)) {
          note("target does not exist: ", tgt)
        }
      }
    }
  }
}

if (length(fail)) {
  cat("evidence gate failed:\n"); cat(paste0("  - ", fail, collapse = "\n"), "\n")
  quit(status = 1, save = "no")
}
cat(sprintf("ok: %d ledger test rows classified, %d done\n", nrow(tests), sum(b$status == "done")))
