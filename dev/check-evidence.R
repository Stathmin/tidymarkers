#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-evidence.R  --  every ledger test row is classified and finished
# =============================================================================
#  `inst/extdata/science_ledger.csv` says which paper a test consumes.  A row
#  whose test only asserts arithmetic inside the extracted table tests the
#  paper, not the package; this gate makes the decision explicit and keeps
#  `dev/evidence-buckets.csv` honest.
#
#  Fails when: a ledger `test` row is missed or duplicated; a vocabulary value
#  is unknown; the action disagrees with the bucket; `convert` has no target;
#  `done` has no evidence; a deletion is not in the claims audit; a bucket-3
#  parameter has no `parameter_sources.csv` row; a bucket-4 case is not in the
#  case archive; a target file or its `#anchor` does not exist.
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

    if (any(b$action != ifelse(b$bucket == 1L, "delete", "convert"))) {
      bad <- b$action != ifelse(b$bucket == 1L, "delete", "convert")
      note("bucket/action disagree: ", paste(key[bad], collapse = "; "))
    }

    dir.create("docs/metrics", showWarnings = FALSE, recursive = TRUE)
    audit <- Sys.glob(file.path("docs/metrics", "claims-audit-*.md"))
    audit_text <- if (length(audit)) paste(unlist(lapply(audit, readLines, warn = FALSE)), collapse = "\n") else ""
    params_path <- "inst/extdata/parameter_sources.csv"
    params <- if (file.exists(params_path)) {
      utils::read.csv(params_path, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      NULL
    }
    cases_path <- "inst/extdata/case_archive.csv"
    cases <- if (file.exists(cases_path)) {
      utils::read.csv(cases_path, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      NULL
    }

    for (i in seq_len(nrow(b))) {
      tgt <- b$target[[i]]
      if (b$action[[i]] == "convert" && (is.na(tgt) || !nzchar(tgt))) {
        note("convert without target: ", key[[i]])
      }
      if (b$status[[i]] == "done" && (is.na(b$evidence[[i]]) || !nzchar(b$evidence[[i]]))) {
        note("done without evidence: ", key[[i]])
      }
      if (b$action[[i]] == "delete" && b$status[[i]] == "done") {
        ex <- trimws(strsplit(b$extract[[i]], ",", fixed = TRUE)[[1L]])
        for (e in ex) {
          if (!grepl(e, audit_text, fixed = TRUE)) {
            note("deleted row has no claims-audit entry: ", key[[i]], " (", e, ")")
          }
        }
      }
      if (b$action[[i]] != "convert" || is.na(tgt) || !nzchar(tgt) || startsWith(tgt, "planned:")) {
        next
      }
      parts <- strsplit(tgt, "#", fixed = TRUE)[[1L]]
      file <- parts[[1L]]
      anchor <- if (length(parts) > 1L) parts[[2L]] else NA_character_
      if (!file.exists(file)) {
        note("target does not exist: ", file, " (", key[[i]], ")")
        next
      }
      if (b$bucket[[i]] == 3L) {
        if (!identical(file, params_path)) {
          note("bucket-3 target is not parameter_sources.csv: ", key[[i]])
        } else if (is.null(params) || !anchor %in% params$parameter) {
          note("bucket-3 parameter missing from parameter_sources.csv: ", anchor)
        } else {
          row <- params[params$parameter == anchor, , drop = FALSE]
          if (any(is.na(row$value) | !nzchar(as.character(row$value)))) {
            note("bucket-3 parameter has no value: ", anchor)
          }
          if (any(is.na(row$source_key) | !nzchar(row$source_key))) {
            note("bucket-3 parameter has no source_key: ", anchor)
          }
        }
      } else if (b$bucket[[i]] == 4L) {
        if (is.null(cases) || !anchor %in% cases$case_id) {
          note("bucket-4 case missing from case_archive.csv: ", anchor, " (", key[[i]], ")")
        } else {
          row <- cases[cases$case_id == anchor, , drop = FALSE]
          if (!row$status[[1L]] %in% c("complete", "partial")) {
            note("bucket-4 case has no status: ", anchor)
          }
          if (row$status[[1L]] == "partial" && (is.na(row$missing[[1L]]) || !nzchar(row$missing[[1L]]))) {
            note("partial case names no missing field: ", anchor)
          }
        }
      } else {
        text <- paste(readLines(file, warn = FALSE), collapse = "\n")
        if (!grepl(anchor, text, fixed = TRUE)) {
          note("target anchor not found in ", file, ": ", anchor)
        }
      }
    }
  }
}

if (length(fail)) {
  cat("evidence gate failed:\n")
  cat(paste0("  - ", fail, collapse = "\n"), "\n")
  quit(status = 1, save = "no")
}
cat(sprintf(
  "ok: %d ledger test rows classified, %d done (%s)\n",
  nrow(tests), sum(b$status == "done"),
  paste(sprintf("bucket %d: %d", 1:5, as.integer(table(factor(b$bucket, levels = 1:5)))), collapse = ", ")
))
