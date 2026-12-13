#!/usr/bin/env Rscript
# =============================================================================
#  profile-stages.R  --  split an Rprof run into the design sub-stages
# =============================================================================
#  The coarse recorder times `design_system` as one stage, which hides where
#  the time goes.  This script reads the same raw 10 ms stacks and assigns each
#  sample's innermost frame to a named design sub-stage, then rewrites
#  stages.csv with seconds, share and the counts the run recorded.  It changes
#  no design behaviour: the stack already exists, this only labels it.
#
#  Run:  Rscript dev/profile-stages.R <profile-dir> <rht-system.rds>
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("usage: profile-stages.R <profile-dir> <rht-system.rds>")
}
dir <- args[[1L]]
rds <- args[[2L]]
OUT_DIR <- file.path("dev", "out")
`%||%` <- function(x, y) if (is.null(x)) y else x
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))

lines <- readLines(file.path(dir, "rprof.out"), warn = FALSE)
interval <- 0.01
if (length(lines) && grepl("^sample.interval=[0-9.]", lines[[1L]])) {
  interval <- as.numeric(sub("^sample.interval=", "", lines[[1L]])) / 1e6
  lines <- lines[-1L]
}
lines <- lines[nzchar(trimws(lines))]
inner <- vapply(strsplit(trimws(lines), "[[:space:]]+"), function(s) {
  gsub('^"|"$', "", s[[1L]])
}, character(1))

# Anchors are matched against the whole stack, innermost first: the sample's
# own frame is often generic (`doTryCatch`, `.Call2`, `ls`), while the frame
# that says which stage it serves is the nearest labelled ancestor.
stages <- list(
  "target expansion" = c("region_targets", "region_variants", "plan_targets", "target_rows"),
  "plan gates" = c("marker_gates_run", "marker_gate_status", "marker_gate_answer"),
  "primer metrics" = c(
    "primer_record", "primer_thermo", "dimer_thermo", "has_palindrome",
    "oligo_dg", "oligo_tm", "design_common_primers", "assemble_kasp_assay"
  ),
  "screen build" = c(
    "system_seed_primers", "system_marker_pairs", "screen_gate_candidate", "screen_engine"
  ),
  "BLAST process" = c("screen_blast_query", "system2", "pipe", "makeblastdb"),
  "BLAST parse" = c(
    "screen_blast_hits", "primer_hit_table_from_hits", "pattern_hits_batch",
    "exact_pattern_hits"
  ),
  "product assembly" = c(
    "pcr_products_from_hits", "finish_pcr_products", "pcr_products", "in_silico_pcr"
  ),
  "ranking / selection" = c("pair_for", "rank", "select", "tier", "leader", "kasp_design_impl"),
  "checks / trap verdict" = c(
    "marker_design_checks", "evaluation", "marker_apply_traps",
    "apply_layer_screen", "marker_ok"
  )
)
labels <- names(stages)
stack_stage <- function(frames) {
  # frames is innermost first; the first labelled ancestor wins
  for (f in frames) {
    for (stage in labels) {
      if (f %in% stages[[stage]]) {
        return(stage)
      }
    }
  }
  "other"
}
bucket <- vapply(strsplit(trimws(lines), "[[:space:]]+"), function(s) {
  stack_stage(gsub('^"|"$', "", s))
}, character(1))
tab <- table(factor(bucket, levels = c(labels, "other")))
total <- sum(tab)
out <- data.frame(
  stage = names(tab),
  seconds = as.numeric(tab) * interval,
  share = as.numeric(tab) / total,
  stringsAsFactors = FALSE
)

sys <- readRDS(rds)
screen <- sys$screen %||% list()
marker <- sys$markers[[1L]] %||% list()
counts <- list(
  candidates_in = nrow(marker$as_candidates %||% data.frame()),
  candidates_out = length(sys$markers),
  blast_calls = screen$blast_calls %||% NA_integer_,
  duplicates = screen$duplicates %||% NA_integer_,
  cache_hits = attr(sys$cache, "hits") %||% 0L
)
out$candidates_in <- NA_integer_
out$candidates_out <- NA_integer_
out$dropped <- NA_integer_
out$blast_calls <- NA_integer_
out$duplicates <- NA_integer_
out$cache_hits <- NA_integer_
set <- function(stage, name, value) {
  i <- which(out$stage == stage)
  if (!length(i)) {
    return(invisible(NULL))
  }
  out[[name]][i] <<- as.integer(value %||% NA_integer_)
}
set("target expansion", "candidates_in", nrow(sys$system))
set("target expansion", "candidates_out", length(sys$markers))
set("plan gates", "candidates_in", nrow(sys$system))
set("plan gates", "candidates_out", length(sys$markers))
set("primer metrics", "candidates_in", counts$candidates_in)
set("primer metrics", "candidates_out", length(sys$markers))
set("primer metrics", "cache_hits", counts$cache_hits)
set("screen build", "candidates_in", sum(vapply(
  sys$markers, function(m) length(marker_primers(m)), integer(1)
)))
set("screen build", "candidates_out", screen$unique_primers %||% NA_integer_)
set("screen build", "duplicates", counts$duplicates)
set("BLAST process", "candidates_in", screen$unique_primers %||% NA_integer_)
set("BLAST process", "blast_calls", counts$blast_calls)
set("BLAST parse", "candidates_in", screen$unique_primers %||% NA_integer_)
set("BLAST parse", "candidates_out", sum(vapply(
  sys$markers, function(m) sum(m$specificity$hits %||% 0L), integer(1)
)))
set("BLAST parse", "blast_calls", counts$blast_calls)
set("product assembly", "candidates_in", sum(vapply(
  sys$markers, function(m) length(system_marker_pairs(m)), integer(1)
)))
set("product assembly", "candidates_out", sum(vapply(
  sys$markers, function(m) length(m$products %||% list()), integer(1)
)))
set("ranking / selection", "candidates_in", counts$candidates_in)
set("ranking / selection", "candidates_out", length(sys$markers))
set("checks / trap verdict", "candidates_in", sum(vapply(
  sys$markers, function(m) nrow(m$evaluation %||% data.frame()), integer(1)
)))
set("checks / trap verdict", "candidates_out", sum(vapply(
  sys$markers, function(m) !any(m$evaluation$pass %in% FALSE), logical(1)
)))
out$dropped <- pmax(0L, out$candidates_in - out$candidates_out)

utils::write.csv(out, file.path(dir, "stages.csv"), row.names = FALSE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(out, file.path(OUT_DIR, "profile-stages.csv"), row.names = FALSE)
cat("wrote", file.path(dir, "stages.csv"), "\n")
print(out, row.names = FALSE)
