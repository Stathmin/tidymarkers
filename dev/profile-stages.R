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

stages <- c(
  "target expansion" = "region_variants|region_targets|expand_region|plan_targets|normalise_region|targets_from",
  "plan gates" = "marker_gates_run|marker_gate_status|marker_gate_answer|marker_gate_scheme",
  "primer metrics" = "primer_record|primer_thermo|dimer_thermo|has_palindrome|oligo_tm|oligo_dg|tm_|gc_content",
  "screen build" = "system_seed_primers|system_marker_pairs|screen_gate_candidate|unique",
  "BLAST process" = "system2|pipe|blastn|run_blast|blast_db|makeblastdb",
  "BLAST parse" = "screen_blast_hits|screen_blast_query|parse_blast|read_blast|pattern_hits",
  "product assembly" = "assemble|product|amplicon|in_silico|pcr_|digest",
  "ranking / selection" = "rank|select|best|tier|pick|leader|survivor",
  "checks / trap verdict" = "marker_design_checks|evaluation|marker_apply_traps|trap_|layer_screen|apply_layer_screen|marker_ok"
)

bucket <- rep("other", length(inner))
for (stage in names(stages)) {
  hit <- grepl(stages[[stage]], inner)
  bucket[bucket == "other" & hit] <- stage
}
tab <- table(factor(bucket, levels = c(names(stages), "other")))
total <- sum(tab)
out <- data.frame(
  stage = names(tab),
  seconds = as.numeric(tab) * interval,
  share = as.numeric(tab) / total,
  stringsAsFactors = FALSE
)

sys <- readRDS(rds)
screen <- sys$screen %||% list()
marker <- sys$markers[[1L]]
counts <- list(
  candidates_in = nrow(marker$as_candidates %||% data.frame()),
  candidates_out = length(sys$markers),
  blast_calls = screen$blast_calls %||% NA_integer_,
  duplicates = screen$duplicates %||% NA_integer_,
  cache_hits = attr(sys$cache, "hits") %||% 0L
)
out$candidates_in <- NA_integer_
out$candidates_out <- NA_integer_
out$blast_calls <- NA_integer_
out$duplicates <- NA_integer_
out$cache_hits <- NA_integer_
set <- function(stage, name, value) {
  out[[name]][out$stage == stage] <<- as.integer(value)
}
set("target expansion", "candidates_in", nrow(sys$system))
set("target expansion", "candidates_out", length(sys$markers))
set("plan gates", "candidates_out", length(sys$markers))
set("primer metrics", "candidates_in", counts$candidates_in)
set("primer metrics", "cache_hits", counts$cache_hits)
set("screen build", "candidates_in", sum(vapply(
  sys$markers, function(m) length(marker_primers(m)), integer(1)
)))
set("screen build", "candidates_out", screen$unique_primers %||% NA_integer_)
set("screen build", "duplicates", counts$duplicates)
set("BLAST process", "blast_calls", counts$blast_calls)
set("BLAST parse", "blast_calls", counts$blast_calls)
set("product assembly", "candidates_out", nrow(marker$products %||% data.frame()))
set("checks / trap verdict", "candidates_out", nrow(marker$evaluation %||% data.frame()))

utils::write.csv(out, file.path(dir, "stages.csv"), row.names = FALSE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(out, file.path(OUT_DIR, "profile-stages.csv"), row.names = FALSE)
cat("wrote", file.path(dir, "stages.csv"), "\n")
print(out, row.names = FALSE)
