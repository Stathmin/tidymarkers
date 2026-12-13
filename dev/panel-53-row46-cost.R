#!/usr/bin/env Rscript
# F-PANEL53-2-1 proof: row 46 of the shipped GKASP panel walks one genome-wide
# in-silico PCR per candidate of its outer x fwd x rev grid, so the run is
# finite and ends `failed`. Bound the proof without a 3.5 h re-run:
#
#   Rscript dev/panel-53-row46-cost.R [row]
#
# Part 1 runs the real `design_arms_marker_engine()` on the locus, with only the
# 946 MB screen replaced by a constant FALSE. The grid, the ladder and the walk
# are the real ones, so the count printed is the number of genome screens the
# real run performs; the terminal message must be the recorded `failed` one.
# Part 2 measures the real screen once per distinct outer pair of the locus;
# every candidate reuses one of those pairs (8 fwd x 8 rev), so the predicted
# full-run cost is 64 x (sum of the six screens).
#
# Recorded result: docs/metrics/f-panel53-2-1-2026-12-10.md.

pkgload::load_all(".", quiet = TRUE)
source("dev/panel-genome.R")

args <- commandArgs(trailingOnly = TRUE)
row <- if (length(args)) as.integer(args[[1L]]) else 46L

loci <- panel_candidates()$candidates
snp <- loci[row, c("chrom", "pos", "ref", "alt"), drop = FALSE]
genome <- panel_genome()

# --- Part 1: the real design path, screen stubbed to FALSE --------------------
count <- new.env(parent = emptyenv())
count$n <- 0L
stub_env <- new.env(parent = environment(design_arms_marker_engine))
stub_env$pair_screen_ok <- function(genome, primer_f, primer_r, family = "kasp", target = NULL) {
  count$n <- count$n + 1L
  FALSE
}
design_stub <- design_arms_marker_engine
environment(design_stub) <- stub_env

msg <- character(0)
t0 <- proc.time()[["elapsed"]]
res <- withCallingHandlers(
  design_stub(genome, snp, flank = 300),
  message = function(m) {
    msg <<- c(msg, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
walk <- proc.time()[["elapsed"]] - t0

cat(sprintf("row %d %s %s:%d %s>%s\n", row, loci$locus[row], snp$chrom, snp$pos, snp$ref, snp$alt))
cat(sprintf("design_returned_null=%s screens=%d walk_seconds=%.1f\n", is.null(res), count$n, walk))
cat(sprintf("terminal_message=%s\n", paste(trimws(msg), collapse = " | ")))

# --- the grid the walk covers -------------------------------------------------
limits <- arms_limits()
tmpl <- snp_template(genome, snp$chrom, snp$pos, 300L)
outer <- arms_outer_pairs(tmpl$seq, tmpl$snp_i, limits)
inner <- design_as_primers(
  tmpl$seq, tmpl$snp_i, as.character(snp$ref), as.character(snp$alt),
  strands = c("+", "-"), gc_range = c(0.35, 0.70), tm_range = KASP_LIMITS$as_tm
)
top <- function(st) {
  utils::head(dplyr::arrange(dplyr::filter(inner, .data$strand == st), dplyr::desc(.data$discrimination)), 8L)
}
fwd <- top("+")
rev <- top("-")
cat(sprintf(
  "template_bp=%d outer=%d inner=%d top_fwd=%d top_rev=%d grid=%d\n",
  length(tmpl$seq), nrow(outer), nrow(inner), nrow(fwd), nrow(rev),
  nrow(outer) * nrow(fwd) * nrow(rev)
))

# --- Part 2: measured cost of the real screen, one per outer pair -------------
screen <- function(k, label) {
  t0 <- proc.time()[["elapsed"]]
  ok <- pair_screen_ok(genome, outer$forward[[k]], outer$reverse[[k]], family = "arms")
  dt <- proc.time()[["elapsed"]] - t0
  cat(sprintf("screen %d %s %s %.2f s\n", k, label, format(ok), dt))
  dt
}
secs <- vapply(seq_len(nrow(outer)), function(k) screen(k, "outer"), numeric(1))
rep1 <- screen(1L, "outer-repeat")
mult <- nrow(fwd) * nrow(rev)
cat(sprintf(
  "outer_screens_sum=%.2f mean=%.2f repeat=%.2f per_outer_multiplicity=%d predicted_total=%.1f s\n",
  sum(secs), mean(secs), rep1, mult, mult * sum(secs)
))
cat(sprintf("recorded_total=12828.5 s ratio=%.3f\n", mult * sum(secs) / 12828.5))
