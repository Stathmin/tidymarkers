#!/usr/bin/env Rscript
# =============================================================================
#  bench-kasp.R  --  design success and seed uniqueness on real soybean SNPs
# =============================================================================
#  The bench samples SNPs from the committed soybean windows, designs them with
#  the package's KASP ladder (default -> wide -> loose), and then scans every
#  designed primer against the same genome.  A SNP counts as a success only when
#  an assay is designed **and** every primer has exactly one seed hit: widening
#  Tm/GC is allowed, losing specificity is not.
#
#  Usage:
#    Rscript dev/bench-kasp.R [--n 100] [--seed 20261130]
#                             [--genome inst/extdata/locus-crate/soybean/soybean_windows.fa]
#                             [--out /tmp/opencode/bench-kasp]
# =============================================================================

pkgload::load_all(".", quiet = TRUE)

parse_args <- function(args) {
  out <- list(
    n = 100L, seed = 20261130L, target = 0.85,
    genome = "inst/extdata/locus-crate/soybean/soybean_windows.fa",
    out = file.path(tempdir(), "bench-kasp")
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    val <- if (i < length(args)) args[[i + 1L]] else NA_character_
    if (key == "--n") out$n <- as.integer(val)
    if (key == "--seed") out$seed <- as.integer(val)
    if (key == "--target") out$target <- as.numeric(val)
    if (key == "--genome") out$genome <- val
    if (key == "--out") out$out <- val
    i <- i + 2L
  }
  out
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(opts$out, recursive = TRUE, showWarnings = FALSE)

genome <- read_genome_fasta(opts$genome)
seqs <- as.character(genome)
lens <- BiocGenerics::width(genome)
set.seed(opts$seed)

# sample distinct loci, then a distinct position inside each
max_pos <- lens - 200L
available <- sum(max_pos - 199L)
if (opts$n > available) {
  stop("the genome cannot supply ", opts$n, " distinct SNPs")
}
rows <- vector("list", opts$n)
seen <- character()
i <- 0L
while (i < opts$n) {
  k <- sample(seq_along(genome), 1L)
  pos <- sample(200:max_pos[[k]], 1L)
  key <- paste(k, pos)
  if (key %in% seen) next
  seen <- c(seen, key)
  i <- i + 1L
  ref <- substr(seqs[[k]], pos, pos)
  alt <- setdiff(c("A", "C", "G", "T"), ref)[[1L + (i %% 3L)]]
  rows[[i]] <- tibble::tibble(
    label = sprintf("bench-%03d", i),
    chrom = names(genome)[[k]],
    pos = pos,
    ref = ref,
    alt = alt
  )
}
targets <- dplyr::bind_rows(rows)

profiles <- list(
  default = list(),
  wide = list(flank = 4000L, tm_range = c(50, 65), as_tm_target = 58, min_disc = 0.3),
  loose = list(
    flank = 4000L, tm_range = c(45, 68), as_tm_target = 55, min_disc = 0,
    com_gaps = 5:500, min_gc = 0.25, max_gc = 0.75
  )
)

design <- function(tbl, profile) {
  if (!nrow(tbl)) {
    return(NULL)
  }
  args <- c(
    list(
      genome,
      chemistries = c("snp", "lax", "multi", "duplex"),
      targets = tbl, created = "2026-01-01T00:00:00Z",
      dir = tempfile("bench-panel")
    ),
    profile
  )
  tryCatch(do.call(marker_design_panel, args), error = function(e) NULL)
}

remaining <- targets
chosen <- list()
for (name in names(profiles)) {
  panel <- design(remaining, profiles[[name]])
  if (is.null(panel)) next
  ok <- panel$targets$ok
  if (any(ok)) {
    part <- panel$targets[ok, , drop = FALSE]
    part$profile <- name
    chosen[[name]] <- part
    remaining <- remaining[!remaining$label %in% part$target, , drop = FALSE]
  }
}
designed <- dplyr::bind_rows(chosen)

result <- targets
result$profile <- NA_character_
result$scheme <- NA_character_
result$discrimination <- NA_real_
result$band <- NA_character_
result$primers <- NA_integer_
result$max_hits <- NA_integer_
result$specific <- FALSE
result$status <- "not designed"

if (nrow(designed)) {
  for (j in seq_len(nrow(designed))) {
    a <- designed$assay[[j]]
    primers <- marker_primers(a)
    scan <- specificity_of(stats::setNames(primers, paste0(designed$target[[j]], "|", names(primers))), genome)
    hits <- tapply(scan$hits, sub("\\|.*$", "", scan$primer), max)
    disc <- tidymarkers:::locus_discrimination(a)
    result$profile[result$label == designed$target[[j]]] <- designed$profile[[j]]
    result$scheme[result$label == designed$target[[j]]] <- designed$scheme[[j]]
    result$discrimination[result$label == designed$target[[j]]] <- disc$value
    result$band[result$label == designed$target[[j]]] <- disc$band
    result$primers[result$label == designed$target[[j]]] <- length(primers)
    result$max_hits[result$label == designed$target[[j]]] <- as.integer(hits[[designed$target[[j]]]])
    idx <- which(result$label == designed$target[[j]])
    result$specific[idx] <- result$max_hits[idx] == 1L & !is.na(result$max_hits[idx])
    result$status[idx] <- if (result$specific[idx]) "pass" else "specificity fail"
  }
}

readr::write_tsv(result, file.path(opts$out, "snps.tsv"), na = "")
designed_n <- sum(result$status != "not designed")
success_n <- sum(result$status == "pass")
summary <- tibble::tibble(
  n = nrow(result),
  designed = designed_n,
  design_rate = designed_n / nrow(result),
  specific = success_n,
  success_rate = success_n / nrow(result),
  target = opts$target,
  target_met = success_n / nrow(result) >= opts$target
)
readr::write_tsv(summary, file.path(opts$out, "summary.tsv"), na = "")
jsonlite::write_json(
  list(
    schema = "tidymarkers/kasp-bench@1",
    genome = normalizePath(opts$genome),
    genome_sha256 = tidymarkers:::hash_file(opts$genome),
    seed = opts$seed,
    n = nrow(result),
    designed = designed_n,
    success = success_n,
    success_rate = success_n / nrow(result),
    target = opts$target,
    target_met = success_n / nrow(result) >= opts$target,
    by_profile = as.list(table(result$profile, useNA = "no")),
    by_status = as.list(table(result$status))
  ),
  file.path(opts$out, "bench.json"),
  auto_unbox = TRUE, pretty = TRUE
)

print(summary)
cat("\nsnps:", file.path(opts$out, "snps.tsv"), "\n")
