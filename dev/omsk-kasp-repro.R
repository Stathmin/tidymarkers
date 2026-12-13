#!/usr/bin/env Rscript
# Re-run the Omsk 51-SNP cohort through the KASP designer.
#
#   Rscript dev/omsk-kasp-repro.R <genome.fa> <tsv-dir> [out.csv] [bowtie-base]
#
# Without `bowtie-base` each locus is designed on its own 301 bp window (the
# design-only comparison in docs/metrics/omsk-kasp-2026-12-01.md).  With it the
# genome is screened through a per-chromosome bowtie1 index set.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("usage: omsk-kasp-repro.R <genome.fa> <tsv-dir> [out.csv] [bowtie-base]")
}
fa <- args[[1L]]
tsv_dir <- args[[2L]]
out_csv <- if (length(args) >= 3L) args[[3L]] else "omsk-kasp.csv"
bowtie_base <- if (length(args) >= 4L) args[[4L]] else ""
ids_arg <- if (length(args) >= 5L) strsplit(args[[5L]], ",")[[1L]] else NULL

pkgload::load_all(".", quiet = TRUE)
options(tidymarkers.genome_cache = FALSE)
g <- if (nzchar(bowtie_base)) {
  chroms <- genome_chroms(marker_genome(fa))
  idx <- stats::setNames(paste0(bowtie_base, "_", chroms), chroms)
  class(idx) <- c("marker_bowtie_index_set", "character")
  attr(idx, "chroms") <- chroms
  marker_genome(fa, bowtie_index = idx)
} else {
  marker_genome(fa)
}

read_tsv <- function(f) utils::read.delim(f, sep = "\t", check.names = FALSE)
# one locus through the plan grammar: the marker''s own verdict and the reason
# the scheme gave when nothing was designed
kasp_verdict <- function(genome, target, flank = 150L) {
  solved <- suppressWarnings(marker_solve(
    marker_plan(genome) + marker_targets(target) + marker_context(variants = target) +
      marker_tech(schemes = "kasp"),
    flank = flank, progress = FALSE
  ))
  marker <- solved$report$marker[[1L]]
  if (is.null(marker)) {
    return(list(verdict = "fail", note = solved$attempts$cause[[1L]]))
  }
  list(
    verdict = evaluation_verdict(marker),
    note = marker$trap_note %||% NA_character_
  )
}
d <- rbind(
  read_tsv(file.path(tsv_dir, "spring.tsv")),
  read_tsv(file.path(tsv_dir, "winter.tsv"))
)
if (!is.null(ids_arg)) d <- d[d$snp_id %in% ids_arg, , drop = FALSE]

rows <- vector("list", nrow(d))
for (i in seq_len(nrow(d))) {
  row <- d[i, ]
  t0 <- proc.time()[["elapsed"]]
  if (nzchar(bowtie_base)) {
    target <- tibble::tibble(chrom = row$chrom, pos = as.integer(row$pos), ref = row$ref, alt = row$alt)
    ans <- tryCatch(
      kasp_verdict(g, target),
      error = function(e) NULL
    )
  } else {
    tm <- snp_template(g, row$chrom, as.integer(row$pos), 150L)
    mini <- Biostrings::DNAStringSet(stats::setNames(as.character(tm$seq), row$chrom))
    target <- tibble::tibble(chrom = row$chrom, pos = tm$snp_i, ref = row$ref, alt = row$alt)
    ans <- tryCatch(
      kasp_verdict(mini, target),
      error = function(e) NULL
    )
  }
  rows[[i]] <- data.frame(
    snp_id = row$snp_id,
    verdict = if (is.null(ans)) "error" else ans$verdict,
    note = if (is.null(ans)) "error" else ans$note,
    elapsed_s = round(proc.time()[["elapsed"]] - t0, 1),
    stringsAsFactors = FALSE
  )
  # a 51-locus genome screen takes hours; keep the finished rows on disk so a
  # killed run resumes from evidence instead of starting over
  res <- do.call(rbind, rows[seq_len(i)])
  utils::write.csv(res, out_csv, row.names = FALSE)
  cat(i, row$snp_id, res$verdict[[i]], "\n")
}

res <- do.call(rbind, rows)
utils::write.csv(res, out_csv, row.names = FALSE)
print(table(res$verdict))
print(res[res$verdict %in% c("fail", "error"), ], row.names = FALSE)
