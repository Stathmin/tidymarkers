#!/usr/bin/env Rscript
# Audit exact off-target hits (0 mismatches) of the three KASP primers chosen
# by assemble_kasp_assay() for every Omsk locus.
#
#   Rscript dev/offtarget-audit.R <genome.fa> <tsv-dir> <out-dir> <bowtie-base> [ids] [workers]
#
# Writes one <snp_id>.csv per locus plus all.csv in <out-dir>.  The hit scan is
# bowtie1 (`pattern_hits_batch`, 0 mismatches, both strands), the same engine and
# index the design uses, so the coordinates match the Kansas+NYC report.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L) {
  stop("usage: offtarget-audit.R <genome.fa> <tsv-dir> <out-dir> <bowtie-base> [ids] [workers]")
}
fa <- args[[1L]]
tsv_dir <- args[[2L]]
out_dir <- args[[3L]]
bowtie_base <- args[[4L]]
ids_arg <- if (length(args) >= 5L && nzchar(args[[5L]])) strsplit(args[[5L]], ",")[[1L]] else NULL
workers <- if (length(args) >= 6L) as.integer(args[[6L]]) else 6L

pkgload::load_all(".", quiet = TRUE)
options(tidymarkers.genome_cache = FALSE, tidymarkers.cores = 1L)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

chroms <- genome_chroms(marker_genome(fa))
idx <- stats::setNames(paste0(bowtie_base, "_", chroms), chroms)
class(idx) <- c("marker_bowtie_index_set", "character")
attr(idx, "chroms") <- chroms
g <- marker_genome(fa, bowtie_index = idx)

read_tsv <- function(f) utils::read.delim(f, sep = "\t", check.names = FALSE)
d <- rbind(
  read_tsv(file.path(tsv_dir, "spring.tsv")),
  read_tsv(file.path(tsv_dir, "winter.tsv"))
)
if (!is.null(ids_arg)) d <- d[d$snp_id %in% ids_arg, , drop = FALSE]

rc_of <- function(p) as.character(Biostrings::reverseComplement(Biostrings::DNAString(p)))

audit_one <- function(i) {
  row <- d[i, ]
  snp <- locus_row(tibble::tibble(
    chrom = row$chrom, pos = as.integer(row$pos), ref = row$ref, alt = row$alt
  ))
  a <- tryCatch(
    suppressWarnings(assemble_kasp_assay(
      g, snp,
      variants = tibble::tibble(
        chrom = row$chrom, pos = as.integer(row$pos), ref = row$ref, alt = row$alt
      )
    )),
    error = function(e) e
  )
  empty <- function(verdict, note = NA_character_) {
    data.frame(
      snp_id = row$snp_id, chrom = row$chrom, pos = as.integer(row$pos),
      ref = row$ref, alt = row$alt, verdict = verdict, note = note,
      primer = NA_character_, sequence = NA_character_, n_total = NA_integer_,
      n_target = NA_integer_, n_off = NA_integer_, coords = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  if (inherits(a, "error")) {
    return(empty("error", conditionMessage(a)))
  }
  if (is_kasp_doomed(a)) {
    return(empty("fail", a$reason))
  }
  verdict <- tryCatch(
    {
      chk <- marker_design_checks(a)
      st <- evaluation_row_status(chk)
      if (any(st == "fail")) "warn" else if (any(st == "unknown")) "unknown" else "pass"
    },
    error = function(e) "error"
  )
  note <- tryCatch(
    {
      chk <- marker_design_checks(a)
      st <- evaluation_row_status(chk)
      paste(chk$criterion[st == "fail"], collapse = "; ")
    },
    error = function(e) NA_character_
  )
  best <- a$assay[1L, ]
  primers <- c(AS_ref = best$as_ref, AS_alt = best$as_alt, COM = best$com)
  lo <- min(best$as_start, best$as_alt_start, best$com_start)
  hi <- max(best$as_end, best$as_alt_end, best$com_end)
  hits <- pattern_hits_batch(c(primers, vapply(primers, rc_of, character(1))), g, 0L)
  rows <- lapply(names(primers), function(nm) {
    p <- primers[[nm]]
    rcp <- rc_of(p)
    coords <- list()
    # hits[[p]] is a per-chromosome named list of IRanges
    for (ch in names(hits[[p]])) {
      r <- hits[[p]][[ch]]
      if (!is.null(r) && length(r)) {
        coords[[length(coords) + 1L]] <- data.frame(
          chrom = ch, start = IRanges::start(r), end = IRanges::end(r),
          strand = "+", stringsAsFactors = FALSE
        )
      }
      if (identical(rcp, p)) next
      rr <- hits[[rcp]][[ch]]
      if (!is.null(rr) && length(rr)) {
        coords[[length(coords) + 1L]] <- data.frame(
          chrom = ch, start = IRanges::start(rr), end = IRanges::end(rr),
          strand = "-", stringsAsFactors = FALSE
        )
      }
    }
    co <- if (length(coords)) {
      do.call(rbind, coords)
    } else {
      data.frame(
        chrom = character(), start = integer(), end = integer(), strand = character()
      )
    }
    on <- co$chrom == row$chrom & co$start >= lo & co$end <= hi
    data.frame(
      snp_id = row$snp_id, chrom = row$chrom, pos = as.integer(row$pos),
      ref = row$ref, alt = row$alt, verdict = verdict, note = note,
      primer = nm, sequence = p, n_total = nrow(co), n_target = sum(on),
      n_off = sum(!on),
      coords = if (nrow(co)) {
        paste(sprintf("%s:%d-%d:%s", co$chrom, co$start, co$end, co$strand), collapse = "|")
      } else {
        NA_character_
      },
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(out_dir, paste0(row$snp_id, ".csv")), row.names = FALSE)
  out
}

res <- parallel::mclapply(seq_len(nrow(d)), audit_one, mc.cores = workers, mc.preschedule = FALSE)
res <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
utils::write.csv(res, file.path(out_dir, "all.csv"), row.names = FALSE)
cat("rows:", nrow(res), "\n")
print(table(res$verdict[!duplicated(res$snp_id)]))
bad <- res[!is.na(res$n_total) & res$n_total > 1, ]
cat("primers with >1 exact hit:", nrow(bad), "\n")
print(unique(bad[, c("snp_id", "primer", "n_total", "n_off")]))
