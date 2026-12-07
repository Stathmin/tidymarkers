#!/usr/bin/env Rscript
# R2-T.14: the two panel sets left open by R2-T.13 get an HRM assay.
#
# R2-T.13 closed the CAPS-shaped residue and named the remains: both leftover
# loci fail the KASP screen on a 6-mer inside the *fixed* CAPS primer scaffold,
# so another enzyme or a deeper candidate list does not help.  HRM has no
# allele-specific primer at all - it reads the melt curve of a short amplicon -
# so the palindromic AS arm that blocks KASP/CAPS is not part of the assay.
#
# The gates are the panel's own, plus HRM's own resolvability record:
#   * primer_set_compatibility() passes (the screen the packer uses),
#   * exactly one in-silico product, at most one hit per primer,
#   * hrm_resolvability(ref, alt)$status == "resolvable" (the class mean dTm
#     clears HRM_DTM_RESOLVABLE; a C/T or A/G transition does).
# No threshold moves; the HRM amplicon window is KASP_LIMITS$amplicon, HRM's
# hard gate.
#
#   Rscript dev/panel-hrm-fallback.R [out.csv]
#
# Same coordinate rule as R2-T.13: design on the cached 4 kb per-accession
# windows fetched by dev/validation-panel-2026-12-01.R, not on the a2 FASTA,
# and keep the panel's check that the window base equals REF.

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "docs/metrics/panel-hrm-2026-12-07/panel-hrm-fallback.csv"
}
cache <- "/root/development/.tmp-epic/validation-panel-windows"
leftover <- c("all:PC2@intercept:L01", "all:PC4@intercept:L01")

panel <- utils::read.csv(
  "docs/metrics/validation-panel-2026-12-01/loci.csv",
  stringsAsFactors = FALSE
)
rows <- panel[panel$locus %in% leftover, , drop = FALSE]
if (nrow(rows) != length(leftover)) {
  stop("leftover locus missing from the panel", call. = FALSE)
}

# index_snp is <accession>_<bp>_REF_ALT; the accession itself may contain "_".
parse_snp <- function(index_snp) {
  parts <- strsplit(index_snp, "_", fixed = TRUE)[[1L]]
  n <- length(parts)
  if (n < 4L) stop("bad index_snp: ", index_snp, call. = FALSE)
  list(
    accession = paste(parts[seq_len(n - 3L)], collapse = "_"),
    bp = as.integer(parts[[n - 2L]]),
    ref = toupper(parts[[n - 1L]]),
    alt = toupper(parts[[n]])
  )
}

# Same 4 kb window the panel designed on; recompute from NCBI if not cached.
window_for <- function(s, flank = 2000L) {
  path <- file.path(cache, paste0(s$accession, "_", s$bp, "_", flank, ".fa"))
  start <- max(1L, s$bp - flank)
  if (!file.exists(path)) {
    url <- sprintf(
      paste0(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?",
        "db=nuccore&id=%s&seq_start=%d&seq_stop=%d&rettype=fasta&retmode=text"
      ),
      s$accession, start, s$bp + flank
    )
    txt <- readLines(url, warn = FALSE)
    if (length(txt) < 2L) stop("NCBI returned no sequence for ", s$accession)
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    writeLines(paste(txt[-1L], collapse = ""), path)
  }
  seq <- toupper(paste(readLines(path, warn = FALSE), collapse = ""))
  list(seq = seq, pos = s$bp - start + 1L)
}

one <- function(i) {
  r <- rows[i, ]
  s <- parse_snp(r$index_snp)
  w <- window_for(s)
  seen <- substr(w$seq, w$pos, w$pos)
  if (!identical(seen, s$ref)) {
    stop(
      "window base at ", r$index_snp, " is ", seen, ", not REF ", s$ref,
      call. = FALSE
    )
  }
  genome <- Biostrings::DNAStringSet(stats::setNames(w$seq, r$locus))
  snp <- list(chrom = r$locus, pos = w$pos, ref = s$ref, alt = s$alt)
  inform <- NULL
  m <- withCallingHandlers(
    tryCatch(
      suppressWarnings(marker_design_at(genome, snp, scheme = "hrm", flank = 300L)),
      error = function(e) e
    ),
    message = function(msg) {
      inform <<- conditionMessage(msg)
      invokeRestart("muffleMessage")
    }
  )
  resolvability <- hrm_resolvability(s$ref, s$alt)
  bimo <- resolvability$bimorphism
  hrm_status <- resolvability$status
  dtm_mean <- resolvability$dtm_mean
  if (inherits(m, "error") || is.null(m) || !inherits(m, "marker") ||
    inherits(m, "marker_doomed")) {
    return(tibble::tibble(
      locus = r$locus, chr = r$chr, bp = r$bp, snp_ref = s$ref,
      genome_base = seen, base_matches = identical(seen, s$ref),
      bimorphism = bimo,
      resolvability = hrm_status,
      dtm_mean_c = dtm_mean,
      forward = NA_character_, reverse = NA_character_, amplicon_bp = NA_integer_,
      products = NA_integer_, off_hits = NA_integer_,
      self_pass = NA, relaxed = NA_character_, designed = FALSE,
      reason = if (inherits(m, "error")) {
        conditionMessage(m)
      } else if (!is.null(inform) && nzchar(inform)) {
        inform
      } else {
        "no HRM marker"
      }
    ))
  }
  f <- m$primers$forward[[1L]]
  rr <- m$primers$reverse[[1L]]
  products <- tryCatch(
    nrow(in_silico_pcr(f, rr, genome, max_mismatch = 0L)),
    error = function(e) NA_integer_
  )
  hits <- tryCatch(primer_hits(c(f, rr), genome), error = function(e) NULL)
  off_hits <- if (is.null(hits) || !nrow(hits)) 0L else max(table(hits$primer))
  screen <- primer_set_compatibility(stats::setNames(c(f, rr), c("fwd", "rev")))
  self_pass <- all(screen$pass)
  resolvable <- identical(hrm_status, "resolvable")
  designed <- isTRUE(self_pass && !is.na(products) && products == 1L &&
    !is.na(off_hits) && off_hits <= 1L && resolvable)
  bad <- screen[!screen$pass, , drop = FALSE]
  reason <- if (designed) {
    NA_character_
  } else if (nrow(bad)) {
    paste0(
      "pair exists but the screen rejects it: ",
      paste(sprintf("%s-%s %s run %d", bad$a, bad$b, bad$kind, bad$run),
        collapse = "; "
      )
    )
  } else if (!resolvable) {
    paste0("bimorphism is ", hrm_status, " for HRM")
  } else {
    "in-silico PCR is not one product or a primer has an off-target hit"
  }
  tibble::tibble(
    locus = r$locus, chr = r$chr, bp = r$bp, snp_ref = s$ref,
    genome_base = seen, base_matches = identical(seen, s$ref),
    bimorphism = bimo,
    resolvability = hrm_status,
    dtm_mean_c = dtm_mean,
    forward = f, reverse = rr,
    amplicon_bp = if (length(m$primers$product)) m$primers$product[[1L]] else NA_integer_,
    products = products, off_hits = off_hits,
    self_pass = self_pass, relaxed = paste(m$selection$relaxed, collapse = ";"),
    designed = designed, reason = reason
  )
}

res <- dplyr::bind_rows(lapply(seq_len(nrow(rows)), one))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(res, out, row.names = FALSE)

print(as.data.frame(res[, c(
  "locus", "bimorphism", "resolvability", "dtm_mean_c", "forward", "reverse",
  "amplicon_bp", "products", "off_hits", "self_pass", "designed"
)]), right = FALSE)
print(as.data.frame(res[, c("locus", "relaxed", "reason")]), right = FALSE)
cat("\nHRM designed and screen-clean: ", sum(res$designed), " / ",
  nrow(res), "\n",
  sep = ""
)
cat("wrote ", out, "\n", sep = "")
