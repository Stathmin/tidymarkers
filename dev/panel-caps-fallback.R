#!/usr/bin/env Rscript
# R2-T.13: the four panel sets the KASP screen cannot clean get a CAPS/dCAPS
# assay instead.
#
# R2-T.12 left 4 of the 59 unique panel sets failing their own primer screen
# (self-run 6 in the shared part of the allelic AS, AS+COM both 6, and one set
# no profile designs).  The named next lever is a different assay class, not
# another base substitution.  CAPS/dCAPS needs only a flanking pair plus an
# enzyme, so the allele-specific self-complementarity that blocks KASP is not
# in the assay at all.
#
# The gates are the panel's own: the pair must pass primer_set_compatibility()
# (the same screen the packer uses), and the assay must give exactly one
# in-silico product with at most one hit per primer.  No threshold moves.
#
#   Rscript dev/panel-caps-fallback.R [out.csv]
#
# Coordinates matter: the panel is on the per-accession NCBI windows fetched by
# dev/validation-panel-2026-12-01.R (a4 for the NC_0382xx rows, a2 for the
# NC_016xxx row), NOT on the a2 whole-genome FASTA.  The a2 FASTA gives a base
# that is not the index REF at 3 of the 4 loci, so designing from it would
# target the wrong allele.  This script reuses the cached 4 kb windows and
# keeps the panel's own check that the window base equals REF.
#
# A CAPS assay is its own tube (a post-PCR digest cannot share a KASP tube), so
# this measures panel coverage, not reaction count.  The off-target check here
# is the local window only; the panel's genome-wide a2 scan covers the KASP
# pairs, not these.

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "docs/metrics/panel-caps-2026-12-07/panel-caps-fallback.csv"
}
cache <- "/root/development/.tmp-epic/validation-panel-windows"
leftover <- c(
  "all:PC2@intercept:L01", "all:PC4@intercept:L01",
  "all:PC9@ilr2:L01", "all:PC2@slope:L01"
)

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

# The designer shortlists 6 candidates per site kind (n_max).  When that shortlist
# yields no marker, say whether a deeper shortlist would have found a pair and
# why it still fails, so "no site" is not reported for a locus that has one.
deep_reason <- function(genome, snp, flank = 800L, n_max = 40L) {
  cands <- tryCatch(
    dplyr::bind_rows(
      caps_natural_candidates(
        genome, snp, flank, restriction_enzymes(), 50L, n_max
      ),
      caps_dcaps_candidates(
        genome, snp, flank, restriction_enzymes(), 50L, n_max
      )
    ),
    error = function(e) NULL
  )
  if (is.null(cands) || !nrow(cands)) {
    return(sprintf("no natural or primer-introduced site within %d bp", flank))
  }
  graded <- tryCatch(
    caps_grade(
      cands, snp, snp_template(genome, snp$chrom, snp$pos, flank),
      restriction_enzymes(), caps_limits(), KASP_GATE_FLOOR_CAPS
    ),
    error = function(e) NULL
  )
  if (is.null(graded) || !nrow(graded)) {
    return(sprintf(
      "%d candidates at n_max=%d but none designs a pair", nrow(cands), n_max
    ))
  }
  b <- graded[1L, ]
  pair <- b$primers[[1L]]
  screen <- primer_set_compatibility(stats::setNames(
    c(pair$forward, pair$reverse), c("fwd", "rev")
  ))
  bad <- screen[!screen$pass, , drop = FALSE]
  paste0(
    "design cap 6 candidates: none; at n_max=", n_max, " the first pair (",
    if (isTRUE(b$dcaps)) "dcaps " else "caps ", b$enzyme, ", ", pair$product,
    " bp, band gap ", b$gap, " bp) is rejected by ",
    if (nrow(bad)) {
      paste(sprintf(
        "%s-%s %s run %d", bad$a, bad$b, bad$kind, bad$run
      ), collapse = "; ")
    } else {
      "the genome screen"
    }
  )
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
  m <- tryCatch(
    suppressWarnings(marker_design_at(genome, snp, scheme = "caps", flank = 800L)),
    error = function(e) e
  )
  if (inherits(m, "error") || is.null(m) || !inherits(m, "marker") ||
    inherits(m, "marker_doomed")) {
    return(tibble::tibble(
      locus = r$locus, chr = r$chr, bp = r$bp, snp_ref = s$ref,
      genome_base = seen, base_matches = identical(seen, s$ref),
      caps_type = NA_character_, enzyme = NA_character_, band_gap_bp = NA_integer_,
      forward = NA_character_, reverse = NA_character_, amplicon_bp = NA_integer_,
      products = NA_integer_, off_hits = NA_integer_,
      self_pass = NA, designed = FALSE, relaxed = NA_character_,
      reason = if (inherits(m, "error")) {
        conditionMessage(m)
      } else {
        deep_reason(genome, snp)
      }
    ))
  }
  f <- m$primers$forward[[1L]]
  rr <- m$primers$reverse[[1L]]
  radius <- if (isTRUE(m$dcaps)) 1L else 0L
  products <- tryCatch(
    nrow(in_silico_pcr(f, rr, genome, max_mismatch = radius)),
    error = function(e) NA_integer_
  )
  hits <- tryCatch(primer_hits(c(f, rr), genome), error = function(e) NULL)
  off_hits <- if (is.null(hits) || !nrow(hits)) 0L else max(table(hits$primer))
  screen <- primer_set_compatibility(stats::setNames(c(f, rr), c("fwd", "rev")))
  self_pass <- all(screen$pass)
  designed <- isTRUE(self_pass && !is.na(products) && products == 1L &&
    !is.na(off_hits) && off_hits <= 1L)
  # name the screen row that blocks a designed pair, not just "FALSE"
  bad <- screen[!screen$pass, , drop = FALSE]
  reason <- if (designed) {
    NA_character_
  } else if (nrow(bad)) {
    paste0(
      "pair exists (", if (isTRUE(m$dcaps)) "dcaps " else "caps ", m$enzyme,
      ") but the screen rejects it: ",
      paste(sprintf("%s-%s %s run %d", bad$a, bad$b, bad$kind, bad$run),
        collapse = "; "
      )
    )
  } else {
    "in-silico PCR is not one product or a primer has an off-target hit"
  }
  tibble::tibble(
    locus = r$locus, chr = r$chr, bp = r$bp, snp_ref = s$ref,
    genome_base = seen, base_matches = identical(seen, s$ref),
    caps_type = if (isTRUE(m$dcaps)) "dcaps" else "caps",
    enzyme = m$enzyme, band_gap_bp = m$gap,
    forward = f, reverse = rr,
    amplicon_bp = if (length(m$fragments_ref)) sum(m$fragments_ref) else NA_integer_,
    products = products, off_hits = off_hits,
    self_pass = self_pass, designed = designed,
    relaxed = paste(m$selection$relaxed, collapse = ";"),
    reason = reason
  )
}

res <- dplyr::bind_rows(lapply(seq_len(nrow(rows)), one))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(res, out, row.names = FALSE)

print(as.data.frame(res[, c(
  "locus", "caps_type", "enzyme", "band_gap_bp", "forward", "reverse",
  "amplicon_bp", "products", "off_hits", "self_pass", "designed"
)]), right = FALSE)
print(as.data.frame(res[, c("locus", "relaxed", "reason")]), right = FALSE)
cat("\nCAPS/dCAPS designed and screen-clean: ", sum(res$designed), " / ",
  nrow(res), "\n",
  sep = ""
)
cat("wrote ", out, "\n", sep = "")
