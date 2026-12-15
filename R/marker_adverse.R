# =============================================================================
#  marker_adverse.R  --  shared readout signal and adverse-effect layer
# =============================================================================
#  Every family exposes one readout signal and one adverse comparison; caps is
#  the first implementation (its digest fragment vector).  The evaluator reads
#  an amplicon observation and compares it with a diagnostic observation.
# =============================================================================

#' The readout observation of one amplicon
#'
#' CAPS: the sorted digest fragment vector of `amplicon` under the design's
#' enzyme (the same [caps_fragments()] the matrix and suite read). Other
#' families have no signal implementation yet and answer `NA`.
#' @param amplicon the amplicon sequence.
#' @param design the marker/design carrying `enzyme` and `site`.
#' @return a numeric vector (sorted fragments), or `NA_real_`.
#' @keywords internal
#' @noRd
readout_signal <- function(amplicon, design) {
  has_amp <- !is.null(amplicon) && length(amplicon) > 0L &&
    !is.na(amplicon[[1L]]) && nzchar(as.character(amplicon[[1L]]))
  if (!has_amp) {
    return(NA_real_)
  }
  has_design <- !is.null(design$enzyme) && !is.null(design$site) &&
    !is.null(design$site$motif) && !is.null(design$site$cut)
  if (!has_design) {
    return(NA_real_)
  }
  en <- tibble::tibble(
    enzyme = as.character(design$enzyme[[1L]]),
    site = as.character(design$site$motif[[1L]]),
    cut = as.integer(design$site$cut[[1L]])
  )
  fr <- tryCatch(
    caps_fragments(as.character(amplicon[[1L]]), en)$fragments[[1L]],
    error = function(e) NULL
  )
  if (is.null(fr) || !length(fr)) {
    return(NA_real_)
  }
  sort(as.numeric(fr))
}

#' Compare an adverse observation with a diagnostic observation
#' @param adverse_observation the adverse amplicon's observation vector.
#' @param diagnostic_observation the diagnostic (REF/ALT) observation vector.
#' @return `"no_product"`, `"collision"`, `"distinct"` or `"unknown"`.
#' @keywords internal
#' @noRd
adverse_effect <- function(adverse_observation, diagnostic_observation) {
  has_diag <- !is.null(diagnostic_observation) &&
    length(diagnostic_observation) > 0L && !all(is.na(diagnostic_observation))
  if (!has_diag) {
    return("unknown")
  }
  has_adv <- !is.null(adverse_observation) &&
    length(adverse_observation) > 0L && !all(is.na(adverse_observation))
  if (!has_adv) {
    return("no_product")
  }
  if (identical(
    as.numeric(adverse_observation), as.numeric(diagnostic_observation)
  )) {
    "collision"
  } else {
    "distinct"
  }
}

#' Write a primer's bases into an amplicon
#'
#' A product that amplified from a tolerated primer mismatch carries the
#' primer's bases, not the template's.  Returns the amplicon unchanged when the
#' primer does not bind.
#' @param amp the amplicon sequence.
#' @param primer the primer sequence (5'->3').
#' @param side `"+"` for a forward match, `"-"` for the reverse complement.
#' @param max_mismatch largest number of mismatches the binding may have.
#' @return the amplicon sequence with the primer written over its footprint.
#' @keywords internal
#' @noRd
adverse_write_primer <- function(amp, primer, side = "+", max_mismatch = 2L) {
  pat <- if (identical(side, "+")) {
    as.character(primer)
  } else {
    as.character(Biostrings::reverseComplement(Biostrings::DNAString(primer)))
  }
  hit <- Biostrings::vmatchPattern(
    pat, Biostrings::DNAStringSet(amp),
    max.mismatch = max_mismatch
  )
  h <- if (inherits(hit, "IRanges")) hit else hit[[1L]]
  if (!length(h)) {
    return(amp)
  }
  substr(amp, IRanges::start(h)[[1L]], IRanges::end(h)[[1L]]) <- pat
  amp
}

#' The amplicon sequence of one screened product
#' @param marker the marker carrying the primers.
#' @param genome the genome the product coordinates name.
#' @param chrom,start,end the product interval.
#' @param n_mismatch the product's primer mismatch count.
#' @return the plus-strand amplicon sequence.
#' @keywords internal
#' @noRd
adverse_product_amplicon <- function(marker, genome, chrom, start, end,
                                     n_mismatch = 0L) {
  amp <- as.character(genome_seq(genome, chrom, as.integer(start), as.integer(end)))
  p <- tryCatch(marker_primers(marker), error = function(e) character(0))
  max_mm <- max(2L, as.integer(n_mismatch %||% 0L))
  if (length(p) && all(c("forward", "reverse") %in% names(p))) {
    amp <- adverse_write_primer(amp, p[["forward"]], "+", max_mm)
    amp <- adverse_write_primer(amp, p[["reverse"]], "-", max_mm)
  }
  amp
}

#' CAPS diagnostic amplicon for one allele
#' @param marker the marker carrying amplicon, snp and primers.
#' @param genome the genome the amplicon coordinates name.
#' @param allele `"REF"` or `"ALT"`.
#' @return the diagnostic amplicon sequence.
#' @keywords internal
#' @noRd
adverse_diagnostic_amplicon <- function(marker, genome, allele = c("REF", "ALT")) {
  allele <- match.arg(allele)
  amp <- marker$amplicon
  snp <- marker$snp
  if (is.null(genome) || is.null(amp) || is.null(snp) || !nrow(amp) || !nrow(snp)) {
    return(NA_character_)
  }
  start <- as.integer(amp$start[[1L]])
  end <- as.integer(amp$end[[1L]])
  seq <- as.character(genome_seq(
    genome, as.character(snp$chrom[[1L]]), start, end
  ))
  p <- tryCatch(marker_primers(marker), error = function(e) character(0))
  if (length(p) && all(c("forward", "reverse") %in% names(p))) {
    seq <- adverse_write_primer(seq, p[["forward"]], "+")
    seq <- adverse_write_primer(seq, p[["reverse"]], "-")
  }
  i <- as.integer(snp$pos[[1L]]) - start + 1L
  if (is.finite(i) && i >= 1L && i <= nchar(seq)) {
    base <- if (identical(allele, "REF")) {
      as.character(snp$ref[[1L]])
    } else {
      as.character(snp$alt[[1L]])
    }
    substr(seq, i, i) <- base
  }
  seq
}

#' The diagnostic REF/ALT observations of a marker
#' @param marker the marker.
#' @param genome optional genome used to rebuild the diagnostic amplicons.
#' @return a named list `REF`/`ALT` of observation vectors.
#' @keywords internal
#' @noRd
adverse_diagnostic_signals <- function(marker, genome = NULL) {
  if (inherits(marker, "marker_caps")) {
    ref <- if (!is.null(genome)) {
      readout_signal(adverse_diagnostic_amplicon(marker, genome, "REF"), marker)
    } else {
      NA_real_
    }
    alt <- if (!is.null(genome)) {
      readout_signal(adverse_diagnostic_amplicon(marker, genome, "ALT"), marker)
    } else {
      NA_real_
    }
    if (all(is.na(ref)) && !is.null(marker$fragments_ref)) {
      ref <- sort(as.numeric(marker$fragments_ref))
    }
    if (all(is.na(alt)) && !is.null(marker$fragments_alt)) {
      alt <- sort(as.numeric(marker$fragments_alt))
    }
    return(list(REF = ref, ALT = alt))
  }
  list(REF = NA_real_, ALT = NA_real_)
}

#' Attach amplicon observations and adverse classes to a marker's products
#' @param marker a marker with `$products` from the genome screen.
#' @param genome the screened genome.
#' @return the marker with annotated products and diagnostic observations.
#' @keywords internal
#' @noRd
adverse_attach_products <- function(marker, genome) {
  if (is.null(marker$products) || !length(marker$products)) {
    return(marker)
  }
  diag <- adverse_diagnostic_signals(marker, genome)
  marker$diagnostic_observation <- diag
  amp <- marker$amplicon
  marker$products <- lapply(marker$products, function(d) {
    if (is.null(d) || !nrow(d)) {
      return(d)
    }
    seqs <- vapply(seq_len(nrow(d)), function(i) {
      adverse_product_amplicon(
        marker, genome, d$chrom[[i]], d$start[[i]], d$end[[i]],
        d$n_mismatch[[i]] %||% 0L
      )
    }, character(1))
    obs <- lapply(seqs, readout_signal, design = marker)
    d$amplicon <- seqs
    d$observation <- obs
    d$adverse_ref <- vapply(
      obs, adverse_effect, character(1),
      diagnostic_observation = diag$REF
    )
    d$adverse_alt <- vapply(
      obs, adverse_effect, character(1),
      diagnostic_observation = diag$ALT
    )
    d$intended <- if (is.null(amp) || !nrow(amp)) {
      rep(FALSE, nrow(d))
    } else {
      d$chrom == as.character(marker$snp$chrom[[1L]]) &
        d$start <= as.integer(amp$end[[1L]]) &
        d$end >= as.integer(amp$start[[1L]])
    }
    d
  })
  marker
}

#' Count off-target amplicon bands that collide with one diagnostic allele
#' @param marker a marker with annotated `$products`.
#' @param allele `"REF"` or `"ALT"`.
#' @return collision count, or `NA` when products are absent.
#' @keywords internal
#' @noRd
adverse_collision_count <- function(marker, allele = c("REF", "ALT")) {
  allele <- match.arg(allele)
  pr <- marker$products
  if (is.null(pr) || !length(pr)) {
    return(NA_real_)
  }
  col <- paste0("adverse_", tolower(allele))
  rows <- dplyr::bind_rows(lapply(pr, function(d) {
    if (is.null(d) || !nrow(d)) NULL else d
  }))
  if (is.null(rows) || !nrow(rows) || !all(c(col, "intended") %in% names(rows))) {
    return(NA_real_)
  }
  off <- rows[!rows$intended, , drop = FALSE]
  as.numeric(sum(!is.na(off[[col]]) & off[[col]] == "collision"))
}
