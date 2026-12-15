# =============================================================================
#  marker_adverse.R  --  shared readout signal and adverse-effect layer
# =============================================================================
#  Every family exposes one readout signal and one adverse comparison.  The
#  selection signal (suite/avoid/matrix helpers) and the adverse evaluator read
#  this one function, so a product cannot mean different things in two places.
# =============================================================================

# The readout class of each scheme family (see marker_schemes()).  Families that
# share a signal also share the same adverse comparison.
READOUT_CLASS <- c(
  primer = "primer_allele", kasp = "primer_allele", arms = "primer_allele",
  asq = "primer_allele", multiplex = "primer_allele", castpcr = "primer_allele",
  indel_size = "amplicon_size", ssr = "amplicon_size", caps = "digest",
  taqman = "probe", dpcr = "probe", snapshot = "probe", crispr = "guide",
  hrm = "melt", lamp = "isothermal", rpa = "isothermal", sanger = "sequencing"
)

readout_family <- function(design) {
  fam <- design$family
  if (is.character(fam) && length(fam) == 1L && !is.na(fam)) {
    return(fam)
  }
  scheme <- tryCatch(marker_scheme_of(design), error = function(e) NULL)
  if (is.null(scheme)) scheme <- design$scheme
  valid_scheme <- is.character(scheme) && length(scheme) == 1L && !is.na(scheme)
  if (valid_scheme && scheme %in% marker_schemes()$scheme) {
    return(marker_scheme(scheme)$family)
  }
  if (!is.null(design$enzyme) && !is.null(design$site)) {
    return("caps")
  }
  if (!is.null(design$probes)) {
    return(if (!is.null(design$extension)) "snapshot" else "taqman")
  }
  if (!is.null(design$guide)) {
    return("crispr")
  }
  if (!is.null(design[["repeat"]])) {
    return("ssr")
  }
  if (!is.null(design$assay)) {
    return(as.character(design$scheme %||% "kasp"))
  }
  if (!is.null(design$inner) && !is.null(design$outer)) {
    return("arms")
  }
  if (!is.null(design$primers$FIP)) {
    return("lamp")
  }
  if (!is.null(design$extension)) {
    return("snapshot")
  }
  if (!is.null(design$seq_primers)) {
    return("sanger")
  }
  if (!is.null(design$amplicon) && "ref_size" %in% names(design$amplicon)) {
    return("indel_size")
  }
  NA_character_
}

readout_class_of <- function(design) {
  fam <- readout_family(design)
  if (is.na(fam) || !fam %in% names(READOUT_CLASS)) {
    return(NA_character_)
  }
  unname(READOUT_CLASS[[fam]])
}

readout_oligo_hits <- function(oligo, amplicon) {
  if (is.null(oligo) || length(oligo) != 1L || is.na(oligo) || !nzchar(as.character(oligo))) {
    return(0)
  }
  amp <- toupper(as.character(amplicon)[1L])
  ol <- toupper(as.character(oligo)[1L])
  if (!grepl("^[ACGT]+$", ol)) {
    pat <- gsub("X", "T", ol, fixed = TRUE)
    return(as.numeric(Biostrings::countPattern(
      Biostrings::DNAString(pat), Biostrings::DNAString(amp),
      fixed = TRUE
    )))
  }
  genome <- Biostrings::DNAStringSet(c(amp = amp))
  hit <- tryCatch(exact_oligo_hits(ol, genome), error = function(e) 0)
  as.numeric(hit)
}

readout_signal_primer <- function(amplicon, design) {
  assay_tbl <- design$assay
  has_assay <- is.data.frame(assay_tbl) && nrow(assay_tbl) &&
    all(c("as_ref", "as_alt", "com") %in% names(assay_tbl))
  strand <- if (has_assay) as.character(assay_tbl$strand[1L] %||% "+") else "+"
  cand <- NULL
  seed <- tryCatch(system_seed_primers(design), error = function(e) NULL)
  if (!is.null(seed) && all(c("AS_ref", "AS_alt", "COM") %in% names(seed))) {
    cand <- tibble::tibble(
      as_ref = unname(seed[["AS_ref"]]),
      as_alt = unname(seed[["AS_alt"]]),
      com = unname(seed[["COM"]])
    )
  } else if (has_assay) {
    cand <- assay_tbl[1L, , drop = FALSE]
    strand <- as.character(cand$strand[1L] %||% "+")
  }
  if (!is.null(cand)) {
    sig <- tryCatch(
      suite_signal_row(as.character(amplicon)[1L], cand, strand),
      error = function(e) NULL
    )
    if (!is.null(sig) && length(sig)) {
      return(as.numeric(sig))
    }
  }
  if (is.list(design$assays) && length(design$assays)) {
    vals <- unlist(lapply(design$assays, function(a) readout_signal(amplicon, a)), use.names = FALSE)
    if (length(vals)) {
      return(as.numeric(vals))
    }
  }
  if (!is.null(design$inner) && !is.null(design$outer)) {
    start <- design$outer$start %||% design$amplicon$start
    bands <- tryCatch(layer_arms_bands(design, as.character(amplicon)[1L], start), error = function(e) NULL)
    if (!is.null(bands)) {
      return(as.numeric(bands))
    }
  }
  asp <- design$primers$as_primer
  if (!is.null(asp)) {
    probe <- design$probe$sequence
    return(c(
      asp = readout_oligo_hits(asp, amplicon),
      probe = readout_oligo_hits(probe, amplicon)
    ))
  }
  p <- tryCatch(marker_primers(design), error = function(e) character(0))
  if (all(c("forward", "reverse") %in% names(p))) {
    sig <- tryCatch(
      suite_signal_row(
        as.character(amplicon)[1L],
        list(forward = p[["forward"]], reverse = p[["reverse"]]),
        "+"
      ),
      error = function(e) NULL
    )
    if (!is.null(sig) && length(sig)) {
      return(as.numeric(sig))
    }
  }
  NA_real_
}

readout_variant_base_code <- function(amplicon, design) {
  snp <- design$snp
  amp <- design$amplicon
  if (is.null(snp) || is.null(amp) || !nrow(snp)) {
    return(NA_real_)
  }
  start <- if (is.data.frame(amp) && all(c("start", "end") %in% names(amp))) {
    amp$start[1L]
  } else if (is.list(amp) && !is.null(amp$start)) {
    amp$start[1L]
  } else {
    NA_real_
  }
  if (is.na(start)) {
    return(NA_real_)
  }
  i <- snp$pos[1L] - start + 1L
  if (!is.finite(i) || i < 1L || i > nchar(amplicon)) {
    return(NA_real_)
  }
  base <- toupper(substr(amplicon, i, i))
  code <- c(A = 1, C = 2, G = 3, T = 4)[base]
  if (length(code) && !is.na(code)) as.numeric(code) else 0
}

readout_signal_probe <- function(amplicon, design) {
  if (is.data.frame(design$probes) && nrow(design$probes) && "probe" %in% names(design$probes)) {
    vals <- vapply(seq_len(nrow(design$probes)), function(i) {
      readout_oligo_hits(design$probes$probe[i], amplicon)
    }, numeric(1))
    return(as.numeric(vals))
  }
  if (!is.null(design$extension)) {
    base <- readout_variant_base_code(amplicon, design)
    return(c(
      extension = readout_oligo_hits(design$extension$primer, amplicon),
      width = nchar(amplicon), base = base
    ))
  }
  pres <- tryCatch(layer_presence_signal(design, list(seq = amplicon)), error = function(e) NA)
  if (!is.na(pres)) {
    return(as.numeric(pres))
  }
  NA_real_
}

readout_signal_guide <- function(amplicon, design) {
  guide <- design$guide
  if (is.null(guide) || length(guide) != 1L || is.na(guide) || !nzchar(as.character(guide))) {
    return(NA_real_)
  }
  amp <- toupper(as.character(amplicon)[1L])
  has_oligo <- function(oligo) {
    if (is.null(oligo) || length(oligo) != 1L || is.na(oligo) || !nzchar(as.character(oligo))) {
      return(TRUE)
    }
    ol <- toupper(as.character(oligo)[1L])
    rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(ol)))
    grepl(ol, amp, fixed = TRUE) || grepl(rc, amp, fixed = TRUE)
  }
  has_guide <- tryCatch(
    isTRUE(layer_presence_signal(design, list(seq = amp))),
    error = function(e) has_oligo(guide)
  )
  has_pam <- has_oligo(design$pam)
  pfs <- design$pfs
  no_pfs <- is.null(pfs) || length(pfs) != 1L || is.na(pfs) || !nzchar(as.character(pfs))
  has_pfs <- if (no_pfs) TRUE else grepl(toupper(as.character(pfs)[1L]), amp, fixed = TRUE)
  c(
    cut = as.numeric(has_guide && has_pam && has_pfs),
    guide = as.numeric(has_guide), pam = as.numeric(has_pam)
  )
}

readout_signal_melt <- function(amplicon) {
  amp <- as.character(amplicon)[1L]
  tm <- tryCatch(suppressWarnings(primer_tm(amp)), error = function(e) NA_real_)
  gc <- tryCatch(gc_frac(amp), error = function(e) NA_real_)
  out <- c(tm = as.numeric(tm), gc = as.numeric(gc), length = nchar(amp))
  if (all(is.na(out))) NA_real_ else out
}

readout_signal_sequencing <- function(amplicon, design) {
  base <- readout_variant_base_code(amplicon, design)
  c(width = nchar(amplicon), base = base)
}

#' The readout observation of one amplicon
#'
#' CAPS: the sorted digest fragment vector of `amplicon` under the design's
#' enzyme (the same [caps_fragments()] the matrix and suite read).  Every other
#' readout class returns its comparable observation vector: primer-allele arm
#' widths, amplicon length, probe matches, guide/PAM cut, melt Tm/GC, product
#' presence or sequencing width/base.  An unsupported design answers `NA`.
#' @param amplicon the amplicon sequence.
#' @param design the marker/design carrying the chemistry fields.
#' @return a numeric vector, or `NA_real_`.
#' @keywords internal
#' @noRd
readout_signal <- function(amplicon, design) {
  has_amp <- !is.null(amplicon) && length(amplicon) > 0L &&
    !is.na(amplicon[[1L]]) && nzchar(as.character(amplicon[[1L]]))
  if (!has_amp) {
    return(NA_real_)
  }
  amp <- as.character(amplicon[[1L]])
  cls <- readout_class_of(design)
  if (is.na(cls)) {
    return(NA_real_)
  }
  if (identical(cls, "digest")) {
    has_site <- !is.null(design$site) && !is.null(design$site$motif) &&
      !is.null(design$site$cut)
    if (!has_site && !is.null(design$enzyme)) {
      tab <- tryCatch(restriction_enzymes(), error = function(e) NULL)
      en_row <- if (is.data.frame(tab) && all(c("enzyme", "site", "cut") %in% names(tab))) {
        tab[as.character(tab$enzyme) == as.character(design$enzyme[[1L]]), , drop = FALSE]
      } else {
        NULL
      }
      if (!is.null(en_row) && nrow(en_row)) {
        design$site <- tibble::tibble(
          motif = as.character(en_row$site[[1L]]),
          cut = as.integer(en_row$cut[[1L]])
        )
        has_site <- TRUE
      }
    }
    has_design <- !is.null(design$enzyme) && has_site
    if (!has_design) {
      return(NA_real_)
    }
    en <- tibble::tibble(
      enzyme = as.character(design$enzyme[[1L]]),
      site = as.character(design$site$motif[[1L]]),
      cut = as.integer(design$site$cut[[1L]])
    )
    fr <- tryCatch(
      caps_fragments(amp, en)$fragments[[1L]],
      error = function(e) NULL
    )
    if (is.null(fr) || !length(fr)) {
      return(NA_real_)
    }
    return(sort(as.numeric(fr)))
  }
  switch(cls,
    primer_allele = readout_signal_primer(amp, design),
    amplicon_size = as.numeric(nchar(amp)),
    probe = readout_signal_probe(amp, design),
    guide = readout_signal_guide(amp, design),
    melt = readout_signal_melt(amp),
    isothermal = c(present = as.numeric(nzchar(amp))),
    sequencing = readout_signal_sequencing(amp, design),
    NA_real_
  )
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
                                     n_mismatch = 0L, pair = NULL) {
  amp <- as.character(genome_seq(genome, chrom, as.integer(start), as.integer(end)))
  fwd <- rev <- NA_character_
  is_assay <- inherits(marker, "marker_assay") && is.data.frame(marker$assay)
  if (!is.null(pair) && is_assay) {
    pairs <- tryCatch(as_pcr_pairs(marker), error = function(e) NULL)
    if (!is.null(pairs) && pair %in% names(pairs)) {
      fwd <- pairs[[pair]][["F"]]
      rev <- pairs[[pair]][["R"]]
    }
  }
  if (is.na(fwd) || is.na(rev)) {
    p <- tryCatch(marker_primers(marker), error = function(e) character(0))
    if (length(p) && all(c("forward", "reverse") %in% names(p))) {
      fwd <- p[["forward"]]
      rev <- p[["reverse"]]
    }
  }
  max_mm <- max(2L, as.integer(n_mismatch %||% 0L))
  if (!is.na(fwd) && nzchar(fwd)) amp <- adverse_write_primer(amp, fwd, "+", max_mm)
  if (!is.na(rev) && nzchar(rev)) amp <- adverse_write_primer(amp, rev, "-", max_mm)
  amp
}

#' CAPS diagnostic amplicon for one allele
#' @param marker the marker carrying amplicon, snp and primers.
#' @param genome the genome the amplicon coordinates name.
#' @param allele `"REF"` or `"ALT"`.
#' @return the diagnostic amplicon sequence.
#' @keywords internal
#' @noRd
adverse_diagnostic_coords <- function(marker) {
  amp <- marker$amplicon
  if (is.data.frame(amp) && nrow(amp) && all(c("start", "end") %in% names(amp))) {
    return(c(as.numeric(amp$start[[1L]]), as.numeric(amp$end[[1L]])))
  }
  if (is.list(amp) && all(c("start", "end") %in% names(amp))) {
    return(c(as.numeric(amp$start[[1L]]), as.numeric(amp$end[[1L]])))
  }
  pr <- marker$primers
  if (is.list(pr) && all(c("start", "end") %in% names(pr))) {
    return(c(as.numeric(pr$start[[1L]]), as.numeric(pr$end[[1L]])))
  }
  am <- marker$amplification
  if (is.list(am) && all(c("start", "end") %in% names(am))) {
    return(c(as.numeric(am$start[[1L]]), as.numeric(am$end[[1L]])))
  }
  assay <- marker$assay
  assay_cols <- c("as_start", "as_end", "com_start", "com_end")
  has_no <- is.data.frame(assay) && nrow(assay) &&
    all(assay_cols %in% names(assay))
  if (has_no) {
    starts <- c(assay$as_start[[1L]], assay$as_alt_start[[1L]], assay$com_start[[1L]])
    ends <- c(assay$as_end[[1L]], assay$as_alt_end[[1L]], assay$com_end[[1L]])
    if (all(is.finite(starts)) && all(is.finite(ends))) {
      return(c(min(starts), max(ends)))
    }
  }
  NULL
}

#' Diagnostic amplicon for one allele
#'
#' CAPS replaces the SNP in its designed amplicon after writing its primers
#' (the original contract).  Every other family uses its stored template when
#' it has one, otherwise the genome slice at its own amplicon coordinates with
#' the SNP replaced by the allele (and, for an SSR, the ALT repeat unit added).
#' @param marker the marker carrying amplicon, snp and primers.
#' @param genome the genome the amplicon coordinates name.
#' @param allele `"REF"` or `"ALT"`.
#' @return the diagnostic amplicon sequence.
#' @keywords internal
#' @noRd
adverse_diagnostic_amplicon <- function(marker, genome, allele = c("REF", "ALT")) {
  allele <- match.arg(allele)
  if (inherits(marker, "marker_caps")) {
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
    return(seq)
  }
  snp <- marker$snp
  if (is.null(snp) || !nrow(snp)) {
    return(NA_character_)
  }
  ref <- as.character(snp$ref[[1L]])
  alt <- as.character(snp$alt[[1L]])
  base <- if (identical(allele, "REF")) ref else alt
  tmpl <- marker$template
  if (is.list(tmpl) && !is.null(tmpl$seq) && !is.null(tmpl$snp_i)) {
    seq <- as.character(tmpl$seq)
    i <- suppressWarnings(as.integer(tmpl$snp_i[[1L]]))
    if (is.finite(i) && i >= 1L && i <= nchar(seq)) {
      w <- max(1L, nchar(ref))
      left <- if (i > 1L) substr(seq, 1L, i - 1L) else ""
      right <- if (i + w <= nchar(seq)) substr(seq, i + w, nchar(seq)) else ""
      return(paste0(left, base, right))
    }
    return(seq)
  }
  coords <- adverse_diagnostic_coords(marker)
  if (is.null(genome) || is.null(coords)) {
    return(NA_character_)
  }
  seq <- as.character(genome_seq(
    genome, as.character(snp$chrom[[1L]]),
    as.integer(coords[[1L]]), as.integer(coords[[2L]])
  ))
  if (identical(allele, "ALT") && !is.null(marker[["repeat"]])) {
    rp <- marker[["repeat"]]
    unit <- if ("unit_seq" %in% names(rp)) as.character(rp$unit_seq[[1L]]) else ""
    if (nzchar(unit) && !is.null(rp$end)) {
      j <- as.numeric(rp$end[[1L]]) - coords[[1L]] + 1L
      if (is.finite(j) && j >= 0L && j <= nchar(seq)) {
        seq <- paste0(substr(seq, 1L, j), unit, substr(seq, j + 1L, nchar(seq)))
      }
    }
  }
  i <- as.numeric(snp$pos[[1L]]) - coords[[1L]] + 1L
  if (is.finite(i) && i >= 1L && i <= nchar(seq)) {
    w <- max(1L, nchar(ref))
    left <- if (i > 1L) substr(seq, 1L, i - 1L) else ""
    right <- if (i + w <= nchar(seq)) substr(seq, i + w, nchar(seq)) else ""
    seq <- paste0(left, base, right)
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
      tryCatch(
        readout_signal(adverse_diagnostic_amplicon(marker, genome, "REF"), marker),
        error = function(e) NA_real_
      )
    } else {
      NA_real_
    }
    alt <- if (!is.null(genome)) {
      tryCatch(
        readout_signal(adverse_diagnostic_amplicon(marker, genome, "ALT"), marker),
        error = function(e) NA_real_
      )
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
  ref <- tryCatch(
    readout_signal(adverse_diagnostic_amplicon(marker, genome, "REF"), marker),
    error = function(e) NA_real_
  )
  alt <- tryCatch(
    readout_signal(adverse_diagnostic_amplicon(marker, genome, "ALT"), marker),
    error = function(e) NA_real_
  )
  fam <- tryCatch(readout_family(marker), error = function(e) NA_character_)
  if (identical(fam, "indel_size") || identical(fam, "ssr")) {
    amp <- marker$amplicon
    if (all(is.na(ref))) {
      if (identical(fam, "indel_size") && !is.null(amp$ref_size)) {
        ref <- as.numeric(amp$ref_size[[1L]])
      } else if (identical(fam, "ssr") && !is.null(amp$start) && !is.null(amp$end)) {
        ref <- as.numeric(amp$end[[1L]] - amp$start[[1L]] + 1L)
      }
    }
    if (all(is.na(alt))) {
      if (identical(fam, "indel_size") && !is.null(amp$alt_size)) {
        alt <- as.numeric(amp$alt_size[[1L]])
      } else if (identical(fam, "ssr") && !is.na(ref)) {
        unit <- marker[["repeat"]]$unit[[1L]] %||% 0
        alt <- ref + as.numeric(unit)
      }
    }
  }
  list(REF = ref, ALT = alt)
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
  bounds <- adverse_diagnostic_coords(marker)
  raw_names <- names(marker$products)
  pnames <- raw_names
  if (is.null(pnames)) pnames <- rep(NA_character_, length(marker$products))
  marker$products <- lapply(seq_along(marker$products), function(k) {
    d <- marker$products[[k]]
    if (is.null(d) || !nrow(d)) {
      return(d)
    }
    pair <- pnames[[k]]
    seqs <- vapply(seq_len(nrow(d)), function(i) {
      adverse_product_amplicon(
        marker, genome, d$chrom[[i]], d$start[[i]], d$end[[i]],
        d$n_mismatch[[i]] %||% 0L,
        pair = pair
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
    d$intended <- if (is.null(bounds)) {
      rep(FALSE, nrow(d))
    } else {
      d$chrom == as.character(marker$snp$chrom[[1L]]) &
        d$start <= bounds[[2L]] & d$end >= bounds[[1L]]
    }
    d
  })
  if (!is.null(raw_names)) names(marker$products) <- raw_names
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

#' Per-trap band table of a CAPS marker
#'
#' Every trap with a primer hit gets one row: traps whose two primers form a
#' product carry the digested trap amplicon and its adverse class against the
#' REF and ALT diagnostic observations; a trap without a product stays a row
#' with `product = FALSE` and `no_product` classes so it is reported, not failed.
#' @param marker a marker with `$trap_hits` and `$traps`.
#' @param genome optional genome for rebuilding the diagnostic amplicons.
#' @return a tibble, one or more rows per trap.
#' @keywords internal
#' @noRd
adverse_trap_bands <- function(marker, genome = NULL) {
  if (!inherits(marker, "marker_caps")) {
    return(adverse_trap_bands_generic(marker, genome))
  }

  h <- marker$trap_hits
  traps <- marker$traps
  if (is.null(h) || !nrow(h) || is.null(traps) || !nrow(traps)) {
    return(NULL)
  }
  diag <- adverse_diagnostic_signals(marker, genome)
  p <- tryCatch(marker_primers(marker), error = function(e) character(0))
  fwd <- if (length(p) && "forward" %in% names(p)) p[["forward"]] else NA_character_
  rev <- if (length(p) && "reverse" %in% names(p)) p[["reverse"]] else NA_character_
  rows <- list()
  for (hid in unique(as.character(h$homolog_id))) {
    hh <- h[!is.na(h$homolog_id) & as.character(h$homolog_id) == hid, , drop = FALSE]
    tr <- traps[as.character(traps$homolog_id) == hid, , drop = FALSE]
    if (!nrow(tr)) next
    tr <- tr[1L, , drop = FALSE]
    seq <- as.character(tr$sequence[[1L]])
    ts <- suppressWarnings(as.integer(tr$start[[1L]]))
    f_rows <- hh[hh$primer %in% c("F", "forward"), , drop = FALSE]
    r_rows <- hh[hh$primer %in% c("R", "reverse"), , drop = FALSE]
    found <- FALSE
    if (nrow(f_rows) && nrow(r_rows) && is.finite(ts) && nzchar(seq)) {
      for (i in seq_len(nrow(f_rows))) {
        for (j in seq_len(nrow(r_rows))) {
          fi <- f_rows[i, , drop = FALSE]
          rj <- r_rows[j, , drop = FALSE]
          if (identical(as.character(fi$strand[[1L]]), as.character(rj$strand[[1L]]))) next
          lo <- min(c(fi$start, fi$end, rj$start, rj$end), na.rm = TRUE)
          hi <- max(c(fi$start, fi$end, rj$start, rj$end), na.rm = TRUE)
          if (!is.finite(lo) || !is.finite(hi) || lo > hi) next
          rel_lo <- as.integer(lo) - ts + 1L
          rel_hi <- as.integer(hi) - ts + 1L
          if (rel_lo < 1L || rel_hi > nchar(seq) || rel_hi <= rel_lo) next
          amp <- substr(seq, rel_lo, rel_hi)
          mis <- c(fi$mismatches[[1L]], rj$mismatches[[1L]])
          mis <- suppressWarnings(max(as.integer(mis), na.rm = TRUE))
          if (!is.finite(mis)) mis <- 0L
          max_mm <- max(2L, mis)
          if (!is.na(fwd)) {
            amp <- adverse_write_primer(amp, fwd, as.character(fi$strand[[1L]]), max_mm)
          }
          if (!is.na(rev)) {
            amp <- adverse_write_primer(amp, rev, as.character(rj$strand[[1L]]), max_mm)
          }
          obs <- readout_signal(amp, marker)
          rows[[length(rows) + 1L]] <- tibble::tibble(
            homolog_id = hid, chrom = as.character(tr$chrom[[1L]]),
            start = as.integer(lo), end = as.integer(hi),
            width = nchar(amp), mismatches = as.integer(mis),
            amplicon = amp, observation = list(obs),
            adverse_ref = adverse_effect(obs, diag$REF),
            adverse_alt = adverse_effect(obs, diag$ALT),
            product = TRUE
          )
          found <- TRUE
        }
      }
    }
    if (!found) {
      rows[[length(rows) + 1L]] <- tibble::tibble(
        homolog_id = hid, chrom = as.character(tr$chrom[[1L]]),
        start = NA_integer_, end = NA_integer_, width = NA_integer_,
        mismatches = NA_integer_, amplicon = NA_character_,
        observation = list(NA_real_),
        adverse_ref = adverse_effect(NA_real_, diag$REF),
        adverse_alt = adverse_effect(NA_real_, diag$ALT),
        product = FALSE
      )
    }
  }
  if (!length(rows)) {
    return(NULL)
  }
  dplyr::bind_rows(rows)
}

adverse_trap_primer_pairs <- function(marker) {
  assay_tbl <- marker$assay
  is_assay <- is.data.frame(assay_tbl) && nrow(assay_tbl) &&
    all(c("as_ref", "as_alt", "com") %in% names(assay_tbl))
  if (is_assay) {
    return(list(c("AS_ref", "COM"), c("AS_alt", "COM")))
  }
  list(c("F", "R"))
}

adverse_trap_bands_generic <- function(marker, genome = NULL) {
  h <- marker$trap_hits
  traps <- marker$traps
  if (is.null(h) || !nrow(h) || is.null(traps) || !nrow(traps)) {
    return(NULL)
  }
  diag <- adverse_diagnostic_signals(marker, genome)
  ps <- tryCatch(trap_screen_primers(marker), error = function(e) character(0))
  if (is.null(ps) || !length(ps)) {
    ps <- tryCatch(marker_primers(marker), error = function(e) character(0))
  }
  pair_names <- adverse_trap_primer_pairs(marker)
  rows <- list()
  for (hid in unique(as.character(h$homolog_id))) {
    hh <- h[!is.na(h$homolog_id) & as.character(h$homolog_id) == hid, , drop = FALSE]
    tr <- traps[as.character(traps$homolog_id) == hid, , drop = FALSE]
    if (!nrow(tr)) next
    tr <- tr[1L, , drop = FALSE]
    seq <- as.character(tr$sequence[[1L]])
    ts <- as.numeric(tr$start[[1L]])
    found <- FALSE
    if (is.finite(ts) && nzchar(seq)) {
      for (pair in pair_names) {
        aa <- hh[as.character(hh$primer) == pair[[1L]], , drop = FALSE]
        bb <- hh[as.character(hh$primer) == pair[[2L]], , drop = FALSE]
        if (!nrow(aa) || !nrow(bb)) next
        for (i in seq_len(nrow(aa))) {
          for (j in seq_len(nrow(bb))) {
            ai <- aa[i, , drop = FALSE]
            bj <- bb[j, , drop = FALSE]
            if (identical(as.character(ai$strand[[1L]]), as.character(bj$strand[[1L]]))) next
            lo <- min(c(ai$start, ai$end, bj$start, bj$end), na.rm = TRUE)
            hi <- max(c(ai$start, ai$end, bj$start, bj$end), na.rm = TRUE)
            if (!is.finite(lo) || !is.finite(hi) || lo >= hi) next
            rel_lo <- lo - ts + 1
            rel_hi <- hi - ts + 1
            if (rel_lo < 1L || rel_hi > nchar(seq) || rel_hi <= rel_lo) next
            amp <- substr(seq, rel_lo, rel_hi)
            mis <- suppressWarnings(max(as.numeric(c(ai$mismatches[[1L]], bj$mismatches[[1L]])), na.rm = TRUE))
            if (!is.finite(mis)) mis <- 0L
            max_mm <- max(2L, as.integer(mis))
            p1 <- ps[[as.character(ai$primer[[1L]])]]
            p2 <- ps[[as.character(bj$primer[[1L]])]]
            if (!is.null(p1) && !is.na(p1) && nzchar(p1)) {
              s1 <- if (identical(as.character(ai$strand[[1L]]), "+")) "+" else "-"
              amp <- adverse_write_primer(amp, p1, s1, max_mm)
            }
            if (!is.null(p2) && !is.na(p2) && nzchar(p2)) {
              s2 <- if (identical(as.character(bj$strand[[1L]]), "+")) "+" else "-"
              amp <- adverse_write_primer(amp, p2, s2, max_mm)
            }
            obs <- readout_signal(amp, marker)
            rows[[length(rows) + 1L]] <- tibble::tibble(
              homolog_id = hid, chrom = as.character(tr$chrom[[1L]]),
              start = lo, end = hi, width = nchar(amp),
              mismatches = max_mm, amplicon = amp, observation = list(obs),
              adverse_ref = adverse_effect(obs, diag$REF),
              adverse_alt = adverse_effect(obs, diag$ALT),
              product = TRUE
            )
            found <- TRUE
          }
        }
      }
    }
    if (!found) {
      rows[[length(rows) + 1L]] <- tibble::tibble(
        homolog_id = hid, chrom = as.character(tr$chrom[[1L]]),
        start = NA_real_, end = NA_real_, width = NA_real_,
        mismatches = NA_real_, amplicon = NA_character_,
        observation = list(NA_real_),
        adverse_ref = adverse_effect(NA_real_, diag$REF),
        adverse_alt = adverse_effect(NA_real_, diag$ALT),
        product = FALSE
      )
    }
  }
  if (!length(rows)) {
    return(NULL)
  }
  dplyr::bind_rows(rows)
}
