# =============================================================================
#  marker_system_matrix.R  --  per-chemistry arms and the allele x arm matrix
# =============================================================================
#  A system brings one matrix per requested chemistry.  A REF arm, ALT arm or
#  COM from one chemistry never enters another chemistry's matrix (ADR 0229);
#  CAPS contributes its own F/R pair.  The helpers live here so marker_system.R
#  stays below the file-size gate.
# =============================================================================

#' The empty arm table
#' @keywords internal
#' @noRd
empty_system_arms <- function() {
  tibble::tibble(
    primer = character(), role = character(), allele = character(),
    scheme = character(), tm = numeric(), gc = numeric(), strand = character()
  )
}

#' One arm row, with the chemistry that brought it
#' @keywords internal
#' @noRd
system_arm_row <- function(primer, role, allele, scheme, strand) {
  tibble::tibble(
    primer = as.character(primer), role = role, allele = allele, scheme = scheme,
    tm = as.numeric(primer_tm(primer)), gc = as.numeric(gc_frac(primer)),
    strand = strand
  )
}

#' The verdict a system row reports for one marker
#' @keywords internal
#' @noRd
system_verdict <- function(marker, ok) {
  if (!ok || is.null(marker)) {
    return("fail")
  }
  v <- tryCatch(evaluation_verdict(marker), error = function(e) "unknown")
  switch(v,
    usable = "pass",
    doomed = "fail",
    unknown = "unknown",
    v
  )
}

#' The discrimination a system row reports, when the chemistry has one
#' @keywords internal
#' @noRd
system_discrimination <- function(marker) {
  d <- if (is.null(marker)) NULL else marker$efficiency$discrimination
  if (is.null(d) || !length(d) || !is.numeric(d)) {
    return(NA_real_)
  }
  as.numeric(d[[1L]])
}

#' Is this a KASP-style marker with a REF/ALT/COM trio?
#' @keywords internal
#' @noRd
system_kasp_like <- function(marker) {
  a <- marker$assay
  is.list(a) && !is.null(a$as_ref) && !is.null(a$as_alt) &&
    !is.null(a$as_len) && !is.null(a$com) && !is.null(marker$snp)
}

#' The primer pair a non-KASP marker carries
#' @keywords internal
#' @noRd
system_primer_pair <- function(marker) {
  p <- marker$primers
  if (is.data.frame(p) && all(c("forward", "reverse") %in% names(p))) {
    return(c(F = as.character(p$forward[[1L]]), R = as.character(p$reverse[[1L]])))
  }
  if (is.list(p) && !is.null(p$forward) && !is.null(p$reverse)) {
    return(c(F = as.character(p$forward[[1L]]), R = as.character(p$reverse[[1L]])))
  }
  p <- marker$outer
  if (is.list(p) && !is.null(p$forward) && !is.null(p$reverse)) {
    return(c(F = as.character(p$forward[[1L]]), R = as.character(p$reverse[[1L]])))
  }
  NULL
}

#' One scheme's matrix, arms and its own REF arm and COM
#' @keywords internal
#' @noRd
system_scheme_info <- function(genome, al, scheme, designs_info) {
  # a screened-out design still has arms to report and a matrix column to fill
  dr <- designs_info[designs_info$scheme == scheme & designs_info$designed, , drop = FALSE]
  dr <- dr[!vapply(dr$design, is.null, logical(1)), , drop = FALSE]
  dr <- dr[match(intersect(al$allele, dr$allele), dr$allele), , drop = FALSE]
  by_allele <- stats::setNames(dr$design, dr$allele)
  empty <- matrix(
    NA_integer_,
    nrow = nrow(al), ncol = 0L,
    dimnames = list(al$allele, character())
  )
  if (!length(by_allele)) {
    return(list(
      matrix = empty, arms = empty_system_arms(),
      ref_arm = NA_character_, com = NA_character_, shared_com = NA,
      note = gettextf("no allele was designed with `%s`", scheme)
    ))
  }
  flank <- system_matrix_flank(by_allele)
  first <- by_allele[[1L]]
  if (system_kasp_like(first)) {
    ref_arm <- as.character(first$assay$as_ref[[1L]])
    com <- as.character(first$assay$com[[1L]])
    coms <- vapply(by_allele, function(m) as.character(m$assay$com[[1L]]), character(1))
    list(
      matrix = system_kasp_matrix(genome, al, by_allele, com, flank),
      arms = system_kasp_arms(by_allele, scheme),
      ref_arm = ref_arm, com = com,
      shared_com = length(unique(coms)) == 1L,
      note = NA_character_
    )
  } else {
    pairs <- lapply(by_allele, system_primer_pair)
    keep <- !vapply(pairs, is.null, logical(1))
    if (!any(keep)) {
      return(list(
        matrix = empty, arms = empty_system_arms(),
        ref_arm = NA_character_, com = NA_character_, shared_com = NA,
        note = gettextf(
          "no arm matrix for marker class %s", class(first)[[1L]]
        )
      ))
    }
    list(
      matrix = system_pair_matrix(genome, al, by_allele[keep], flank),
      arms = system_pair_arms(by_allele[keep], scheme),
      ref_arm = NA_character_, com = NA_character_, shared_com = NA,
      note = NA_character_
    )
  }
}

#' One window around an arbitrary arm site for every allele's haplotype
#'
#' Each allele row contributes its own variant only.  A row at another site
#' inside the window carries that allele's base there, so a REF arm is tested
#' against the reference allele's whole local haplotype, not the genome plus
#' one unrelated ALT.  This is what lets the REF column answer instead of
#' staying NA when the alleles sit at different positions.
#' @keywords internal
#' @noRd
system_haplotype_windows <- function(genome, al, positions, flank) {
  cache <- new.env(parent = emptyenv())
  out <- list()
  for (k in seq_len(nrow(positions))) {
    chrom <- as.character(positions$chrom[[k]])
    pos <- as.integer(positions$pos[[k]])
    key <- paste(chrom, pos, sep = ":")
    if (exists(key, envir = cache, inherits = FALSE)) {
      out[[key]] <- get(key, envir = cache, inherits = FALSE)
      next
    }
    tmpl <- snp_template(genome, chrom, pos, flank)
    base <- as.character(tmpl$seq)
    window_start <- pos - (as.integer(tmpl$snp_i) - 1L)
    seqs <- character(nrow(al))
    snp_i <- integer(nrow(al))
    for (i in seq_len(nrow(al))) {
      s <- base
      at <- as.integer(tmpl$snp_i)
      ref <- as.character(al$ref[[i]])
      alt <- as.character(al$alt[[i]])
      if (identical(as.character(al$chrom[[i]]), chrom) && !identical(alt, ref)) {
        j <- as.integer(al$pos[[i]]) - window_start + 1L
        if (j >= 1L && j + nchar(ref) - 1L <= nchar(s)) {
          right_from <- j + nchar(ref)
          s <- paste0(
            if (j > 1L) substr(s, 1L, j - 1L) else "",
            alt,
            if (right_from <= nchar(s)) substr(s, right_from, nchar(s)) else ""
          )
          if (as.integer(al$pos[[i]]) < pos) {
            at <- at + nchar(alt) - nchar(ref)
          }
        }
      }
      seqs[[i]] <- s
      snp_i[[i]] <- at
    }
    value <- list(
      seq = stats::setNames(seqs, al$allele),
      snp_i = stats::setNames(snp_i, al$allele),
      chrom = chrom, pos = pos
    )
    assign(key, value, envir = cache)
    out[[key]] <- value
  }
  out
}

#' Enough window for every arm in one scheme
#' @keywords internal
#' @noRd
system_matrix_flank <- function(designs) {
  v <- vapply(designs, function(m) {
    t <- m$template
    if (is.null(t) || is.null(t$snp_i)) {
      return(150L)
    }
    max(
      as.integer(t$snp_i) - 1L,
      nchar(as.character(t$seq)) - as.integer(t$snp_i)
    )
  }, numeric(1))
  max(150L, as.integer(max(v, na.rm = TRUE)))
}

#' KASP matrix: REF and each ALT arm against the scheme's COM
#' @keywords internal
#' @noRd
system_kasp_matrix <- function(genome, al, designs, com, flank) {
  anchor <- designs[[1L]]
  spec <- function(d, base, row) {
    list(
      chrom = as.character(d$snp$chrom[[1L]]),
      pos = as.integer(d$snp$pos[[1L]]),
      len = as.integer(d$assay$as_len[[1L]]),
      strand = as.character(d$assay$strand[[1L]]),
      voff = as.integer(d$as_variant_offset %||% 0L),
      ref_len = as.integer(nchar(as.character(d$snp$ref[[1L]]))),
      base = base, row = row,
      com = as.character(d$assay$com[[1L]])
    )
  }
  # the REF arm is the reference allele's own primer: build it on that row once
  ref_row <- which(as.character(al$role) == "ref")
  ref_row <- if (length(ref_row)) ref_row[[1L]] else 1L
  specs <- list(REF = spec(anchor, as.character(anchor$snp$ref[[1L]]), ref_row))
  for (nm in names(designs)) {
    row <- match(nm, as.character(al$allele))
    specs[[paste0("ALT_", nm)]] <- spec(
      designs[[nm]], as.character(designs[[nm]]$snp$alt[[1L]]),
      if (is.na(row)) 1L else row
    )
  }
  positions <- unique(tibble::tibble(
    chrom = vapply(specs, `[[`, character(1), "chrom"),
    pos = vapply(specs, `[[`, integer(1), "pos")
  ))
  windows <- system_haplotype_windows(genome, al, positions, flank)
  out <- matrix(
    NA_integer_,
    nrow = nrow(al), ncol = length(specs),
    dimnames = list(al$allele, names(specs))
  )
  for (a in names(specs)) {
    sp <- specs[[a]]
    if (is.na(sp$com) || !nzchar(sp$com)) next
    win <- windows[[paste(sp$chrom, sp$pos, sep = ":")]]
    # the arm is one oligo, built once on its own allele's haplotype.  Building
    # it again on every row (the old body did) turned each haplotype's other
    # bases into the arm, so the REF column matched every allele it touched.
    anchor_i <- as_anchor(win$snp_i[[sp$row]], sp$ref_len, sp$strand, sp$voff)
    primer <- make_as_primer(
      win$seq[[sp$row]], anchor_i, sp$len, sp$base,
      strand = sp$strand, variant_offset = sp$voff
    )
    for (i in seq_along(win$seq)) {
      pair <- if (identical(sp$strand, "-")) {
        c(F = sp$com, R = primer)
      } else {
        c(F = primer, R = sp$com)
      }
      res <- tryCatch(
        suppressWarnings(
          in_silico_pcr(pair[["F"]], pair[["R"]], Biostrings::DNAStringSet(win$seq[i]))
        ),
        error = function(e) NULL
      )
      # the primer hit table is seed-based and reports a near-match product
      # too; an arm's allele signal is an exact product (ADR: 3'-seed != match)
      if (!is.null(res) && nrow(res)) {
        res <- res[res$n_mismatch == 0L, , drop = FALSE]
      }
      if (!is.null(res) && nrow(res)) {
        out[i, a] <- as.integer(res$width[[1L]])
      }
    }
  }
  out
}

#' Write a primer's bases into an amplicon
#'
#' A dCAPS primer introduces its recognition site with a deliberate mismatch;
#' the genomic haplotype has the native base there, so the amplicon that the
#' primer creates is the genomic one with the primer's bases written over the
#' binding span.  Returns the amplicon unchanged when the primer does not bind.
#' @keywords internal
#' @noRd
caps_write_primer <- function(amp, primer, side = "+", max_mismatch = 2L) {
  pat <- if (identical(side, "+")) {
    as.character(primer)
  } else {
    as.character(Biostrings::reverseComplement(Biostrings::DNAString(primer)))
  }
  hit <- Biostrings::vmatchPattern(
    pat, Biostrings::DNAStringSet(amp),
    max.mismatch = max_mismatch
  )
  # a one-sequence subject answers an IRanges, several answer a list of them
  h <- if (inherits(hit, "IRanges")) hit else hit[[1L]]
  if (!length(h)) {
    return(amp)
  }
  substr(amp, IRanges::start(h)[[1L]], IRanges::end(h)[[1L]]) <- pat
  amp
}

#' The first allele whose CAPS digest equals the target's
#'
#' A CAPS marker is allele-specific only when its fragment vector differs from
#' every other allele's; the same vector on another allele is not a marker.
#' @keywords internal
#' @noRd
caps_clash <- function(sig, allele) {
  mine <- sig[[allele]]
  if (is.na(mine)) {
    return(NA_character_)
  }
  others <- setdiff(names(sig), allele)
  clash <- others[!is.na(sig[others]) & sig[others] == mine]
  if (length(clash)) clash[[1L]] else NA_character_
}

#' The digest signature a CAPS pair shows on one haplotype
#'
#' The amplicon is the design's span in that haplotype's window; a dCAPS pair
#' has its primer bases written in first (that is the introduced site).  The
#' signature is the sorted fragment vector, `NA` when the span is outside the
#' window.
#' @keywords internal
#' @noRd
caps_digest_signature <- function(d, win, i) {
  if (is.null(d$site) || is.null(d$amplicon) || is.null(d$enzyme)) {
    return(NA_character_)
  }
  window_start <- as.integer(win$pos) - (as.integer(win$snp_i[[1L]]) - 1L)
  from <- as.integer(d$amplicon$start[[1L]]) - window_start + 1L
  to <- as.integer(d$amplicon$end[[1L]]) - window_start + 1L
  s <- as.character(win$seq[[i]])
  if (is.na(from) || is.na(to) || from < 1L || to > nchar(s) || to <= from) {
    return(NA_character_)
  }
  amp <- substr(s, from, to)
  if (isTRUE(d$dcaps)) {
    amp <- caps_write_primer(amp, d$primers$forward, "+")
    amp <- caps_write_primer(amp, d$primers$reverse, "-")
  }
  en <- tibble::tibble(
    enzyme = as.character(d$enzyme),
    site = as.character(d$site$motif[[1L]]),
    cut = as.integer(d$site$cut[[1L]])
  )
  fr <- caps_fragments(amp, en)$fragments[[1L]]
  if (!length(fr)) {
    return(NA_character_)
  }
  paste(sort(as.integer(fr)), collapse = "+")
}

#' Pair matrix for a chemistry whose arms are a plain primer pair
#' @keywords internal
#' @noRd
system_pair_matrix <- function(genome, al, designs, flank) {
  pairs <- lapply(designs, system_primer_pair)
  caps <- any(vapply(designs, function(d) !is.null(d$enzyme), logical(1)))
  positions <- unique(tibble::tibble(
    chrom = vapply(designs, function(d) as.character(d$snp$chrom[[1L]]), character(1)),
    pos = vapply(designs, function(d) as.integer(d$snp$pos[[1L]]), integer(1))
  ))
  windows <- system_haplotype_windows(genome, al, positions, flank)
  out <- matrix(
    if (caps) NA_character_ else NA_integer_,
    nrow = nrow(al), ncol = length(designs),
    dimnames = list(al$allele, paste0("ALT_", names(designs)))
  )
  for (nm in names(designs)) {
    p <- pairs[[nm]]
    d <- designs[[nm]]
    win <- windows[[paste(
      as.character(d$snp$chrom[[1L]]), as.integer(d$snp$pos[[1L]]),
      sep = ":"
    )]]
    if (!is.null(d$enzyme)) {
      # a CAPS readout is the digest, not the amplicon: the same 272 bp band on
      # every allele says nothing about allele identity
      sig <- vapply(
        seq_along(win$seq), function(i) caps_digest_signature(d, win, i),
        character(1)
      )
      out[, paste0("ALT_", nm)] <- sig
      next
    }
    # a dCAPS primer carries one deliberate mismatch that creates the enzyme
    # site; exact mode alone would report an empty matrix for it
    radius <- if (isTRUE(d$dcaps)) 1L else 0L
    for (i in seq_along(win$seq)) {
      res <- tryCatch(
        suppressWarnings(
          in_silico_pcr(
            p[["F"]], p[["R"]], Biostrings::DNAStringSet(win$seq[i]),
            max_mismatch = radius
          )
        ),
        error = function(e) NULL
      )
      if (!is.null(res) && nrow(res)) {
        res <- res[res$n_mismatch <= radius, , drop = FALSE]
      }
      if (!is.null(res) && nrow(res)) {
        out[i, paste0("ALT_", nm)] <- as.integer(res$width[[1L]])
      }
    }
  }
  out
}

#' The arms one KASP scheme uses, with their own chemistry label
#' @keywords internal
#' @noRd
system_kasp_arms <- function(designs, scheme) {
  dplyr::bind_rows(lapply(names(designs), function(nm) {
    d <- designs[[nm]]
    strand <- as.character(d$strand %||% d$assay$strand[[1L]])
    com_strand <- if (identical(strand, "-")) "+" else "-"
    dplyr::bind_rows(
      system_arm_row(d$assay$as_ref[[1L]], "ref", nm, scheme, strand),
      system_arm_row(d$assay$as_alt[[1L]], "alt", nm, scheme, strand),
      system_arm_row(d$assay$com[[1L]], "com", nm, scheme, com_strand)
    )
  }))
}

#' The arms one primer-pair scheme uses, with their own chemistry label
#' @keywords internal
#' @noRd
system_pair_arms <- function(designs, scheme) {
  dplyr::bind_rows(lapply(names(designs), function(nm) {
    p <- system_primer_pair(designs[[nm]])
    dplyr::bind_rows(
      system_arm_row(p[["F"]], "forward", nm, scheme, "+"),
      system_arm_row(p[["R"]], "reverse", nm, scheme, "-")
    )
  }))
}
