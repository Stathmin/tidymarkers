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

#' Apply only the bases a dCAPS primer introduces
#'
#' The primer's differences from its own allele's template are the introduced
#' bases; those are written into every haplotype at the same offsets. A real
#' variant under the primer on another allele is not one of them and stays a
#' mismatch, so the design's allowance means what it says.
#' @keywords internal
#' @noRd
caps_apply_introduced <- function(amp, primer, own, side = "+", max_mismatch = 2L) {
  pat <- if (identical(side, "+")) {
    as.character(primer)
  } else {
    as.character(Biostrings::reverseComplement(Biostrings::DNAString(primer)))
  }
  hit <- Biostrings::vmatchPattern(
    pat, Biostrings::DNAStringSet(own),
    max.mismatch = max_mismatch
  )
  h <- if (inherits(hit, "IRanges")) hit else hit[[1L]]
  if (!length(h)) {
    return(amp)
  }
  st <- IRanges::start(h)[[1L]]
  span <- substr(own, st, st + nchar(pat) - 1L)
  diff <- which(strsplit(span, "")[[1L]] != strsplit(pat, "")[[1L]])
  if (!length(diff)) {
    return(amp)
  }
  for (d in diff) {
    pos <- st + d - 1L
    if (pos <= nchar(amp)) {
      substr(amp, pos, pos) <- substr(pat, d, d)
    }
  }
  amp
}

#' One accepted marker's own REF/ALT block
#'
#' The system's single REF column belonged to the first design. Each accepted
#' marker now shows its own site: the REF arm carries the reference base there
#' and the ALT arm the marker's alt base, both tested on every allele's
#' haplotype. A pair scheme contributes its product width and digest instead.
#' @keywords internal
#' @noRd
system_marker_block <- function(genome, al, allele, d, haplotypes = NULL, flank = 150L) {
  chrom <- as.character(d$snp$chrom[[1L]])
  pos <- as.integer(d$snp$pos[[1L]])
  key <- paste(chrom, pos, sep = ":")
  win <- system_haplotype_windows(
    genome, al, tibble::tibble(chrom = chrom, pos = pos), flank, haplotypes
  )[[key]]
  ref_row <- which(as.character(al$role) == "ref")
  ref_row <- if (length(ref_row)) ref_row[[1L]] else 1L
  own_row <- match(allele, as.character(al$allele))
  own_row <- if (is.na(own_row)) ref_row else own_row
  kasp_like <- is.list(d$assay) &&
    all(c("as_len", "strand", "com") %in% names(d$assay))
  if (kasp_like) {
    len <- as.integer(d$assay$as_len[[1L]])
    strand <- as.character(d$assay$strand[[1L]])
    voff <- as.integer(d$as_variant_offset %||% 0L)
    com <- as.character(d$assay$com[[1L]])
    anchor <- as_anchor(win$snp_i[[own_row]], nchar(as.character(d$snp$ref[[1L]])), strand, voff)
    arm <- function(row, base) {
      make_as_primer(
        win$seq[[row]], anchor, len, base,
        strand = strand, variant_offset = voff
      )
    }
    ref_arm <- arm(ref_row, as.character(d$snp$ref[[1L]]))
    alt_arm <- arm(own_row, as.character(d$snp$alt[[1L]]))
    width <- function(primer, i) {
      pair <- if (identical(strand, "-")) c(F = com, R = primer) else c(F = primer, R = com)
      res <- tryCatch(
        suppressWarnings(
          in_silico_pcr(pair[["F"]], pair[["R"]], Biostrings::DNAStringSet(win$seq[i]))
        ),
        error = function(e) NULL
      )
      if (!is.null(res) && nrow(res)) {
        res <- res[res$n_mismatch == 0L, , drop = FALSE]
      }
      if (is.null(res) || !nrow(res)) NA_integer_ else as.integer(res$width[[1L]])
    }
    out <- matrix(
      NA_integer_,
      nrow = nrow(al), ncol = 2L,
      dimnames = list(al$allele, c("REF", "ALT"))
    )
    out[, "REF"] <- vapply(seq_along(win$seq), function(i) width(ref_arm, i), integer(1))
    out[, "ALT"] <- vapply(seq_along(win$seq), function(i) width(alt_arm, i), integer(1))
    return(out)
  }
  p <- system_primer_pair(d)
  if (is.null(p)) {
    return(NULL)
  }
  out <- matrix(
    NA_integer_,
    nrow = nrow(al), ncol = 2L,
    dimnames = list(al$allele, c("PRODUCT", "DIGEST"))
  )
  en <- if (!is.null(d$site) && !is.null(d$enzyme)) {
    tibble::tibble(
      enzyme = as.character(d$enzyme),
      site = as.character(d$site$motif[[1L]]),
      cut = as.integer(d$site$cut[[1L]])
    )
  } else {
    NULL
  }
  for (i in seq_along(win$seq)) {
    s <- as.character(win$seq[[i]])
    # a dCAPS primer's introduced bases are removed before mismatches are
    # counted; the allowance then means mismatches the haplotype really has
    if (isTRUE(d$dcaps)) {
      s <- caps_apply_introduced(s, p[["F"]], win$seq[[own_row]], "+")
      s <- caps_apply_introduced(s, p[["R"]], win$seq[[own_row]], "-")
    }
    radius <- if (isTRUE(d$dcaps)) 1L else 0L
    res <- tryCatch(
      suppressWarnings(
        in_silico_pcr(
          p[["F"]], p[["R"]], Biostrings::DNAStringSet(c(Chr = s)),
          max_mismatch = radius
        )
      ),
      error = function(e) NULL
    )
    if (!is.null(res) && nrow(res)) {
      res <- res[res$n_mismatch <= radius, , drop = FALSE]
    }
    if (!is.null(res) && nrow(res)) {
      out[i, "PRODUCT"] <- as.integer(res$width[[1L]])
      if (!is.null(en)) {
        amp <- substr(s, res$start[[1L]], res$end[[1L]])
        fr <- caps_fragments(amp, en)$fragments[[1L]]
        if (length(fr)) {
          out[i, "DIGEST"] <- paste(sort(as.integer(fr)), collapse = "+")
        }
      }
    }
  }
  out
}

#' Count the designs the system refused, by scheme
#' @keywords internal
#' @noRd
system_rejection_counts <- function(designs_info) {
  rej <- designs_info$designed & !designs_info$ok
  by <- table(designs_info$scheme[rej])
  list(
    rejected_by_system = sum(rej),
    rejected_by_scheme = as.list(by)
  )
}

#' Whether a CAPS block is allele-specific
#'
#' A caps/dCAPS design is accepted only when (a) the pair products on every
#' allele in the plan within the allowance and (b) the fragment vector of its
#' own allele differs from every other allele's.  Otherwise the refusal names
#' the rule and the numbers.
#' @keywords internal
#' @noRd
caps_acceptance <- function(block, allele) {
  if (is.null(block) || !"PRODUCT" %in% colnames(block)) {
    return(list(ok = TRUE, cause = NA_character_))
  }
  no_amp <- rownames(block)[is.na(block[, "PRODUCT"])]
  if (length(no_amp)) {
    return(list(
      ok = FALSE,
      cause = gettextf(
        "caps_amplicon_missing: no product on %s", paste(no_amp, collapse = ", ")
      )
    ))
  }
  if (!"DIGEST" %in% colnames(block)) {
    return(list(ok = TRUE, cause = NA_character_))
  }
  sig <- block[, "DIGEST"]
  own <- sig[[allele]]
  if (is.na(own)) {
    return(list(ok = FALSE, cause = "caps_no_digest: the fragment vector is unavailable"))
  }
  others <- setdiff(names(sig), allele)
  clash <- others[!is.na(sig[others]) & sig[others] == own]
  if (length(clash)) {
    return(list(
      ok = FALSE,
      cause = gettextf(
        "caps_not_allele_specific: %s shares the digest %s", clash[[1L]], own
      )
    ))
  }
  list(ok = TRUE, cause = NA_character_)
}

#' Which alleles one marker's block separates
#' @keywords internal
#' @noRd
system_block_separation <- function(block, allele, scheme) {
  if (is.null(block)) {
    return(tibble::tibble(
      marker = allele, scheme = scheme, ref_on = NA_character_,
      alt_on = NA_character_, separates = FALSE
    ))
  }
  alt_col <- if ("ALT" %in% colnames(block)) "ALT" else "PRODUCT"
  ref_on <- if ("REF" %in% colnames(block)) {
    rownames(block)[!is.na(block[, "REF"])]
  } else {
    character()
  }
  tibble::tibble(
    marker = allele, scheme = scheme,
    ref_on = if (length(ref_on)) paste(ref_on, collapse = ", ") else NA_character_,
    alt_on = paste(rownames(block)[!is.na(block[, alt_col])], collapse = ", "),
    separates = identical(
      rownames(block)[!is.na(block[, alt_col])], allele
    )
  )
}

#' The rejected designs, one row each, with the cause that refused them
#'
#' A design that was built but not accepted (a screen drop or a refused
#' invariant) never becomes a matrix column; it is listed here so the refusal
#' is visible with its reason and numbers.
#' @keywords internal
#' @noRd
system_rejected_designs <- function(designs_info) {
  d <- designs_info[designs_info$designed & !designs_info$ok, , drop = FALSE]
  if (!nrow(d)) {
    return(tibble::tibble(
      allele = character(), scheme = character(), cause = character(),
      verdict = character(), discrimination = numeric()
    ))
  }
  tibble::tibble(
    allele = as.character(d$allele),
    scheme = as.character(d$scheme),
    cause = as.character(d$cause),
    verdict = as.character(d$verdict),
    discrimination = as.numeric(d$discrimination)
  )
}

#' One scheme's matrix, arms and its own REF arm and COM
#' @keywords internal
#' @noRd
system_scheme_info <- function(genome, al, scheme, designs_info,
                               haplotypes = NULL) {
  # only an ACCEPTED design earns a matrix column; a rejected one is reported
  # in `rejected_designs` with its cause instead of being drawn as if accepted
  dr <- designs_info[designs_info$scheme == scheme & designs_info$ok, , drop = FALSE]
  dr <- dr[!vapply(dr$design, is.null, logical(1)), , drop = FALSE]
  dr <- dr[match(intersect(al$allele, dr$allele), dr$allele), , drop = FALSE]
  by_allele <- stats::setNames(dr$design, dr$allele)
  if (!length(by_allele)) {
    return(list(
      blocks = list(), separation = tibble::tibble(
        marker = character(), scheme = character(), ref_on = character(),
        alt_on = character(), separates = logical()
      ),
      arms = empty_system_arms(),
      ref_arm = NA_character_, com = NA_character_, shared_com = NA,
      note = gettextf("no allele was designed with `%s`", scheme)
    ))
  }
  flank <- system_matrix_flank(by_allele)
  first <- by_allele[[1L]]
  kasp <- system_kasp_like(first)
  blocks <- lapply(names(by_allele), function(nm) {
    system_marker_block(genome, al, nm, by_allele[[nm]], haplotypes, flank)
  })
  names(blocks) <- names(by_allele)
  separation <- dplyr::bind_rows(lapply(names(by_allele), function(nm) {
    system_block_separation(blocks[[nm]], nm, scheme)
  }))
  if (kasp) {
    ref_arm <- as.character(first$assay$as_ref[[1L]])
    com <- as.character(first$assay$com[[1L]])
    coms <- vapply(by_allele, function(m) as.character(m$assay$com[[1L]]), character(1))
    list(
      blocks = blocks, separation = separation,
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
        blocks = list(), separation = dplyr::filter(separation, FALSE),
        arms = empty_system_arms(),
        ref_arm = NA_character_, com = NA_character_, shared_com = NA,
        note = gettextf(
          "no arm matrix for marker class %s", class(first)[[1L]]
        )
      ))
    }
    list(
      blocks = blocks, separation = separation,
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
system_haplotype_windows <- function(genome, al, positions, flank,
                                     haplotypes = NULL) {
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
    # the plan's haplotype panel: an allele carries every variant its own
    # haplotype rows name, not only the one row the allele table keeps.  An
    # allele with no row at the marker's position is the reference there and
    # is evaluated as such.
    hap <- if (is.null(haplotypes)) NULL else normalise_haplotypes(haplotypes)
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
      if (!is.null(hap)) {
        extra <- hap[
          hap$haplotype == al$allele[[i]] &
            hap$chrom == chrom &
            !(hap$pos == as.integer(al$pos[[i]]) &
              hap$alt == alt), ,
          drop = FALSE
        ]
        if (nrow(extra)) {
          extra <- extra[order(extra$pos), , drop = FALSE]
          for (e in seq_len(nrow(extra))) {
            j <- as.integer(extra$pos[[e]]) - window_start + 1L
            n <- nchar(as.character(extra$ref[[e]]))
            if (j >= 1L && j + n - 1L <= nchar(s)) {
              right_from <- j + n
              s <- paste0(
                if (j > 1L) substr(s, 1L, j - 1L) else "",
                as.character(extra$alt[[e]]),
                if (right_from <= nchar(s)) substr(s, right_from, nchar(s)) else ""
              )
            }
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
system_kasp_matrix <- function(genome, al, designs, com, flank, haplotypes = NULL) {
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
  windows <- system_haplotype_windows(genome, al, positions, flank, haplotypes)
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

#' Pair matrix for a chemistry whose arms are a plain primer pair
#' @keywords internal
#' @noRd
system_pair_matrix <- function(genome, al, designs, flank, haplotypes = NULL) {
  pairs <- lapply(designs, system_primer_pair)
  positions <- unique(tibble::tibble(
    chrom = vapply(designs, function(d) as.character(d$snp$chrom[[1L]]), character(1)),
    pos = vapply(designs, function(d) as.integer(d$snp$pos[[1L]]), integer(1))
  ))
  windows <- system_haplotype_windows(genome, al, positions, flank)
  out <- matrix(
    NA_integer_,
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
