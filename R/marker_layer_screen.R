# =============================================================================
#  marker_layer_screen.R  --  every chemistry reads avoid and haplotypes
# =============================================================================
#  An avoid set is not one number.  Each chemistry tells an avoid template from
#  the target ALT with its own readout (`scheme_avoid_mode()`): an AS-arm
#  efficiency margin, a digest/band set, a presence signal, a melt curve or a
#  read/peak position.  This file is that readout, used after the design in
#  `solve_one()` so no scheme refuses the plan's avoid set (wave 2026-12-13).
#
#  A haplotype is read the same way: its co-segregating variants are applied to
#  the target window and the designed marker must not read that haplotype as the
#  other allele.  A chemistry whose readout cannot express a haplotype is a
#  defect to close here, not a layer to register as unrepresented.
# =============================================================================

#' The window a designed marker reads, as a reference sequence
#'
#' The KASP family stores the exact template it was designed on; every other
#' chemistry stores the amplicon coordinates, so the window is the amplicon plus
#' a margin.  `start` is the genomic coordinate of character 1.
#' @keywords internal
#' @noRd
layer_window <- function(marker, genome, snp, flank = 300L) {
  pos <- as.integer(snp$pos[[1L]])
  chrom <- as.character(snp$chrom[[1L]])
  tmpl <- marker$template
  if (is.list(tmpl) && !is.null(tmpl$seq) && !is.null(tmpl$snp_i)) {
    i <- as.integer(tmpl$snp_i)
    return(list(seq = as.character(tmpl$seq), start = pos - i + 1L, snp_i = i))
  }
  lo <- pos - as.integer(flank)
  hi <- pos + as.integer(flank)
  amp <- marker$amplicon
  if (is.data.frame(amp) && nrow(amp) && all(c("start", "end") %in% names(amp))) {
    lo <- min(lo, min(as.integer(amp$start), na.rm = TRUE) - 50L)
    hi <- max(hi, max(as.integer(amp$end), na.rm = TRUE) + 50L)
  }
  len <- genome_length(genome, chrom)
  lo <- max(1L, lo)
  hi <- min(len, hi)
  list(
    seq = as.character(get_region(genome, chrom, lo, hi)),
    start = lo, snp_i = pos - lo + 1L
  )
}

#' Apply variant rows to a reference window
#'
#' Rows are applied from the highest coordinate down, so an earlier indel cannot
#' shift a later row's offset.  A row outside the window is ignored: it does not
#' change this template.
#' @keywords internal
#' @noRd
layer_apply_variants <- function(seq, start, vars) {
  if (is.null(vars) || !nrow(vars)) {
    return(seq)
  }
  vars <- vars[order(-as.integer(vars$pos)), , drop = FALSE]
  for (i in seq_len(nrow(vars))) {
    alt <- as.character(vars$alt[[i]])
    if (is.na(alt) || !nzchar(alt)) next
    width <- if ("ref" %in% names(vars)) nchar(as.character(vars$ref[[i]])) else 1L
    if (is.na(width) || width < 1L) width <- 1L
    j <- as.integer(vars$pos[[i]]) - as.integer(start) + 1L
    if (j < 1L || j > nchar(seq)) next
    end <- j + width - 1L
    left <- if (j > 1L) substr(seq, 1L, j - 1L) else ""
    right <- if (end < nchar(seq)) substr(seq, end + 1L, nchar(seq)) else ""
    seq <- paste0(left, alt, right)
  }
  seq
}

#' The pair a non-KASP marker amplifies with
#' @keywords internal
#' @noRd
layer_primer_pair <- function(marker) {
  if (system_kasp_like(marker)) {
    a <- marker$assay
    pair <- if (identical(as.character(a$strand[[1L]]), "-")) {
      c(F = as.character(a$com[[1L]]), R = as.character(a$as_alt[[1L]]))
    } else {
      c(F = as.character(a$as_alt[[1L]]), R = as.character(a$com[[1L]]))
    }
    return(pair)
  }
  system_primer_pair(marker)
}

#' The products a marker's own pair gives on one template
#'
#' When the marker records its amplicon coordinates, that interval is copied and
#' the primer ends are written from the designed oligos.  A dCAPS primer carries
#' an introduced base that is absent from the genome, so an exact virtual PCR
#' would find no product; the recorded amplicon is the molecule the design
#' actually reads.  A marker without coordinates falls back to virtual PCR.
#' @keywords internal
#' @noRd
layer_products <- function(marker, template, start, protect = integer(0)) {
  pair <- layer_primer_pair(marker)
  amp <- marker$amplicon
  if (is.data.frame(amp) && nrow(amp) && all(c("start", "end") %in% names(amp))) {
    lo <- min(as.integer(amp$start), na.rm = TRUE) - as.integer(start) + 1L
    hi <- max(as.integer(amp$end), na.rm = TRUE) - as.integer(start) + 1L
    if (!is.na(lo) && !is.na(hi) && lo >= 1L && hi <= nchar(template) && hi > lo) {
      seq <- substring(template, lo, hi)
      protect <- as.integer(protect) - (lo - 1L)
      protect <- protect[!is.na(protect) & protect >= 1L]
      if (!is.null(pair) && !anyNA(pair)) {
        patch <- function(seq, at, oligo) {
          idx <- at:(at + nchar(oligo) - 1L)
          if (max(idx) > nchar(seq) || min(idx) < 1L) {
            return(seq)
          }
          chars <- strsplit(seq, "", fixed = TRUE)[[1L]]
          bases <- strsplit(oligo, "", fixed = TRUE)[[1L]]
          write <- idx >= 1L & !(idx %in% protect)
          chars[idx[write]] <- bases[write]
          paste(chars, collapse = "")
        }
        seq <- patch(seq, 1L, pair[["F"]])
        seq <- patch(
          seq, nchar(seq) - nchar(pair[["R"]]) + 1L,
          as.character(Biostrings::reverseComplement(Biostrings::DNAString(pair[["R"]])))
        )
      }
      return(list(
        start = lo + as.integer(start) - 1L, end = hi + as.integer(start) - 1L,
        width = nchar(seq), seq = seq
      ))
    }
  }
  if (is.null(pair) || anyNA(pair) || !all(nzchar(pair))) {
    return(NULL)
  }
  res <- tryCatch(
    suppressWarnings(in_silico_pcr(
      pair[["F"]], pair[["R"]],
      stats::setNames(Biostrings::DNAStringSet(template), "layer_template")
    )),
    error = function(e) NULL
  )
  if (is.null(res) || !nrow(res)) {
    return(NULL)
  }
  ord <- order(res$start, res$end)
  res <- res[ord, , drop = FALSE]
  list(
    start = as.integer(res$start), end = as.integer(res$end),
    width = as.integer(res$width),
    seq = substring(template, res$start, res$end)
  )
}

#' The ARMS readout: which inner allele-specific band appears
#' @keywords internal
#' @noRd
layer_arms_bands <- function(marker, template, start) {
  inner <- marker$inner
  band <- function(p) {
    if (is.null(p) || is.null(p$primer) || is.null(p$start) || is.null(p$end)) {
      return(NA)
    }
    strand <- as.character(p$strand %||% "+")
    i <- if (identical(strand, "+")) as.integer(p$end) else as.integer(p$start)
    i <- i - as.integer(start) + 1L
    if (i < 1L || i > nchar(template)) {
      return(NA)
    }
    base <- substring(template, i, i)
    plus <- if (identical(strand, "+")) {
      base
    } else {
      as.character(Biostrings::complement(Biostrings::DNAString(base)))
    }
    identical(plus, as.character(plus_3p_base(as.character(p$primer), strand)))
  }
  c(REF = band(inner$ref), ALT = band(inner$alt))
}

#' Digest fragments of one product under the marker's own enzyme
#' @keywords internal
#' @noRd
layer_caps_fragments <- function(marker, product) {
  enzyme <- as.character(marker$enzyme %||% NA_character_)
  if (is.na(enzyme) || !nzchar(enzyme)) {
    return(NULL)
  }
  tab <- restriction_enzymes()
  row <- tab[tab$enzyme == enzyme, , drop = FALSE]
  if (!nrow(row)) {
    return(NULL)
  }
  caps_fragments(product, row)$fragments[[1L]]
}

#' Does a presence chemistry light on these products?
#'
#' The probe/guide target is the discriminating element, not the amplicon: a
#' template can amplify and still give no signal when the ALT probe or guide no
#' longer matches.  A chemistry without a stored probe/guide reads product
#' presence itself (LAMP/RPA/allele-specific amplification).
#' @keywords internal
#' @noRd
layer_presence_signal <- function(marker, products) {
  if (is.null(products) || !length(products$seq)) {
    return(FALSE)
  }
  has_seq <- function(oligo) {
    if (is.null(oligo) || is.na(oligo) || !nzchar(oligo)) {
      return(FALSE)
    }
    rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(oligo)))
    any(vapply(products$seq, function(s) {
      Biostrings::countPattern(oligo, Biostrings::DNAString(s), fixed = TRUE) > 0L ||
        Biostrings::countPattern(rc, Biostrings::DNAString(s), fixed = TRUE) > 0L
    }, logical(1)))
  }
  probes <- marker$probes
  if (is.data.frame(probes) && nrow(probes) && "probe" %in% names(probes)) {
    alt <- if ("allele" %in% names(probes)) {
      which(toupper(as.character(probes$allele)) == "ALT")
    } else {
      integer(0)
    }
    if (!length(alt)) alt <- nrow(probes)
    return(has_seq(as.character(probes$probe[[alt[[1L]]]])))
  }
  if (inherits(marker, "marker_crispr")) {
    return(has_seq(marker$guide %||% NULL))
  }
  TRUE
}

#' One chemistry's readout of one template
#' @keywords internal
#' @noRd
layer_readout <- function(mode, marker, template, snp_i, start, protect = integer(0)) {
  if (identical(mode, "fragment") && inherits(marker, "marker_arms")) {
    return(list(kind = "fragment", absent = FALSE, bands = layer_arms_bands(marker, template, start)))
  }
  products <- layer_products(marker, template, start, protect)
  if (identical(mode, "presence")) {
    return(list(kind = "presence", signal = layer_presence_signal(marker, products)))
  }
  if (is.null(products)) {
    return(list(kind = mode, absent = TRUE))
  }
  if (identical(mode, "fragment")) {
    fragments <- if (inherits(marker, "marker_caps")) {
      lapply(products$seq, layer_caps_fragments, marker = marker)
    } else {
      NULL
    }
    return(list(
      kind = "fragment", absent = FALSE,
      widths = products$width, fragments = fragments
    ))
  }
  list(
    kind = mode, absent = FALSE,
    widths = products$width, seqs = products$seq,
    base = substring(template, snp_i, snp_i),
    snapshot = inherits(marker, "marker_snapshot")
  )
}

#' Do two readouts say the same thing?
#' @keywords internal
#' @noRd
layer_same_readout <- function(a, b) {
  if (identical(a$kind, "presence")) {
    return(identical(a$signal, b$signal))
  }
  if (isTRUE(a$absent) || isTRUE(b$absent)) {
    return(identical(isTRUE(a$absent), isTRUE(b$absent)))
  }
  if (identical(a$kind, "fragment")) {
    if (!is.null(a$bands) || !is.null(b$bands)) {
      return(identical(a$bands, b$bands))
    }
    if (!is.null(a$fragments) && !is.null(b$fragments)) {
      return(identical(
        lapply(a$fragments, sort), lapply(b$fragments, sort)
      ))
    }
    return(identical(sort(a$widths), sort(b$widths)))
  }
  if (identical(a$kind, "melt")) {
    return(identical(sort(a$seqs), sort(b$seqs)))
  }
  # size: a SNaPshot peak moves with the product length and the extended base; a
  # Sanger read also moves with the internal sequence
  if (isTRUE(a$snapshot) && isTRUE(b$snapshot)) {
    return(identical(sort(a$widths), sort(b$widths)) && identical(a$base, b$base))
  }
  identical(sort(a$widths), sort(b$widths)) && identical(sort(a$seqs), sort(b$seqs))
}

#' The allele a haplotype table says this carrier has
#' @keywords internal
#' @noRd
layer_haplotype_allele <- function(h, snp) {
  at <- h[as.integer(h$pos) == as.integer(snp$pos[[1L]]), , drop = FALSE]
  if (!nrow(at)) {
    return("REF")
  }
  if (any(toupper(as.character(at$alt)) == toupper(as.character(snp$alt[[1L]])))) {
    return("ALT")
  }
  "REF"
}

#' The scheme a designed marker belongs to
#'
#' Some chemists (CAPS, HRM, Sanger) do not write `$scheme` on the object; their
#' class carries the id.  A `marker_assay` without a scheme is the KASP family.
#' @keywords internal
#' @noRd
marker_scheme_of <- function(marker) {
  sc <- marker$scheme
  if (!is.null(sc) && length(sc) == 1L && !is.na(sc) && nzchar(sc)) {
    return(as.character(sc))
  }
  cls <- class(marker)
  cand <- sub("^marker_", "", cls[startsWith(cls, "marker_")])
  cand <- cand[cand %in% marker_schemes()$scheme]
  if (length(cand)) {
    return(cand[[1L]])
  }
  if (system_kasp_like(marker)) {
    return("kasp")
  }
  NULL
}

#' The efficiency screen: the designer owns the objective
#'
#' The KASP family folds the avoid set into `discrimination` and reads the
#' haplotype table while choosing the AS arm (ADR 0228), so re-scoring the
#' selected arm here would only restate the designer.  The one case the
#' designer cannot see is a second copy carrying the *same* ALT base at the
#' target: `plan_target_avoid()` drops that row as `self` before the objective,
#' yet the assay cannot distinguish the copy either.  That row is the screen's
#' finding; every other row is the objective's.
#' @keywords internal
#' @noRd
layer_efficiency_screen <- function(plan, snp) {
  av <- plan$avoid
  skipped <- 0L
  avoid_tbl <- tibble::tibble(
    template = character(), passed = logical(), readout = character()
  )
  if (is.data.frame(av) && nrow(av)) {
    av <- tibble::as_tibble(av)
    if ("chrom" %in% names(av)) {
      same <- as.character(av$chrom) == as.character(snp$chrom[[1L]])
      skipped <- sum(!same)
      av <- av[same, , drop = FALSE]
    }
    av <- av[!is.na(av$pos) & !is.na(av$alt), , drop = FALSE]
    if (nrow(av)) {
      self <- as.integer(av$pos) == as.integer(snp$pos[[1L]]) &
        toupper(as.character(av$alt)) == toupper(as.character(snp$alt[[1L]]))
      avoid_tbl <- tibble::tibble(
        template = paste0(
          av$chrom %||% as.character(snp$chrom[[1L]]), ":", av$pos,
          " ", av$ref %||% "?", ">", av$alt
        ),
        passed = !self,
        readout = "efficiency (designer objective)"
      )
    }
  }
  hap_tbl <- tibble::tibble(
    haplotype = character(), expected = character(), readout = character(),
    passed = logical()
  )
  h <- plan$haplotypes
  if (is.data.frame(h) && nrow(h)) {
    h <- tibble::as_tibble(h)
    if ("chrom" %in% names(h)) {
      h <- h[as.character(h$chrom) == as.character(snp$chrom[[1L]]), , drop = FALSE]
    }
    if (nrow(h)) {
      ids <- unique(as.character(h$haplotype))
      hap_tbl <- tibble::tibble(
        haplotype = ids,
        expected = vapply(ids, function(id) {
          layer_haplotype_allele(h[as.character(h$haplotype) == id, , drop = FALSE], snp)
        }, character(1)),
        readout = "efficiency (designer objective)",
        passed = TRUE
      )
    }
  }
  list(
    mode = "efficiency", avoid = avoid_tbl, haplotypes = hap_tbl,
    avoid_skipped = as.integer(skipped),
    ok = !any(avoid_tbl$passed %in% FALSE)
  )
}

#' Screen one marker against the plan's avoid set and haplotypes
#' @keywords internal
#' @noRd
layer_screen <- function(marker, plan, snp) {
  scheme <- marker_scheme_of(marker)
  if (is.null(scheme)) {
    abort_msg("A {class(marker)[[1L]]} marker has no scheme; its avoid readout is unknown.")
  }
  mode <- scheme_avoid_mode(scheme)
  if (identical(mode, "efficiency")) {
    return(layer_efficiency_screen(plan, snp))
  }
  win <- layer_window(marker, plan$genome, snp)
  ref_read <- layer_readout(mode, marker, win$seq, win$snp_i, win$start)
  alt_seq <- layer_apply_variants(
    win$seq, win$start,
    tibble::tibble(pos = as.integer(snp$pos), ref = as.character(snp$ref), alt = as.character(snp$alt))
  )
  alt_read <- layer_readout(mode, marker, alt_seq, win$snp_i, win$start, protect = win$snp_i)

  av <- plan$avoid
  skipped <- 0L
  if (!is.null(av) && nrow(av)) {
    av <- tibble::as_tibble(av)
    if ("chrom" %in% names(av)) {
      same <- as.character(av$chrom) == as.character(snp$chrom[[1L]])
      skipped <- sum(!same)
      av <- av[same, , drop = FALSE]
    }
    av <- av[!is.na(av$pos) & !is.na(av$alt), , drop = FALSE]
  }
  avoid_tbl <- tibble::tibble(
    template = character(), passed = logical(), readout = character()
  )
  if (!is.null(av) && nrow(av)) {
    rows <- lapply(seq_len(nrow(av)), function(i) {
      one <- layer_apply_variants(win$seq, win$start, av[i, , drop = FALSE])
      protect <- as.integer(av$pos[[i]]) - win$start + 1L
      rd <- layer_readout(mode, marker, one, win$snp_i, win$start, protect = protect)
      same_as_alt <- layer_same_readout(rd, alt_read)
      label <- paste0(
        av$chrom[[i]] %||% as.character(snp$chrom[[1L]]), ":",
        av$pos[[i]], " ", av$ref[[i]] %||% "?", ">", av$alt[[i]]
      )
      tibble::tibble(
        template = label,
        passed = if (is.na(same_as_alt)) NA else !same_as_alt,
        readout = mode
      )
    })
    avoid_tbl <- purrr::list_rbind(rows)
  }

  hap_tbl <- tibble::tibble(
    haplotype = character(), expected = character(), readout = character(),
    passed = logical()
  )
  h <- plan$haplotypes
  if (is.data.frame(h) && nrow(h)) {
    h <- tibble::as_tibble(h)
    if ("chrom" %in% names(h)) {
      h <- h[as.character(h$chrom) == as.character(snp$chrom[[1L]]), , drop = FALSE]
    }
    if (nrow(h)) {
      ids <- unique(as.character(h$haplotype))
      hap_tbl <- purrr::list_rbind(lapply(ids, function(id) {
        rows <- h[as.character(h$haplotype) == id, , drop = FALSE]
        expected <- layer_haplotype_allele(rows, snp)
        one <- layer_apply_variants(win$seq, win$start, rows)
        protect <- as.integer(rows$pos) - win$start + 1L
        rd <- layer_readout(mode, marker, one, win$snp_i, win$start, protect = protect)
        wrong <- if (identical(expected, "ALT")) ref_read else alt_read
        same_as_wrong <- layer_same_readout(rd, wrong)
        tibble::tibble(
          haplotype = id, expected = expected, readout = mode,
          passed = if (is.na(same_as_wrong)) NA else !same_as_wrong
        )
      }))
    }
  }

  list(
    mode = mode, avoid = avoid_tbl, haplotypes = hap_tbl,
    avoid_skipped = as.integer(skipped),
    ok = !any(avoid_tbl$passed %in% FALSE) && !any(hap_tbl$passed %in% FALSE)
  )
}

#' Apply the layer screen to one designed marker
#'
#' Records the mode, the screen table, and the rows that failed; a failed avoid
#' or haplotype moves the marker's verdict to `"fail"` so `solve_one()` walks on
#' instead of returning a false positive.  An `NA` readout (an absent engine) is
#' `unknown`, not a pass.
#' @keywords internal
#' @noRd
apply_layer_screen <- function(marker, plan, snp = marker$snp) {
  if (is.null(marker) || !is_target_designable(marker) || is.null(plan$genome)) {
    return(marker)
  }
  has_avoid <- !is.null(plan$avoid) && nrow(plan$avoid) > 0L
  has_hap <- is.data.frame(plan$haplotypes) && nrow(plan$haplotypes) > 0L
  scheme <- marker_scheme_of(marker)
  if (is.null(scheme)) {
    marker$avoid_unrepresented <- structure(
      list(represented = FALSE, class = class(marker)[[1L]]),
      class = "marker_unrepresented_input"
    )
    return(marker)
  }
  marker$avoid_mode <- scheme_avoid_mode(scheme)
  if (!has_avoid && !has_hap) {
    return(marker)
  }
  out <- layer_screen(marker, plan, snp)
  marker$avoid_used <- TRUE
  marker$layer_screen <- out
  if (has_avoid) marker$avoid <- plan$avoid
  if (has_hap && is.null(marker$haplotypes)) marker$haplotypes <- plan$haplotypes
  marker$avoid_hits <- out$avoid[!is.na(out$avoid$passed) & !out$avoid$passed, , drop = FALSE]
  marker$layer_haplotype_hits <- out$haplotypes[
    !is.na(out$haplotypes$passed) & !out$haplotypes$passed, ,
    drop = FALSE
  ]
  bad_avoid <- nrow(marker$avoid_hits)
  bad_hap <- nrow(marker$layer_haplotype_hits)
  if (bad_avoid || bad_hap) {
    marker$verdict <- "fail"
    marker$layer_note <- paste0(
      "layer screen (", out$mode, "): ",
      bad_avoid, " avoid template(s) not distinguished, ",
      bad_hap, " haplotype(s) read as the wrong allele"
    )
  }
  marker
}

#' Attach the plan's haplotype table to a chemistry that did not take it
#'
#' The designers that accept `haplotypes` use it in selection; the rest carry
#' the table so the layer screen and the population track read it.  A failure to
#' attach is recorded, never dropped.
#' @keywords internal
#' @noRd
attach_plan_haplotypes <- function(marker, plan, snp = marker$snp) {
  if (is.null(marker) || !is_target_designable(marker)) {
    return(marker)
  }
  if (!is.data.frame(plan$haplotypes) || !nrow(plan$haplotypes)) {
    return(marker)
  }
  if (!is.null(marker$haplotypes)) {
    return(marker)
  }
  tryCatch(
    marker_attach_haplotypes(marker, plan$haplotypes, snp),
    error = function(e) {
      marker$haplotype_unrepresented <- structure(
        list(represented = FALSE, reason = conditionMessage(e)),
        class = "marker_unrepresented_input"
      )
      marker
    }
  )
}
