# =============================================================================
#  marker_region.R  --  a region as a target, and the haplotype -> signal table
# =============================================================================
#  Roadmap Y2.1: a plan may name a *region* instead of a single site.  The
#  region is not a hard-coded list of sites: at solve time it expands to every
#  variant the context places inside it, so the solver still walks sites x
#  chemistries and picks one.  A variant outside the block never becomes a
#  target - that is the whole point of the boundary.
#
#  Linkage is only trustworthy inside a phased block, so the result carries a
#  haplotype -> signal table with an explicit `within_phased_block` flag rather
#  than implying that a marker explains everything in the region.
# =============================================================================

#' Normalise a region to one `chrom`/`start`/`end` row per interval (internal)
#'
#' Accepts a `GRanges` of any length, or a data frame / list with `chrom`,
#' `start` and `end` (1-based, closed, as everywhere in the package).  A region
#' may name several intervals on several chromosomes: a homoeolog set is one
#' search declaration, not one chromosome (ADR 0230).
#' @keywords internal
#' @noRd
normalise_region <- function(region) {
  if (inherits(region, "GRanges")) {
    if (!length(region)) {
      abort_msg("`region` must name at least one interval.")
    }
    out <- tibble::tibble(
      chrom = as.character(GenomicRanges::seqnames(region)),
      start = as.integer(GenomicRanges::start(region)),
      end = as.integer(GenomicRanges::end(region))
    )
  } else if (is.data.frame(region) || is.list(region)) {
    x <- tibble::as_tibble(region)
    need_cols(x, c("chrom", "start", "end"), arg = "region")
    if (!nrow(x)) {
      abort_msg("`region` must name at least one interval.")
    }
    # `as.integer(10.5)` is 10: a fractional bound would silently move the
    # region, so judge the spelling before the cast (ADR 0045/0068).
    bad <- bad_position(x$start) | bad_position(x$end)
    if (any(bad)) {
      j <- which(bad)[[1L]]
      abort_msg(gettextf(
        "`region` needs whole positive `start`/`end`; row %d is %s/%s.",
        j, format(x$start[[j]]), format(x$end[[j]])
      ))
    }
    out <- tibble::tibble(
      chrom = as.character(x$chrom),
      start = as.integer(x$start),
      end = as.integer(x$end)
    )
  } else {
    abort_msg(
      "`region` must be a GRanges or a data frame with `chrom`, `start`, `end`."
    )
  }
  bad <- anyNA(out$chrom) || anyNA(out$start) || anyNA(out$end) ||
    any(!nzchar(out$chrom)) || any(out$start < 1L) || any(out$end < out$start)
  if (bad) {
    abort_msg("`region` needs a chromosome and a valid 1-based start <= end.")
  }
  out
}

#' The variant context a region expands against (internal)
#' @keywords internal
#' @noRd
region_variants <- function(plan) {
  v <- plan$variants
  if (is.null(v) && !is.null(plan$haplotypes)) {
    v <- variants_from_haplotypes(normalise_haplotypes(plan$haplotypes))
  }
  if (is.null(v)) {
    abort_msg(
      "A `region` needs variant context; add marker_context(variants = ) or marker_context(haplotypes = )."
    )
  }
  v <- tibble::as_tibble(v)
  need_cols(v, c("chrom", "pos", "ref", "alt"), arg = "variant context")
  v[, c("chrom", "pos", "ref", "alt")]
}

#' Expand a plan's region to the targets inside it (internal)
#'
#' One target per distinct variant in any of the (1-based, closed) intervals,
#' labelled and typed as a region target.  A row whose `ref` equals its `alt`
#' is the reference allele, not a variant: the allele table carries it so the
#' system can name it, but it cannot be a biallelic target (ADR 0230).
#' An empty block is an error, not an empty plan: a region the context cannot
#' fill cannot be designed.
#' @keywords internal
#' @noRd
region_targets <- function(plan) {
  reg <- plan$region
  v <- region_variants(plan)
  inside <- rep(FALSE, nrow(v))
  for (i in seq_len(nrow(reg))) {
    inside <- inside | (
      as.character(v$chrom) == as.character(reg$chrom[[i]]) &
        as.integer(v$pos) >= reg$start[[i]] &
        as.integer(v$pos) <= reg$end[[i]]
    )
  }
  v <- v[inside, , drop = FALSE]
  # a `ref == alt` row is the reference allele, and `check_target_loci()` would
  # refuse it: skip it here, where the reason is known, rather than letting the
  # row become a target and abort the whole region
  keep <- !is.na(v$ref) & !is.na(v$alt) & v$ref != v$alt
  v <- v[keep, , drop = FALSE]
  v <- dplyr::distinct(v, .data$chrom, .data$pos, .data$ref, .data$alt)
  if (!nrow(v)) {
    where <- paste0(reg$chrom, ":", reg$start, "-", reg$end, collapse = "; ")
    abort_msg(
      gettextf("No variant lies in any declared region (%s).", where),
      class = "marker_region_empty"
    )
  }
  target_rows(
    chrom = v$chrom, pos = v$pos, ref = v$ref, alt = v$alt,
    data = NULL, type = "region", label = NULL
  )
}

#' The haplotype -> signal table of a solved region (internal)
#'
#' For every solved target, the allele each known haplotype carries and the
#' primer it is expected to bind; `signal` is the readout that follows.  A
#' marker that does not model haplotypes falls back to the target allele alone.
#' Every row says `within_phased_block = TRUE`: the context is a phased table,
#' so the statement holds inside the block and nowhere else (roadmap Y2.1).
#' @keywords internal
#' @noRd
region_signals <- function(plan, report) {
  h <- plan$haplotypes
  if (is.null(h) || !nrow(report)) {
    return(NULL)
  }
  h <- normalise_haplotypes(h)
  freqs <- h |>
    dplyr::distinct(.data$haplotype, .data$freq) |>
    tibble::deframe()
  ok <- report[report$ok, , drop = FALSE]
  if (!nrow(ok)) {
    return(NULL)
  }
  rows <- purrr::map(seq_len(nrow(ok)), function(i) {
    hits <- ok$marker[[i]]$haplotype_hits
    if (is.list(hits) && nrow(hits)) {
      return(tibble::tibble(
        target = as.character(ok$label[[i]]),
        haplotype = as.character(hits$haplotype),
        freq = as.numeric(hits$freq),
        target_allele = as.character(hits$target_allele),
        primer = as.character(hits$primer),
        binds = as.logical(hits$binds),
        signal = ifelse(hits$binds, as.character(hits$primer), "no_bind"),
        within_phased_block = TRUE
      ))
    }
    # a chemistry without a haplotype model: the target allele is the signal
    pos <- as.integer(ok$pos[[i]])
    alt <- as.character(ok$alt[[i]])
    carries <- vapply(
      names(freqs),
      function(hp) any(h$haplotype == hp & h$pos == pos & h$alt == alt),
      logical(1)
    )
    tibble::tibble(
      target = as.character(ok$label[[i]]),
      haplotype = names(freqs),
      freq = as.numeric(freqs),
      target_allele = ifelse(carries, "ALT", "REF"),
      primer = NA_character_,
      binds = NA,
      signal = ifelse(carries, "ALT", "REF"),
      within_phased_block = TRUE
    )
  })
  purrr::list_rbind(rows)
}
