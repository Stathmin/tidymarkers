# =============================================================================
#  marker_haplotypes.R  --  haplotype-aware targets (frequencies + co-segregation)
# =============================================================================
#  A tidy variant table says "there is a variant at this position".  A haplotype
#  table says "this *combination* of alleles travels together, and at this
#  frequency" - which is what actually decides whether a primer binds one
#  haplotype and not another.
#
#  Input shape (`haplotypes=` of assemble_kasp_assay()):
#    tibble(haplotype, freq, chrom, pos, ref, alt), one row per variant a
#    haplotype carries; a row at the target position marks an ALT carrier, and a
#    haplotype with no such row carries REF there.  `freq` is the population
#    frequency of that haplotype.
#
#  From it we derive (a) per-position weighted frequencies (the `pop_freq`
#  column the footprint load already understands), (b) co-segregating positions
#  (baked into the ALT primer via `linked=`), and (c) which primer each haplotype
#  is expected to bind, for the output.
# =============================================================================

#' Normalise and validate a haplotype table
#' @keywords internal
#' @noRd
normalise_haplotypes <- function(haplotypes) {
  need_cols(
    haplotypes, c("haplotype", "freq", "chrom", "pos", "ref", "alt"),
    arg = "haplotypes"
  )
  raw_pos <- tibble::as_tibble(haplotypes)$pos
  raw_freq <- tibble::as_tibble(haplotypes)$freq
  # `as.numeric()` warns on a share it cannot parse; the spelling check below
  # names that row, so the coercion's own warning would only repeat it.
  cast_freq <- suppressWarnings(as.numeric(raw_freq))
  h <- tibble::as_tibble(haplotypes) |>
    dplyr::transmute(
      haplotype = as.character(.data$haplotype),
      freq = cast_freq,
      chrom = as.character(.data$chrom),
      pos = as.integer(.data$pos),
      ref = toupper(as.character(.data$ref)),
      alt = toupper(as.character(.data$alt))
    )
  known <- !is.na(h$freq) & is.finite(h$freq) & h$freq >= 0 & h$freq <= 1
  if (any(is.nan(h$freq) | (!is.na(h$freq) & !known))) {
    abort_msg("`freq` must be NA or one finite value in [0, 1] per haplotype.")
  }
  # The cast above already answers a value; it cannot answer a *spelling*.  A
  # factor column arrives as its integer code (`factor("0.4")` is 1, a share of
  # 100 %) and an unparseable share ("60%", "0,6") arrives as `NA`, which here
  # means "not measured".  Judge the cell the caller gave (ADR 0086/0129).
  misspelled <- bad_proportion(raw_freq) & !is.na(raw_freq)
  if (any(misspelled)) {
    i <- which(misspelled)[[1L]]
    got <- raw_freq[[i]]
    abort_msg(gettextf(
      "Haplotype row %d needs `freq` as NA or one proportion in [0, 1]; got %s %s.",
      i, class(got)[1L], format(got)
    ))
  }
  seen <- dplyr::filter(h, !is.na(.data$freq))
  # summarise() on zero rows still evaluates min(), which warns "no non-missing
  # arguments"; an all-NA column is a legitimate unmeasured frequency.
  bad <- if (nrow(seen)) {
    seen |>
      dplyr::summarise(lo = min(.data$freq), hi = max(.data$freq), .by = "haplotype") |>
      dplyr::filter(.data$lo != .data$hi)
  } else {
    seen
  }
  if (nrow(bad)) {
    abort_msg("`freq` must be one value in [0, 1] per haplotype.")
  }
  loci_bad <- is.na(h$chrom) | !nzchar(h$chrom) | bad_position(raw_pos)
  if (any(loci_bad)) {
    i <- which(loci_bad)[[1L]]
    abort_msg(gettextf(
      "Haplotype row %d needs a chromosome and a positive integer `pos`.", i
    ))
  }
  allele_bad <- is.na(h$ref) | is.na(h$alt) |
    !grepl("^[ACGTN]+$", h$ref) | !grepl("^[ACGTN]+$", h$alt)
  if (any(allele_bad)) {
    i <- which(allele_bad)[[1L]]
    abort_msg(gettextf(
      "Haplotype row %d needs DNA alleles in `ref` and `alt` (ACGTN).", i
    ))
  }
  h
}

#' Derive per-position frequencies and co-segregation from haplotypes
#'
#' Also reports which haplotypes carry the ALT allele at the target.
#' @keywords internal
#' @noRd
haplotype_target_alts <- function(snp) {
  alts <- c(
    as.character(unlist(snp$alt)),
    if ("alt2" %in% names(snp)) as.character(snp$alt2) else character(0)
  )
  alts <- toupper(alts[!is.na(alts) & nzchar(alts)])
  ref <- toupper(as.character(snp$ref)[1L])
  unique(setdiff(alts, ref))
}

haplotype_alt_haps <- function(h, snp) {
  alts <- haplotype_target_alts(snp)
  target <- h[h$pos == snp$pos, , drop = FALSE]
  if (!nrow(target)) {
    return(character(0))
  }
  unique(as.character(target$haplotype[toupper(as.character(target$alt)) %in% alts]))
}

# A population table can carry several chromosomes; a target's haplotypes are
# the ones on its own chromosome (haplotype ids and allele frequencies are
# per-chromosome, so mixing chromosomes would pool unrelated frequencies).
haplotypes_on_snp <- function(h, snp) {
  h[h$chrom == as.character(snp$chrom[[1L]]), , drop = FALSE]
}

haplotype_variants <- function(haplotypes, snp) {
  h <- haplotypes_on_snp(normalise_haplotypes(haplotypes), snp)
  freqs <- h |>
    dplyr::distinct(.data$haplotype, .data$freq) |>
    tibble::deframe()
  all_hap <- names(freqs)
  alt_hap <- haplotype_alt_haps(h, snp)

  v <- h[h$pos != snp$pos, , drop = FALSE]
  v$w <- unname(freqs[v$haplotype])
  agg <- v |>
    dplyr::group_by(.data$pos, .data$ref, .data$alt) |>
    dplyr::summarise(pop_freq = min(1, sum(.data$w)), .groups = "drop")
  variants <- tibble::tibble(
    chrom = snp$chrom, pos = agg$pos, ref = agg$ref, alt = agg$alt,
    pop_freq = agg$pop_freq, consequence = NA_character_
  )
  # each ALT haplotype's own co-segregating positions; `shared` marks the ones
  # carried by *every* ALT haplotype (the set a single ALT primer can bake)
  linked <- NULL
  if (length(alt_hap) && nrow(v)) {
    linked <- purrr::list_rbind(lapply(alt_hap, function(hp) {
      own <- v$pos[v$haplotype == hp]
      if (!length(own)) {
        return(NULL)
      }
      tibble::tibble(target = snp$pos, haplotype = hp, linked = own)
    }))
    # a bind of nothing answers a 0x0 table, never `NULL`; the documented
    # "no linked table" is `NULL`, and the 0x0 one has no `target`/`linked`
    # columns at all (ADR 0181)
    if (!nrow(linked)) {
      linked <- NULL
    } else {
      carrier_sets <- lapply(alt_hap, function(hp) v$pos[v$haplotype == hp])
      linked$shared <- vapply(linked$linked, function(pos) {
        all(vapply(carrier_sets, function(cs) pos %in% cs, logical(1)))
      }, logical(1))
    }
  }
  list(
    variants = variants, linked = linked, haplotypes = h,
    alt = alt_hap, ref = setdiff(all_hap, alt_hap), freqs = freqs
  )
}

#' Group haplotypes by the alleles within a window around the target
#'
#' Two haplotypes that carry the *same* alleles around the target are the same
#' primer template: one ALT primer can bind both.  This groups a tidy haplotype
#' table by each haplotype's own variants within `window` bp of the target (either
#' side), so a designer designs one primer per *group* rather than one per
#' haplotype.  Chemistry-agnostic - it is the primer-template equivalence any
#' scheme (KASP, lax, indel, ...) can key on.
#' @param haplotypes a tidy haplotype table (`haplotype`, `freq`, `chrom`, `pos`,
#'   `ref`, `alt`).
#' @param snp one-row target (`pos`).
#' @param window half-width (bp) of the primer window around the target, as one
#'   positive whole number; `NULL` uses the longest KASP AS primer
#'   (`KASP_AS_LENGTHS`).
#' @return a tibble `haplotype`, `group` (the group's allele signature).
#' @examples
#' snp <- marker_example("SNP")[1, c("chrom", "pos", "ref", "alt")]
#' # one flanking variant per haplotype, 5 bp from the target; H1 carries the
#' # target ALT, H2 does not, so the two primer templates differ
#' haplotypes <- dplyr::bind_rows(
#'   tibble::tibble(
#'     haplotype = c("H1", "H1"), freq = 0.6, chrom = snp$chrom,
#'     pos = c(snp$pos - 13L, snp$pos), ref = c("A", snp$ref),
#'     alt = c("G", snp$alt)
#'   ),
#'   tibble::tibble(
#'     haplotype = c("H2", "H2"), freq = 0.4, chrom = snp$chrom,
#'     pos = c(snp$pos - 13L, snp$pos), ref = c("A", snp$ref),
#'     alt = c("C", "A")
#'   )
#' )
#' haplotype_groups(haplotypes, snp)
#' @family haplotypes
#' @export
haplotype_groups <- function(haplotypes, snp, window = NULL) {
  h <- haplotypes_on_snp(normalise_haplotypes(haplotypes), snp)
  # The half-width was compared raw: `NA` made every signature `NA:NA:NA`, a
  # vector was recycled per table row, and `0`/`-5` left no flanking base at
  # all, so distinct templates read as one group (ADR 0103).
  window <- check_scan_radius(window %||% max(KASP_AS_LENGTHS), "window", min = 1L)
  hp <- unique(h$haplotype)
  sig <- vapply(hp, function(x) {
    hap_signature(h, x, snp, snp$pos - window, snp$pos + window)
  }, character(1))
  tibble::tibble(haplotype = hp, group = sig)
}

#' A haplotype's own variants (`pos:ref:alt`) within a reference span
#'
#' The primer-template signature: two haplotypes with the same signature over a
#' primer's footprint are bound by the same primer.  The target base itself is
#' excluded (every ALT haplotype carries it).
#' @keywords internal
#' @noRd
hap_signature <- function(h, haplotype, snp, a, b) {
  d <- h[h$haplotype == haplotype & h$pos != snp$pos & h$pos >= a & h$pos <= b, , drop = FALSE]
  paste(sort(paste(d$pos, d$ref, d$alt, sep = ":")), collapse = ";")
}

#' Does a haplotype match a primer's template over a footprint?
#'
#' The one definition of "this haplotype is bound": its own variants over the
#' footprint equal the template's (`hap_signature()`), so a reference-template
#' primer (`template_sig = ""`) binds a haplotype only if it carries nothing
#' there.
#' @keywords internal
#' @noRd
binds_footprint <- function(h, haplotype, snp, a, b, template_sig) {
  identical(hap_signature(h, haplotype, snp, a, b), template_sig)
}

#' The template signature a baked linked set produces over a footprint
#'
#' The counterpart of `hap_signature()` for a primer that is *not* reference-based:
#' a primer carrying baked linked alleles matches only haplotypes whose footprint
#' signature equals theirs.  Coordinates are the haplotype table's own.
#' @keywords internal
#' @noRd
linked_template_sig <- function(h, positions, a, b) {
  p <- as.integer(positions)
  p <- p[!is.na(p) & p >= a & p <= b]
  if (!length(p)) {
    return("")
  }
  d <- h[h$pos %in% p, c("pos", "ref", "alt"), drop = FALSE]
  d <- d[!duplicated(d), , drop = FALSE]
  paste(sort(paste(d$pos, d$ref, d$alt, sep = ":")), collapse = ";")
}

#' The primer footprint of a designed marker (`NULL` when it has none)
#'
#' The span a marker's allele-specific primer covers, so the haplotype cover can
#' be merged by footprint.  Extend by adding methods for other chemistries.
#' @param marker a designed marker.
#' @param ... unused.
#' @return an integer vector `c(start, end)` in reference coordinates, or `NULL`.
#' @keywords internal
#' @noRd
marker_as_footprint <- function(marker, ...) UseMethod("marker_as_footprint")

#' @export
marker_as_footprint.default <- function(marker, ...) NULL

#' @export
marker_as_footprint.marker_assay <- function(marker, ...) {
  aa <- marker$assay[1L, ]
  as.integer(c(aa$as_start, aa$as_end))
}

#' Design one ALT primer per primer-window group, merging by footprint
#'
#' The shared two-pass engine for **per-haplotype** design (used by
#' the lax KASP preset, and available to any scheme whose ALT primer binds a
#' footprint).  First it groups the ALT haplotypes by the alleles in the primer
#' window ([haplotype_groups()]) and designs one marker per group with `design`;
#' then it merges by *footprint* - a design covers every haplotype whose variants
#' under its footprint match `binds_footprint()` - and greedily keeps the fewest
#' designs that cover every ALT haplotype.  So haplotypes that differ only
#' *outside* a primer share it.
#' @param haplotypes a tidy haplotype table.
#' @param snp one-row target.
#' @param design `function(haplotype)` returning a designed marker (or `NULL`);
#'   `haplotype` is the group representative's name.
#' @param window half-width (bp) of the primer window; `NULL` = the longest KASP
#'   AS primer (see [haplotype_groups()]).
#' @return a list: `groups` (tibble `haplotype`, `group`, `design` - one row per
#'   ALT haplotype, `design` `NULL` when nothing covers it), `designs` (the kept
#'   designs) and `uncovered` (haplotypes no design covers).
#' @examples
#' #  haplotype_cover.Rd  --  one ALT primer per primer-window group
#' #  Run:  example("haplotype_cover")
#' \dontrun{
#' genome <- ath_genome()
#' snp <- marker_example("SNP")[1, c("chrom", "pos", "ref", "alt")]
#' # the target ALT plus one flanking variant per haplotype: two primer templates
#' haplotypes <- dplyr::bind_rows(
#'   tibble::tibble(
#'     haplotype = c("H1", "H1"), freq = 0.6, chrom = snp$chrom,
#'     pos = c(snp$pos - 13L, snp$pos), ref = c("A", snp$ref),
#'     alt = c("G", snp$alt)
#'   ),
#'   tibble::tibble(
#'     haplotype = c("H2", "H2"), freq = 0.4, chrom = snp$chrom,
#'     pos = c(snp$pos - 13L, snp$pos), ref = c("A", snp$ref),
#'     alt = c("C", "A")
#'   )
#' )
#' haplotype_cover(haplotypes, snp, function(hp) {
#'   lax <- marker_solve(
#'     marker_plan(genome) + marker_targets(snp) +
#'       marker_context(haplotypes = dplyr::filter(haplotypes, haplotype == hp)) +
#'       marker_tech(schemes = "kasp", preset = "lax"),
#'     progress = FALSE
#'   )$report$marker[[1]]
#'   lax$base # the engine keys on the design's AS footprint
#' })
#' }
#' @family haplotypes
#' @export
haplotype_cover <- function(haplotypes, snp, design, window = NULL) {
  h <- haplotypes_on_snp(normalise_haplotypes(haplotypes), snp)
  alt_hap <- haplotype_alt_haps(h, snp)
  empty <- tibble::tibble(haplotype = character(), group = character(), design = list())
  if (!length(alt_hap)) {
    return(list(groups = empty, designs = list(), uncovered = character()))
  }
  hg <- haplotype_groups(h, snp, window = window)
  hg <- hg[hg$haplotype %in% alt_hap, , drop = FALSE]
  reps <- split(hg$haplotype, hg$group)
  cand <- purrr::map(unname(reps), function(x) {
    d <- design(x[1L])
    fp <- marker_as_footprint(d)
    if (is.null(d) || is.null(fp)) NULL else list(rep = x[1L], design = d, fp = fp)
  })
  cand <- cand[!vapply(cand, is.null, logical(1))]
  if (!length(cand)) {
    return(list(
      groups = tibble::tibble(
        haplotype = alt_hap,
        group = NA_character_,
        design = vector("list", length(alt_hap))
      ),
      designs = list(), uncovered = alt_hap
    ))
  }
  cov <- purrr::map(cand, function(cc) {
    alt_hap[vapply(alt_hap, function(hp) {
      binds_footprint(h, hp, snp, cc$fp[1L], cc$fp[2L], hap_signature(h, cc$rep, snp, cc$fp[1L], cc$fp[2L]))
    }, logical(1))]
  })
  # greedy set cover: keep the fewest designs that cover every ALT haplotype
  left <- alt_hap
  pick <- integer(0)
  while (length(left)) {
    gain <- vapply(cov, function(x) length(intersect(x, left)), integer(1))
    if (all(gain == 0L)) break
    k <- which.max(gain)
    pick <- c(pick, k)
    left <- setdiff(left, cov[[k]])
  }
  sig <- vapply(cand, function(cc) hap_signature(h, cc$rep, snp, cc$fp[1L], cc$fp[2L]), character(1))
  which_k <- vapply(alt_hap, function(hp) {
    for (k in pick) {
      if (hp %in% cov[[k]]) {
        return(k)
      }
    }
    NA_integer_
  }, integer(1))
  list(
    groups = tibble::tibble(
      haplotype = alt_hap,
      group = dplyr::if_else(is.na(which_k), NA_character_, sig[which_k]),
      design = lapply(which_k, function(k) if (is.na(k)) NULL else cand[[k]]$design)
    ),
    designs = cand[pick],
    uncovered = alt_hap[is.na(which_k)]
  )
}

#' Which primer each haplotype is expected to bind
#'
#' For every haplotype: its allele at the target (REF/ALT), the AS primer that
#' matches it, and how many of the haplotype's own variants sit under that
#' primer's footprint *and are not baked into it* (which would disrupt binding).
#' `binds` is `TRUE` when the haplotype's footprint signature equals the primer's
#' template (`binds_footprint()`) - the one definition used everywhere: the REF
#' primer's template is the reference, and the ALT primer's is the reference plus
#' the `alt_baked` linked set.
#' @keywords internal
#' @noRd
haplotype_hits <- function(haplotypes, snp, as_start, as_end, alt_hap = character(0),
                           alt_start = NULL, alt_end = NULL, alt_baked = integer(0)) {
  h <- haplotypes_on_snp(normalise_haplotypes(haplotypes), snp)
  alt_start <- alt_start %||% as_start
  alt_end <- alt_end %||% as_end
  alt_sig <- linked_template_sig(h, alt_baked, alt_start, alt_end)
  freqs <- h |>
    dplyr::distinct(.data$haplotype, .data$freq) |>
    tibble::deframe()
  target_rows <- h[h$pos == snp$pos, , drop = FALSE]
  target_allele <- function(nm) {
    at <- target_rows[as.character(target_rows$haplotype) == nm, , drop = FALSE]
    if (nrow(at)) as.character(at$alt[[1L]]) else as.character(snp$ref[[1L]])
  }
  purrr::imap(freqs, function(f, nm) {
    carries_alt <- nm %in% alt_hap
    a <- if (carries_alt) alt_start else as_start
    b <- if (carries_alt) alt_end else as_end
    own <- h$pos[h$haplotype == nm & h$pos != snp$pos]
    if (carries_alt && length(alt_baked)) own <- setdiff(own, alt_baked)
    tibble::tibble(
      haplotype = nm, freq = f,
      target_allele = target_allele(nm),
      primer = if (carries_alt) "AS_alt" else "AS_ref",
      n_variants = length(own),
      footprint_variants = count_variants_in(IRanges::IRanges(a, b), own),
      binds = binds_footprint(h, nm, snp, a, b, if (carries_alt) alt_sig else "")
    )
  }) |>
    purrr::list_rbind()
}

#' Attach known population haplotypes to any designed marker
#'
#' This is the population layer, independent of chemistry: a marker can carry
#' the haplotypes and their frequencies even when its design engine does not use
#' them (e.g. CAPS, TaqMan).  The attached table drives the generic haplotype
#' track in `plot_marker_map()` and the population rows in the check column;
#' haplotype-aware engines such as the lax KASP preset additionally use it for
#' primer selection.
#' @param marker a designed marker object.
#' @param haplotypes tidy table (`haplotype`, `freq`, `chrom`, `pos`, `ref`,
#'   `alt`).
#' @param snp the target row; defaults to the marker's own `$snp`.
#' @param min_alt_freq population-frequency floor for the check column.
#' @return the marker with `$haplotypes` and `$population` attached.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' plan <- marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "caps")
#' marker <- marker_solve(plan, flank = 250, progress = FALSE)$report$marker[[1]]
#' # one row per variant per haplotype; `freq` is the haplotype's frequency
#' haplotypes <- dplyr::bind_rows(
#'   tibble::tibble(
#'     haplotype = "H1", freq = 0.6, chrom = loci$chrom[1],
#'     pos = loci$pos[1], ref = loci$ref[1], alt = loci$alt[1]
#'   ),
#'   tibble::tibble(
#'     haplotype = "H2", freq = 0.4, chrom = loci$chrom[1],
#'     pos = loci$pos[1] - 13L, ref = "A", alt = "G"
#'   )
#' )
#' marker_attach_haplotypes(marker, haplotypes, loci[1, ])$population
#' @family haplotypes
#' @export
marker_attach_haplotypes <- function(marker, haplotypes, snp = marker$snp,
                                     min_alt_freq = 0.01) {
  min_alt_freq <- check_proportion(min_alt_freq, "min_alt_freq")
  if (is.null(snp) || !nrow(snp)) {
    abort_msg("The marker has no `snp` row to anchor haplotypes.")
  }
  h <- haplotypes_on_snp(normalise_haplotypes(haplotypes), snp)
  alt <- unique(h$haplotype[h$pos == snp$pos & h$alt == snp$alt])
  freqs <- dplyr::distinct(h, .data$haplotype, .data$freq)
  # No `na.rm`: a share one carrier haplotype does not carry is not zero, so a
  # partially measured ALT frequency is unknown (`NA`), not the measured part
  # presented as the whole (ADR 0131).  A target with no ALT haplotype still
  # sums the empty vector to `0` - the site really is monomorphic.
  alt_freq <- sum(freqs$freq[freqs$haplotype %in% alt])
  if (is.null(marker$haplotypes)) {
    marker$haplotypes <- h
  }
  marker$population <- tibble::tibble(
    alt_freq = as.numeric(alt_freq), ref_freq = 1 - alt_freq,
    n_haplotypes = nrow(freqs), n_alt_haplotypes = length(alt),
    min_alt_freq = min_alt_freq
  )
  marker_population_warnings(marker)
  marker
}

# Population-aware warnings shared by all chemistries.  These are warnings, not
# gates: the design engines remain reference-based unless they explicitly accept
# haplotypes (KASP/lax).
marker_population_warnings <- function(marker) {
  pop <- marker$population
  if (is.null(pop) || !nrow(pop)) {
    return(invisible(NULL))
  }
  thr <- pop$min_alt_freq[1L] %||% 0.01
  if (is.finite(pop$alt_freq[1L]) && pop$alt_freq[1L] < thr) {
    msg <- gettext(
      "Target ALT frequency is %s%% (< %s%%); this marker may be monomorphic/rare in the supplied population."
    )
    cli::cli_warn(sprintf(msg, round(100 * pop$alt_freq[1L], 1), round(100 * thr, 1)))
  }
  h <- marker$haplotypes
  if (is.null(h) || !nrow(h)) {
    return(invisible(NULL))
  }
  site <- marker$site
  if (inherits(marker, "marker_caps") && !is.null(site) && !anyNA(c(site$start[1L], site$end[1L]))) {
    extra <- h[
      h$pos >= site$start[1L] & h$pos <= site$end[1L] & h$pos != marker$snp$pos[1L], ,
      drop = FALSE
    ]
    if (nrow(extra)) {
      msg <- gettext(
        "CAPS recognition site carries %d extra population variant(s); site conservation/frequency is not guaranteed."
      )
      cli::cli_warn(sprintf(msg, nrow(extra)))
    }
  }
  if (inherits(marker, "marker_crispr") && "guide_start" %in% names(marker)) {
    lo <- marker$guide_start[1L]
    hi <- marker$guide_end[1L]
    if (!is.na(marker$pam[1L] %||% NA_character_)) {
      lo <- min(lo, marker$guide_start[1L] - 4L)
      hi <- max(hi, marker$guide_start[1L] - 1L)
    }
    extra <- h[h$pos >= lo & h$pos <= hi & h$pos != marker$snp$pos[1L], , drop = FALSE]
    if (nrow(extra)) {
      warn_msg(
        "CRISPR guide/PAM region carries {nrow(extra)} extra population variant(s);",
        "conservation is not guaranteed."
      )
    }
  }
  invisible(NULL)
}

#' The dosage / copy-number axis, separate from allele frequency
#'
#' A dosage is not a frequency.  Half the copies of a decaploid is 5 of 10, of a
#' diploid 1 of 2, and a homoeolog sum reads as one allele at frequency 1: the
#' same `0.5` in `pop_freq` means different genotypes, so the two cannot share a
#' column (Z6.2).  This is the axis on its own.  No dosage engine is wired in
#' yet, so the honest answer is `"unknown"` - never a frequency standing in for
#' a copy number.  `fitPoly` (a Suggests, Z10.2) is what would move it.
#'
#' The panel's ploidy, when the caller declares one, is reported as `ploidy` so a
#' later engine scales its mixture classes by it (`ploidy + 1` classes for one
#' biallelic SNP).  Ploidy alone yields no dose: the number of copies still needs
#' the clustered signal, so a formula built from `alt_freq * ploidy` would be the
#' frequency laundering this axis exists to stop.
#'
#' A dosage is only first class when the caller supplies one per marker: a single
#' finite `$dosage` (copies of ALT) is reported as `"reported"`, and everything
#' else stays `"unknown"`.  Nothing here estimates a dose, and `fitPoly` (a
#' Suggests) is never called - no fitting implementation is wired in.
#' @param marker a marker with `$population`; `$ploidy` (a declared ploidy
#'   string, e.g. `"decaploid"`) is optional and never a dosage by itself;
#'   `$dosage` is an optional per-marker copy number from a real genotyping call.
#' @return a list: `status` (`"reported"` / `"unknown"`), `engine` (`NA` until
#'   an engine is wired), `ploidy`, `dosage` (the supplied copy number or `NA`),
#'   `note`.
#' @keywords internal
#' @noRd
marker_dosage <- function(marker) {
  dose <- suppressWarnings(as.numeric(marker$dosage %||% NA_real_))
  reported <- length(dose) == 1L && is.finite(dose)
  list(
    status = if (reported) "reported" else "unknown",
    engine = NA_character_,
    ploidy = if (length(marker$ploidy) && !is.na(marker$ploidy[1L])) {
      as.character(marker$ploidy[1L])
    } else {
      NA_character_
    },
    dosage = if (reported) dose else NA_real_,
    note = if (reported) {
      gettext("dosage supplied by the caller (copies of ALT); not estimated here")
    } else {
      gettext(
        "allele dosage / copy number is not modelled; a polyploid mixture needs fitPoly (Z10.2)"
      )
    }
  )
}

#' Population-frequency and haplotype-coverage rows for the check column
#'
#' The dosage axis is not one of these rows (see `marker_dosage()`): it is a field
#' of the marker and its own gate row (`marker_dosage_gate()`), so the acceptance
#' gate never grades a copy number with a frequency rule.  The `dosage`
#' attribute is kept for older callers.
#' @param marker a marker with `$population` (see `marker_attach_haplotypes()`).
#' @param min_alt_freq override the marker's frequency floor.
#' @return a tibble (`level`, `name`, `status`, `value`) carrying a `dosage`
#'   attribute, or an empty tibble.
#' @keywords internal
#' @noRd
marker_population_checks <- function(marker, min_alt_freq = NULL) {
  pop <- marker$population
  if (is.null(pop) || !nrow(pop)) {
    return(tibble::tibble())
  }
  thr <- if (is.null(min_alt_freq)) {
    pop$min_alt_freq[1L] %||% 0.01
  } else {
    check_proportion(min_alt_freq, "min_alt_freq")
  }
  out <- tibble::tibble(
    level = "site",
    name = c("ALT freq", "haplotypes", "ALT haplotypes"),
    status = c(
      if (is.finite(pop$alt_freq[1L]) && pop$alt_freq[1L] >= thr) "ok" else "broken",
      "ok", "ok"
    ),
    value = c(
      # an ALT frequency nobody fully measured is unknown: the display
      # vocabulary spells that "-", and the gate grades it `unknown`
      if (is.finite(pop$alt_freq[1L])) sprintf("%.0f%%", 100 * pop$alt_freq[1L]) else "-",
      as.character(pop$n_haplotypes[1L]),
      as.character(pop$n_alt_haplotypes[1L])
    )
  )
  hits <- marker$haplotype_hits
  if (!is.null(hits) && nrow(hits) && "binds" %in% names(hits)) {
    # A haplotype the table does not describe has no weight, but an *unmeasured*
    # one is not a zero-weight haplotype: `na.rm = TRUE` on both sides of the
    # ratio read the covered part of the known population as the whole
    # population (one 5 % binder beside two unmeasured non-binders answered
    # "100%"), while `panel_footprint_dropout()` said `NA` for the same marker.
    # An unmeasured share or an unresolved binding makes the coverage unknown;
    # the display vocabulary spells that "-" and the gate grades it `unknown`,
    # never a pass (ADR 0130).
    cov <- if (anyNA(hits$freq) || anyNA(hits$binds)) {
      NA_real_
    } else {
      total <- sum(hits$freq)
      if (total > 0) sum(hits$freq[hits$binds]) / total else NA_real_
    }
    out <- dplyr::bind_rows(out, tibble::tibble(
      level = "site", name = "hap covered",
      status = if (is.finite(cov) && cov >= 0.95) "ok" else "broken",
      value = if (is.finite(cov)) sprintf("%.0f%%", 100 * cov) else "-"
    ))
  }
  structure(out, dosage = marker_dosage(marker))
}
