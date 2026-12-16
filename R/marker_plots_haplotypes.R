# =============================================================================
#  marker_plots_haplotypes.R  --  haplotype context-group plot layer
# =============================================================================
#  Split out of marker_plots_map.R so each file stays within the package limit.
#  One compressed context-signature row per unique haplotype pattern, <=8 rows
#  displayed with a labelled remainder; small already-unique tables keep the
#  legacy one-row-per-haplotype path (the wheat KASP figure stays identical).
#  Every displayed row draws all context-window variants it carries as a
#  class-shaped mark (SNP, insertion, deletion, MNP, complex); the short S01..
#  label is reversible through marker$haplotype_signature_map / lookup.

HAPLOTYPE_VARIANT_SHAPE <- c(
  SNP = 21L, insertion = 24L, deletion = 25L,
  MNP = 23L, complex = 22L, target = 18L
)
HAPLOTYPE_VARIANT_FILL <- c(
  SNP = "#e6ab02", insertion = "#1b9e77", deletion = "#d95f02",
  MNP = "#7570b3", complex = "#666666", target = "#b2182b"
)

#' One haplotype label: the allele, its base at the target, then the arm
#'
#' A missing frequency is not data, so it prints nothing; a present one prints
#' beside the base.  The base is what discriminates, the frequency only weighs.
#' @keywords internal
#' @noRd
haplotype_label <- function(haplotype, base, freq, arm) {
  n <- length(haplotype)
  if (is.list(freq)) {
    freq <- vapply(freq, function(v) if (length(v)) as.numeric(v[[1L]]) else NA_real_, numeric(1))
  }
  if (length(freq) != n) {
    freq <- rep_len(freq, n)
  }
  extra <- vapply(seq_len(n), function(i) {
    f <- freq[[i]]
    if (is.na(f) || !is.finite(f)) "" else paste0(" (", round(f, 2), ")")
  }, character(1))
  glue::glue("{haplotype} {base}{extra} -> {arm}")
}

#' Compress a marker's haplotypes for the plot and report display rows
#' @keywords internal
#' @noRd
haplotype_plot_groups <- function(assay, span) {
  h <- assay$haplotypes
  if (is.null(h) || !nrow(h)) {
    return(NULL)
  }
  uniq <- unique(as.character(h$haplotype))
  has_groups <- is.data.frame(assay$haplotype_context_groups) &&
    nrow(assay$haplotype_context_groups) > 0L
  if (!has_groups && length(uniq) <= 8L) {
    return(list(legacy = TRUE, n = length(uniq), groups = NULL, display = NULL))
  }
  if (has_groups) {
    groups <- haplotype_context_labels(assay$haplotype_context_groups)
    has_display <- is.data.frame(assay$haplotype_context_display) &&
      nrow(assay$haplotype_context_display) > 0L
    display <- if (has_display) {
      haplotype_context_labels(assay$haplotype_context_display)
    } else {
      haplotype_context_display(groups, 8L)
    }
    window <- assay$haplotype_context_window %||%
      attr(groups, "window") %||% marker_context_span(assay, span)
    return(list(
      legacy = FALSE, n = nrow(display), groups = groups,
      display = display, window = window,
      measured = isTRUE(assay$haplotype_context_measured %||% attr(groups, "measured")),
      total = nrow(groups), variants = assay$variants %||% NULL
    ))
  }
  comp <- tryCatch(
    marker_haplotype_context(
      assay,
      span = span, sample_map = assay$sample_haplotypes,
      max_groups = 8L
    ),
    error = function(e) NULL
  )
  if (is.null(comp)) {
    return(list(legacy = TRUE, n = length(uniq), groups = NULL, display = NULL))
  }
  list(
    legacy = FALSE, n = nrow(comp$display), groups = comp$groups,
    display = comp$display, window = comp$window,
    measured = comp$measured, total = nrow(comp$groups),
    variants = assay$variants %||% NULL
  )
}

#' Number of rows the haplotype panel will draw (compressed)
#' @keywords internal
#' @noRd
haplotype_panel_rows <- function(assay, span) {
  pg <- haplotype_plot_groups(assay, span)
  if (is.null(pg)) 0L else as.integer(pg$n)
}

haplotype_group_label <- function(g) {
  bad_id <- !"signature_id" %in% names(g) ||
    is.na(g$signature_id[[1L]]) || !nzchar(as.character(g$signature_id[[1L]]))
  if (bad_id) {
    g <- haplotype_context_labels(g)
  }
  remainder <- "remainder" %in% names(g) && isTRUE(g$remainder[[1L]])
  id <- if (remainder) {
    as.character(g$signature[[1L]])
  } else {
    as.character(g$signature_id[[1L]])
  }
  base <- if (is.na(g$target_allele[[1L]])) "" else as.character(g$target_allele[[1L]])
  primer <- if (is.na(g$primer[[1L]]) || !nzchar(as.character(g$primer[[1L]]))) {
    ""
  } else {
    as.character(g$primer[[1L]])
  }
  freq <- suppressWarnings(as.numeric(g$freq[[1L]]))
  ftxt <- if (is.na(freq) || !is.finite(freq)) "" else sprintf("%.2f", freq)
  n_txt <- if (!is.na(g$n_samples[[1L]])) {
    paste0("n=", as.integer(g$n_samples[[1L]]))
  } else if (!is.na(g$n_sample_haplotypes[[1L]])) {
    paste0("n=", as.integer(g$n_sample_haplotypes[[1L]]), " haps")
  } else if (!is.na(g$n_haplotypes[[1L]])) {
    paste0("n=", as.integer(g$n_haplotypes[[1L]]), " haps")
  } else {
    ""
  }
  paste(Filter(nzchar, c(id, base, primer, ftxt, n_txt)), collapse = " ")
}

haplotype_signature_points <- function(g, y, target_pos, span) {
  has_variants <- "signature_variants" %in% names(g) &&
    is.data.frame(g$signature_variants[[1L]])
  vv <- if (has_variants) {
    g$signature_variants[[1L]]
  } else {
    haplotype_parse_signature(g$signature[[1L]])
  }
  if (!nrow(vv)) {
    return(NULL)
  }
  ok <- !(vv$is_target %in% TRUE) & vv$pos != target_pos &
    vv$pos >= span[[1L]] & vv$pos <= span[[2L]]
  if (!any(ok)) {
    return(NULL)
  }
  v <- vv[ok, , drop = FALSE]
  cls <- as.character(v$class)
  tibble::tibble(
    pos = as.integer(v$pos), ref = as.character(v$ref),
    alt = as.character(v$alt), class = cls,
    label = haplotype_variant_allele_label(v$ref, v$alt, cls),
    y = rep(as.integer(y[[1L]]), nrow(v))
  )
}

haplotype_track_variants <- function(pg, snp, win) {
  target_pos <- as.integer(snp$pos[[1L]])
  collect <- function(v) {
    if (!is.data.frame(v) || !all(c("pos", "ref", "alt") %in% names(v))) {
      return(NULL)
    }
    v <- v[!is.na(v$pos), c("pos", "ref", "alt"), drop = FALSE]
    if (!nrow(v)) {
      return(NULL)
    }
    v$pos <- as.integer(v$pos)
    v$ref <- toupper(as.character(v$ref))
    v$alt <- toupper(as.character(v$alt))
    v <- v[v$pos >= win[[1L]] & v$pos <= win[[2L]] & v$pos != target_pos, , drop = FALSE]
    if (!nrow(v)) NULL else v
  }
  pieces <- list()
  if (!is.null(pg$variants)) {
    v <- pg$variants
    if (all(c("chrom", "pos", "ref", "alt") %in% names(v))) {
      v <- v[as.character(v$chrom) == as.character(snp$chrom[[1L]]), , drop = FALSE]
    }
    pieces[[length(pieces) + 1L]] <- collect(v)
  }
  if (is.data.frame(pg$groups) && nrow(pg$groups)) {
    groups <- haplotype_context_labels(pg$groups)
    for (i in seq_len(nrow(groups))) {
      pieces[[length(pieces) + 1L]] <- collect(groups$signature_variants[[i]])
    }
  }
  pieces <- Filter(Negate(is.null), pieces)
  if (!length(pieces)) {
    return(NULL)
  }
  out <- dplyr::bind_rows(pieces)
  out <- out[!duplicated(paste(out$pos, out$ref, out$alt, sep = "\r")), , drop = FALSE]
  out <- out[order(out$pos, out$ref, out$alt), , drop = FALSE]
  out$class <- haplotype_variant_class(out$ref, out$alt)
  out$label <- haplotype_variant_short_label(
    out$pos, out$ref, out$alt, target_pos, out$class
  )
  out
}

haplotype_layers_compressed <- function(snp, span, pg) {
  display <- haplotype_context_labels(pg$display)
  n <- nrow(display)
  y <- seq_len(n)
  win <- pg$window %||% span
  if (!is.numeric(win) || length(win) < 2L || any(!is.finite(win))) {
    win <- span
  }
  vari <- dplyr::bind_rows(lapply(seq_len(n), function(i) {
    haplotype_signature_points(display[i, , drop = FALSE], y[[i]], snp$pos[[1L]], win)
  }))
  if (!is.null(vari) && nrow(vari) && !"y" %in% names(vari)) vari <- NULL
  track <- haplotype_track_variants(pg, snp, win)
  tgt <- tibble::tibble(x = snp$pos, y = y)
  lab <- vapply(seq_len(n), function(i) {
    haplotype_group_label(display[i, , drop = FALSE])
  }, character(1))
  base <- tibble::tibble(x = win[[1L]], xend = win[[2L]], y = y)
  measured <- pg$measured
  title <- sprintf(
    "Haplotype context groups (%d of %d; window %d-%d%s)",
    n, pg$total, as.integer(win[[1L]]), as.integer(win[[2L]]),
    if (length(measured) && !isTRUE(measured)) "; freq = NA" else ""
  )
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = base,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$y),
      colour = "grey92"
    )
  if (nrow(vari)) {
    p <- p +
      ggplot2::geom_point(
        data = vari,
        ggplot2::aes(.data$pos, .data$y, fill = .data$class, shape = .data$class),
        colour = "grey20", size = 2.0, stroke = 0.3
      ) +
      ggplot2::geom_text(
        data = vari,
        ggplot2::aes(.data$pos, .data$y, label = .data$label),
        vjust = -0.9, size = 1.8, family = "mono", colour = "#292524"
      )
  }
  if (!is.null(track) && nrow(track)) {
    track_y <- 0.15
    p <- p +
      ggplot2::geom_point(
        data = track,
        ggplot2::aes(.data$pos, track_y, fill = .data$class, shape = .data$class),
        colour = "grey25", size = 1.7, stroke = 0.25
      ) +
      ggrepel::geom_text_repel(
        data = track,
        ggplot2::aes(.data$pos, track_y, label = .data$label),
        size = 1.7, min.segment.length = 0, max.overlaps = Inf,
        seed = 1, colour = "#292524"
      )
  }
  p +
    ggplot2::geom_point(
      data = tgt, ggplot2::aes(.data$x, .data$y),
      shape = 21, fill = "firebrick", colour = "white", size = 2.0
    ) +
    ggplot2::geom_vline(xintercept = snp$pos, linetype = "dashed", colour = "grey50") +
    ggplot2::scale_fill_manual(
      values = HAPLOTYPE_VARIANT_FILL, name = "variant class", drop = TRUE
    ) +
    ggplot2::scale_shape_manual(
      values = HAPLOTYPE_VARIANT_SHAPE, name = "variant class", drop = TRUE
    ) +
    ggplot2::scale_y_reverse(breaks = y, labels = lab) +
    ggplot2::coord_cartesian(xlim = win) +
    ggplot2::labs(
      x = NULL, y = NULL, title = title,
      caption = paste(
        "Short labels S01..: full allele signatures and variant ref>alt/class",
        "are in marker$haplotype_signature_map / haplotype_signature_lookup()."
      )
    ) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = "black"),
      plot.caption = ggplot2::element_text(size = 6, hjust = 0)
    )
}

#' Layered haplotype track: unique context-signature groups, variants, frequency
#'
#' Drawn only when the assay carries a haplotype table.  When the marker has
#' more distinct haplotypes than the display budget (or carries an explicit
#' context-signature group table), the track draws one row per unique context
#' signature with its summed frequency, member counts and real sample counts;
#' the full source table stays on the marker.  A small already-unique table keeps
#' the historical one-row-per-haplotype labels (the rht-system figure stays
#' byte-identical).
#' @keywords internal
#' @noRd
haplotype_layers <- function(assay, snp, span) {
  h <- assay$haplotypes
  if (is.null(h) || !nrow(h)) {
    return(NULL)
  }
  pg <- haplotype_plot_groups(assay, span)
  if (!is.null(pg) && !isTRUE(pg$legacy)) {
    return(haplotype_layers_compressed(snp, span, pg))
  }
  haps <- unique(h$haplotype)
  h$y <- match(h$haplotype, haps)
  vari <- h[h$pos != snp$pos, , drop = FALSE]
  tgt <- tibble::tibble(x = snp$pos, y = seq_along(haps))
  hits <- assay$haplotype_hits
  lab <- if (is.null(hits)) {
    base <- vapply(haps, function(hp) {
      tgt <- h[h$haplotype == hp & h$pos == snp$pos, , drop = FALSE]
      if (nrow(tgt)) {
        as.character(tgt$alt[[1L]])
      } else {
        as.character(snp$ref[[1L]])
      }
    }, character(1))
    paste(haps, base)
  } else {
    hits$y <- match(hits$haplotype, haps)
    haplotype_label(
      hits$haplotype, hits$target_allele, hits$freq, hits$primer
    )
  }
  base <- tibble::tibble(x = span[1L], xend = span[2L], y = seq_along(haps))
  legacy_style <- is_legacy_trap_table(assay$traps %||% attr(assay, "traps"))
  freq_na <- all(is.na(h$freq))
  hap_title <- if (legacy_style) {
    "haplotypes (freq -> AS primer)"
  } else if (freq_na) {
    if (is.null(hits)) {
      "Haplotypes: constructed phasing, freq = NA (base)"
    } else {
      "Haplotypes: constructed phasing, freq = NA (base -> AS primer)"
    }
  } else if (is.null(hits)) {
    "haplotypes (base)"
  } else {
    "haplotypes (freq -> AS primer)"
  }
  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = base,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$y),
      colour = "grey92"
    ) +
    ggplot2::geom_point(
      data = vari, ggplot2::aes(.data$pos, .data$y),
      shape = 21, fill = "#e6ab02", colour = "white", size = 1.8
    ) +
    ggplot2::geom_text(
      data = vari, ggplot2::aes(.data$pos, .data$y, label = .data$alt),
      vjust = -0.9, size = 1.9, family = "mono", colour = "#7f6000"
    ) +
    ggplot2::geom_point(
      data = tgt, ggplot2::aes(.data$x, .data$y),
      shape = 21, fill = "firebrick", colour = "white", size = 2.0
    ) +
    ggplot2::geom_vline(xintercept = snp$pos, linetype = "dashed", colour = "grey65") +
    ggplot2::scale_y_reverse(breaks = seq_along(haps), labels = lab) +
    ggplot2::coord_cartesian(xlim = span) +
    ggplot2::labs(x = NULL, y = NULL, title = hap_title) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = "black")
    )
}
