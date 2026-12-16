# =============================================================================
#  marker_plots_haplotypes.R  --  haplotype context-group plot layer
# =============================================================================
#  Split out of marker_plots_map.R so each file stays within the package limit.
#  One compressed context-signature row per unique haplotype pattern, <=8 rows
#  displayed with a labelled remainder; small already-unique tables keep the
#  legacy one-row-per-haplotype path (the wheat KASP figure stays identical).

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
    groups <- assay$haplotype_context_groups
    display <- assay$haplotype_context_display %||%
      haplotype_context_display(groups, 8L)
    window <- assay$haplotype_context_window %||%
      attr(groups, "window") %||% marker_context_span(assay, span)
    return(list(
      legacy = FALSE, n = nrow(display), groups = groups,
      display = display, window = window,
      measured = isTRUE(assay$haplotype_context_measured %||% attr(groups, "measured")),
      total = nrow(groups)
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
    measured = comp$measured, total = nrow(comp$groups)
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
  freq <- g$freq[[1L]]
  ftxt <- if (is.na(freq) || !is.finite(freq)) "" else paste0(" ", format(round(freq, 3), nsmall = 3))
  base <- if (is.na(g$target_allele[[1L]])) "" else paste0(" ", g$target_allele[[1L]])
  primer <- if (is.na(g$primer[[1L]]) || !nzchar(g$primer[[1L]])) {
    ""
  } else {
    paste0(" -> ", g$primer[[1L]])
  }
  counts <- paste0(
    " [", g$n_haplotypes[[1L]], " haps",
    if (!is.na(g$n_sample_haplotypes[[1L]])) {
      paste0(", ", g$n_sample_haplotypes[[1L]], " sample-haps")
    } else {
      ""
    },
    if (!is.na(g$n_samples[[1L]])) paste0(", ", g$n_samples[[1L]], " samples") else "",
    "]"
  )
  sig <- as.character(g$signature[[1L]])
  if (isTRUE(g$remainder[[1L]])) {
    paste0(sig, ftxt, counts)
  } else {
    paste0(sig, base, ftxt, primer, counts)
  }
}

haplotype_signature_points <- function(g, y, target_pos, span) {
  sig <- g$signature[[1L]]
  if (is.na(sig) || isTRUE(g$remainder[[1L]])) {
    return(NULL)
  }
  parts <- strsplit(sig, ";", fixed = TRUE)[[1L]]
  parts <- parts[grepl(">", parts, fixed = TRUE)]
  if (!length(parts)) {
    return(NULL)
  }
  pos <- suppressWarnings(as.integer(sub(":.*$", "", parts)))
  alt <- sub("^.*>", "", parts)
  ok <- !is.na(pos) & nzchar(alt) & pos != target_pos & pos >= span[[1L]] & pos <= span[[2L]]
  if (!any(ok)) {
    return(NULL)
  }
  tibble::tibble(pos = pos[ok], alt = alt[ok], y = rep(y, sum(ok)))
}

haplotype_layers_compressed <- function(snp, span, pg) {
  display <- pg$display
  n <- nrow(display)
  y <- seq_len(n)
  vari <- dplyr::bind_rows(lapply(seq_len(n), function(i) {
    haplotype_signature_points(display[i, , drop = FALSE], y[[i]], snp$pos[[1L]], span)
  }))
  tgt <- tibble::tibble(x = snp$pos, y = y)
  lab <- vapply(seq_len(n), function(i) {
    haplotype_group_label(display[i, , drop = FALSE])
  }, character(1))
  base <- tibble::tibble(x = span[1L], xend = span[2L], y = y)
  win <- pg$window %||% span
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
  if (!is.null(vari) && nrow(vari)) {
    p <- p +
      ggplot2::geom_point(
        data = vari, ggplot2::aes(.data$pos, .data$y),
        shape = 21, fill = "#e6ab02", colour = "white", size = 1.8
      ) +
      ggplot2::geom_text(
        data = vari, ggplot2::aes(.data$pos, .data$y, label = .data$alt),
        vjust = -0.9, size = 1.9, family = "mono", colour = "#7f6000"
      )
  }
  p +
    ggplot2::geom_point(
      data = tgt, ggplot2::aes(.data$x, .data$y),
      shape = 21, fill = "firebrick", colour = "white", size = 2.0
    ) +
    ggplot2::geom_vline(xintercept = snp$pos, linetype = "dashed", colour = "grey65") +
    ggplot2::scale_y_reverse(breaks = y, labels = lab) +
    ggplot2::coord_cartesian(xlim = span) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = "black")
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
