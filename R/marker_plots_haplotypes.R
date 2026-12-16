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

plot_context_key <- function(pos, ref, alt) {
  paste(
    as.integer(pos), toupper(as.character(ref)), toupper(as.character(alt)),
    sep = "\r"
  )
}

plot_context_columns <- function(snp, window, variants = NULL, groups = NULL) {
  target_pos <- as.integer(snp$pos[[1L]])
  target_ref <- toupper(as.character(snp$ref[[1L]]))
  target_alt <- toupper(as.character(snp$alt[[1L]] %||% ""))
  lo <- as.integer(window[[1L]])
  hi <- as.integer(window[[2L]])
  pieces <- list(tibble::tibble(
    pos = target_pos, ref = target_ref, alt = target_alt,
    consequence = NA_character_
  ))
  if (is.data.frame(variants) && all(c("chrom", "pos", "ref", "alt") %in% names(variants))) {
    v <- variants[
      as.character(variants$chrom) == as.character(snp$chrom[[1L]]) &
        !is.na(variants$pos) & variants$pos >= lo & variants$pos <= hi, ,
      drop = FALSE
    ]
    if (nrow(v)) {
      cons <- if ("consequence" %in% names(v)) as.character(v$consequence) else NA_character_
      pieces[[length(pieces) + 1L]] <- tibble::tibble(
        pos = as.integer(v$pos), ref = toupper(as.character(v$ref)),
        alt = toupper(as.character(v$alt)), consequence = cons
      )
    }
  }
  if (is.data.frame(groups) && nrow(groups)) {
    groups <- haplotype_context_labels(groups)
    for (i in seq_len(nrow(groups))) {
      vv <- groups$signature_variants[[i]]
      if (!is.data.frame(vv) || !nrow(vv)) next
      vv <- vv[
        !is.na(vv$pos) & vv$pos >= lo & vv$pos <= hi &
          !(vv$is_target %in% TRUE & vv$pos == target_pos), ,
        drop = FALSE
      ]
      if (nrow(vv)) {
        pieces[[length(pieces) + 1L]] <- tibble::tibble(
          pos = as.integer(vv$pos), ref = toupper(as.character(vv$ref)),
          alt = toupper(as.character(vv$alt)), consequence = NA_character_
        )
      }
    }
  }
  out <- dplyr::bind_rows(pieces)
  out$pos <- as.integer(out$pos)
  out$ref <- toupper(as.character(out$ref))
  out$alt <- toupper(as.character(out$alt))
  out$key <- plot_context_key(out$pos, out$ref, out$alt)
  out <- out[!duplicated(out$key), , drop = FALSE]
  out <- out[order(out$pos, out$ref, out$alt), , drop = FALSE]
  out$is_target <- out$pos == target_pos & out$ref == target_ref
  out$class <- ifelse(out$is_target, "target", haplotype_variant_class(out$ref, out$alt))
  out$offset <- out$pos - target_pos
  out$offset_label <- vapply(seq_len(nrow(out)), function(i) {
    if (isTRUE(out$is_target[[i]])) {
      return("target")
    }
    d <- out$offset[[i]]
    if (abs(d) < 1000L) sprintf("%+d bp", d) else sprintf("%+.1f kb", d / 1000)
  }, character(1))
  out$change <- paste0(
    haplotype_short_allele(out$ref, 6L), ">",
    haplotype_short_allele(out$alt, 6L)
  )
  out$label <- ifelse(
    out$is_target,
    paste0("target\n", out$change),
    paste0(out$offset_label, "\n", out$change)
  )
  out$kind <- ifelse(
    out$is_target, "target",
    ifelse(is.na(out$consequence) | !nzchar(out$consequence), "context", out$consequence)
  )
  out$col <- seq_len(nrow(out))
  out[, c(
    "col", "pos", "ref", "alt", "class", "is_target",
    "offset", "offset_label", "change", "kind", "label", "key"
  )]
}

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

haplotype_layers_compressed <- function(snp, span, pg) {
  display <- haplotype_context_labels(pg$display)
  n <- nrow(display)
  y <- seq_len(n)
  win <- pg$window %||% span
  if (!is.numeric(win) || length(win) < 2L || any(!is.finite(win))) {
    win <- span
  }
  columns <- plot_context_columns(snp, win, variants = pg$variants, groups = pg$groups)
  col_index <- stats::setNames(
    columns$col, plot_context_key(columns$pos, columns$ref, columns$alt)
  )
  target_col <- columns$col[columns$is_target %in% TRUE]
  if (!length(target_col)) target_col <- NA_integer_
  parts <- lapply(seq_len(n), function(i) {
    g <- display[i, , drop = FALSE]
    vv <- g$signature_variants[[1L]]
    if (!is.data.frame(vv) || !nrow(vv)) {
      return(NULL)
    }
    vv <- vv[!(vv$is_target %in% TRUE), , drop = FALSE]
    if (!nrow(vv)) {
      return(NULL)
    }
    x <- unname(col_index[plot_context_key(vv$pos, vv$ref, vv$alt)])
    ok <- !is.na(x)
    if (!any(ok)) {
      return(NULL)
    }
    vv <- vv[ok, , drop = FALSE]
    cls <- as.character(vv$class)
    tibble::tibble(
      x = as.numeric(x[ok]), y = rep(as.integer(y[[i]]), nrow(vv)),
      class = cls,
      label = haplotype_variant_allele_label(vv$ref, vv$alt, cls)
    )
  })
  parts <- Filter(Negate(is.null), parts)
  vari <- if (length(parts)) {
    dplyr::bind_rows(parts)
  } else {
    tibble::tibble(
      x = numeric(), y = integer(), class = character(), label = character()
    )
  }
  tgt <- if (!is.na(target_col)) {
    ta <- as.character(display$target_allele)
    ta[is.na(ta)] <- ""
    tibble::tibble(
      x = rep(as.numeric(target_col), n), y = y, label = ta
    )
  } else {
    NULL
  }
  track <- tibble::tibble(
    x = as.numeric(columns$col), y = rep(0.15, nrow(columns)),
    class = columns$class
  )
  lab <- vapply(seq_len(n), function(i) {
    haplotype_group_label(display[i, , drop = FALSE])
  }, character(1))
  ncols <- nrow(columns)
  base <- tibble::tibble(x = 0.5, xend = ncols + 0.5, y = y)
  measured <- pg$measured
  title <- sprintf(
    "Haplotype context groups (%d of %d; context window %d-%d; categorical columns, not local map scale%s)",
    n, pg$total, as.integer(win[[1L]]), as.integer(win[[2L]]),
    if (length(measured) && !isTRUE(measured)) "; freq = NA" else ""
  )
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = base,
      ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$y),
      colour = "grey88"
    )
  if (nrow(vari)) {
    p <- p +
      ggplot2::geom_point(
        data = vari,
        ggplot2::aes(.data$x, .data$y, fill = .data$class, shape = .data$class),
        colour = "grey20", size = 2.0, stroke = 0.3
      ) +
      ggplot2::geom_text(
        data = vari,
        ggplot2::aes(.data$x, .data$y, label = .data$label),
        vjust = -0.9, size = 1.8, family = "mono", colour = "#292524"
      )
  }
  if (!is.null(tgt)) {
    p <- p +
      ggplot2::geom_point(
        data = tgt, ggplot2::aes(.data$x, .data$y),
        shape = 21, fill = "firebrick", colour = "white", size = 2.0
      ) +
      ggplot2::geom_text(
        data = tgt, ggplot2::aes(.data$x, .data$y, label = .data$label),
        vjust = -0.9, size = 1.7, family = "mono", colour = "#8b0000"
      )
  }
  if (nrow(track)) {
    p <- p +
      ggplot2::geom_point(
        data = track,
        ggplot2::aes(.data$x, .data$y, fill = .data$class, shape = .data$class),
        colour = "grey25", size = 1.7, stroke = 0.25
      )
  }
  if (!is.na(target_col)) {
    p <- p + ggplot2::geom_vline(
      xintercept = target_col, linetype = "dashed", colour = "grey50"
    )
  }
  p <- p +
    ggplot2::scale_fill_manual(
      values = HAPLOTYPE_VARIANT_FILL, name = "variant class", drop = TRUE
    ) +
    ggplot2::scale_shape_manual(
      values = HAPLOTYPE_VARIANT_SHAPE, name = "variant class", drop = TRUE
    ) +
    ggplot2::scale_x_continuous(
      breaks = columns$col, labels = columns$label,
      expand = ggplot2::expansion(add = c(0.4, 0.4))
    ) +
    ggplot2::scale_y_reverse(
      breaks = y, labels = lab,
      expand = ggplot2::expansion(add = c(0.7, 0.5))
    ) +
    ggplot2::coord_cartesian(xlim = c(0.4, ncols + 0.6)) +
    ggplot2::labs(
      x = NULL, y = NULL, title = title,
      caption = paste(
        "Categorical variant columns are ordered by genomic position (not aligned to the local primer map).",
        "Short labels S01.. map to full signatures and variant ref>alt/class in",
        "marker$haplotype_signature_map / haplotype_signature_lookup()."
      )
    ) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "#4477aa", fill = NA, linewidth = 0.4),
      panel.background = ggplot2::element_rect(fill = "#f7fbff", colour = NA),
      plot.background = ggplot2::element_rect(fill = "#f7fbff", colour = NA),
      axis.text = ggplot2::element_text(colour = "black"),
      axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, size = 5.3),
      plot.caption = ggplot2::element_text(size = 6, hjust = 0),
      legend.position = "bottom"
    )
  attr(p, "tidymarkers_x_scope") <- "context_categorical"
  attr(p, "tidymarkers_context_window") <- as.integer(win)
  attr(p, "tidymarkers_context_columns") <- columns
  attr(p, "tidymarkers_target_col") <- target_col
  p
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
