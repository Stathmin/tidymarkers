# =============================================================================
#  marker_plots_context.R  --  categorical context-variant strip panel
# =============================================================================
#  Context variants are drawn on evenly spaced categorical columns ordered by
#  genomic position, never on the local primer/amplicon x-scale; the strip
#  carries the same short offset/allele labels as the haplotype matrix.

plot_context_variants_strip <- function(variants, snp, window) {
  if (!is.data.frame(variants) || !nrow(variants) || is.null(snp) || !nrow(snp) || length(window) < 2L) {
    return(NULL)
  }
  if (!all(c("chrom", "pos", "ref", "alt") %in% names(variants))) {
    return(NULL)
  }
  in_win <- as.character(variants$chrom) == as.character(snp$chrom[[1L]]) &
    !is.na(variants$pos) & variants$pos >= window[[1L]] & variants$pos <= window[[2L]]
  if (!any(in_win)) {
    return(NULL)
  }
  v <- plot_context_columns(snp, window, variants = variants[in_win, , drop = FALSE])
  if (!nrow(v)) {
    return(NULL)
  }
  v$kind_group <- ifelse(
    v$is_target, "target",
    ifelse(v$kind %in% c("linked_candidate", "candidate"), "linked", "context")
  )
  target_col <- v$col[v$is_target %in% TRUE]
  if (!length(target_col)) target_col <- NA_integer_
  cols <- c(target = "firebrick", linked = "#d95f02", context = "#4477aa")
  p <- ggplot2::ggplot(v, ggplot2::aes(.data$col, 1, colour = .data$kind_group, shape = .data$class)) +
    ggplot2::geom_hline(yintercept = 1, colour = "grey88", linewidth = 0.3) +
    ggplot2::geom_point(size = 2.3) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$change),
      vjust = -1.1, size = 1.5, family = "mono", colour = "#292524",
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_shape_manual(
      values = HAPLOTYPE_VARIANT_SHAPE, name = "variant class", drop = TRUE
    ) +
    ggplot2::scale_x_continuous(
      breaks = v$col, labels = v$label,
      expand = ggplot2::expansion(add = c(0.4, 0.4))
    ) +
    ggplot2::scale_y_continuous(limits = c(0.65, 1.35), breaks = NULL) +
    ggplot2::coord_cartesian(xlim = c(0.4, nrow(v) + 0.6)) +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = "Context variants",
      caption = sprintf(
        "window %d..%d; %d variants; categorical columns, not local primer map scale",
        as.integer(window[[1L]]), as.integer(window[[2L]]), nrow(v)
      )
    ) +
    ggplot2::theme_minimal(base_size = 7) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "#4477aa", fill = NA, linewidth = 0.4),
      panel.background = ggplot2::element_rect(fill = "#f7fbff", colour = NA),
      plot.background = ggplot2::element_rect(fill = "#f7fbff", colour = NA),
      axis.text.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, size = 5.0),
      plot.caption = ggplot2::element_text(size = 5.5, hjust = 0),
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 6)
    )
  if (!is.na(target_col)) {
    p <- p + ggplot2::geom_vline(
      xintercept = target_col, linetype = "dashed", colour = "grey50"
    )
  }
  attr(p, "tidymarkers_x_scope") <- "context_categorical"
  attr(p, "tidymarkers_context_window") <- as.integer(window)
  attr(p, "tidymarkers_context_columns") <- v
  attr(p, "tidymarkers_target_col") <- target_col
  attr(p, "tidymarkers_context_note") <- sprintf(
    "window %d..%d; categorical columns, not local primer map scale",
    as.integer(window[[1L]]), as.integer(window[[2L]])
  )
  p
}
