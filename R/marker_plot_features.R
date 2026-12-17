ideogram_label_layout <- function(rows) {
  rows <- max(1L, as.integer(rows %||% 1L))
  if (rows <= 1L) {
    return(list(
      rows = rows, single_row = TRUE, label_size_pt = 6,
      strip_margin_pt = NA_real_, panel_spacing_pt = NA_real_,
      min_row_height_pt = NA_real_, row_step_pt = NA_real_,
      panel_height = MARKER_IDEOGRAM_PANEL_HEIGHT
    ))
  }
  label_pt <- if (rows >= 24L) 5.2 else 5.5
  margin_pt <- 0.5
  spacing_pt <- 1.0
  min_row_pt <- label_pt + 2 * margin_pt
  row_step_pt <- max(label_pt * 1.55, min_row_pt + spacing_pt + 1.5)
  list(
    rows = rows, single_row = FALSE, label_size_pt = label_pt,
    strip_margin_pt = margin_pt, panel_spacing_pt = spacing_pt,
    min_row_height_pt = row_step_pt, row_label_height_pt = min_row_pt,
    row_step_pt = row_step_pt,
    panel_height = max(MARKER_IDEOGRAM_PANEL_HEIGHT, 0.24 * rows)
  )
}

# Feature-row normalisation and notes for gene/primer maps.
#' Normalise an annotation table to the feature row's shape
#'
#' Accepts a data frame with `start`/`end` (and optional `strand`, `name`/`symbol`),
#' a path to an annotation file ([marker_features()]), a soybean annotation
#' object from [soybean_annotation()], or a gene record, keeps only features
#' overlapping `span` (and, when a `chrom` column is present, `chrom`), and
#' returns `start`/`end`/`forward`/`name`/`type`/`gene_id` (or `NULL`).
#' @keywords internal
#' @noRd
normalise_features <- function(features, span, chrom = NULL) {
  if (is.character(features) && length(features) == 1L && fs::file_exists(features)) {
    features <- marker_features(features, chrom = chrom)
  }
  if (is.list(features) && !is.data.frame(features)) {
    features <- if (!is.null(features$features)) features$features else NULL
  }
  if (is.null(features)) {
    return(NULL)
  }
  features <- tibble::as_tibble(features)
  if (!nrow(features) || !all(c("start", "end") %in% names(features))) {
    return(NULL)
  }
  # the feature file is genome-wide; keep the chromosome being drawn
  if (!is.null(chrom) && "chrom" %in% names(features)) {
    features <- features[
      !is.na(features$chrom) & as.character(features$chrom) == as.character(chrom), ,
      drop = FALSE
    ]
  }
  nm <- if ("name" %in% names(features)) {
    features$name
  } else if ("symbol" %in% names(features)) {
    features$symbol
  } else {
    NA_character_
  }
  # `as.integer(10.5)` is 10: a fractional feature bound would move the
  # annotation, so judge the spelling before the cast (ADR 0078).
  bad <- bad_position(features$start) | bad_position(features$end)
  if (any(bad)) {
    abort_msg(
      "`features` needs a positive whole `start`/`end` on every row."
    )
  }
  feat <- tibble::tibble(
    start = as.integer(features$start), end = as.integer(features$end),
    forward = if ("strand" %in% names(features)) features$strand != "-" else TRUE,
    name = nm,
    type = if ("type" %in% names(features)) as.character(features$type) else NA_character_,
    gene_id = if ("gene_id" %in% names(features)) as.character(features$gene_id) else NA_character_
  )
  feat <- feat[feat$end >= span[1L] & feat$start <= span[2L], , drop = FALSE]
  if (nrow(feat) == 0L) NULL else feat
}

feature_annotation_note <- function(features) {
  if (!is.list(features) || is.data.frame(features)) {
    return(NULL)
  }
  ng <- features$nearest_gene
  if (!is.null(ng)) {
    nm <- as.character(ng$name %||% ng$gene_id %||% "nearest gene")
    dist <- suppressWarnings(as.numeric(ng$distance_bp %||% NA_real_))
    dtxt <- if (is.na(dist)) {
      ""
    } else if (dist >= 1000) {
      sprintf("%.1f kb", dist / 1000)
    } else {
      sprintf("%d bp", as.integer(round(dist)))
    }
    gap <- if (nzchar(dtxt)) paste0(" (", dtxt, " away)") else ""
    return(paste0("no overlapping gene model; nearest ", nm, gap))
  }
  status <- as.character(features$status %||% NA_character_)
  if (!is.na(status) && nzchar(status) && !identical(status, "ok")) {
    return(as.character(features$reason %||% paste0("feature annotation: ", status)))
  }
  NULL
}

feature_track_rows <- function(feat) {
  if ("type" %in% names(feat) && any(!is.na(feat$type))) {
    genes <- feat[is.na(feat$type) | feat$type == "gene", , drop = FALSE]
    exons <- feat[!is.na(feat$type) & feat$type != "gene", , drop = FALSE]
  } else {
    genes <- feat
    exons <- feat[0, , drop = FALSE]
  }
  list(genes = genes, exons = exons)
}

ideogram_attach_layout_attrs <- function(p, layout, rows_n, bars, prods) {
  attr(p, "tidymarkers_ideogram") <- TRUE
  attr(p, "tidymarkers_ideogram_rows") <- rows_n
  attr(p, "tidymarkers_ideogram_numeric") <- is.data.frame(bars) &&
    nrow(bars) > 0L && all(grepl("^[0-9]+$", as.character(bars$chrom)))
  attr(p, "tidymarkers_pcr_products") <- if (is.data.frame(prods)) nrow(prods) else 0L
  attr(p, "tidymarkers_ideogram_height") <- layout$panel_height
  attr(p, "tidymarkers_ideogram_label_size_pt") <- layout$label_size_pt
  attr(p, "tidymarkers_ideogram_strip_margin_pt") <- layout$strip_margin_pt
  attr(p, "tidymarkers_ideogram_panel_spacing_pt") <- layout$panel_spacing_pt
  attr(p, "tidymarkers_ideogram_min_row_height_pt") <- layout$min_row_height_pt
  attr(p, "tidymarkers_ideogram_row_step_pt") <- layout$row_step_pt
  attr(p, "tidymarkers_ideogram_layout") <- layout
  p
}
