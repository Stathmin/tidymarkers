# =============================================================================
#  marker_plot_methods.R  --  every marker class can draw itself
# =============================================================================
#  `plot(marker)` dispatches on the marker class.  Classes with a dedicated
#  drawing (KASP map, CAPS/ARMS gel, HRM melt) reuse it; the rest share one
#  schematic map engine (`plot_marker_map()`).  Every non-KASP panel carries the
#  class's own gate table on the right, drawn with the same tumbler as
#  `plot_checks()`, so a report never shows another chemistry's checks.
# =============================================================================

#' Plot a marker object
#'
#' Every marker class knows how to draw itself: the KASP assay keeps its local
#' map + acceptance-check panel, the gel chemistries keep their gel, and the
#' remaining classes draw a schematic of their own architecture with the gate
#' table valid for that class on the right.
#'
#' @param x a marker object.
#' @param variants optional variant table (KASP context).
#' @param genome optional genome, used for the KASP ideogram.
#' @param features optional feature table (gene model).
#' @param ... reserved for class-specific options.
#' @return a `ggplot` or `patchwork` object.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' \dontrun{
#' assay <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci) + marker_tech(schemes = "asq"),
#'   progress = FALSE
#' )$report$marker[[1]]
#' plot(assay)
#' }
#' @name plot-marker
NULL

empty_variants <- function() {
  tibble::tibble(
    chrom = character(), pos = integer(), ref = character(),
    alt = character(), consequence = character()
  )
}

empty_plot <- function() {
  ggplot2::ggplot() +
    ggplot2::theme_void()
}

first_num <- function(...) {
  x <- suppressWarnings(as.numeric(unlist(list(...), use.names = FALSE)))
  x <- x[is.finite(x)]
  if (length(x)) x[1L] else NA_real_
}

# The SSR motif is data, not decoration: read the stored motif when the designer
# recorded it, otherwise recover it from the genome the plot already has.
ssr_motif <- function(rp, genome = NULL, chrom = NULL) {
  motif <- if ("motif" %in% names(rp) && !is.na(rp$motif[1])) rp$motif[1] else NULL
  if (is.null(motif) && !is.null(genome) && !is.null(chrom)) {
    motif <- tryCatch(
      as.character(genome_seq(genome, chrom, rp$start[1L], rp$end[1L])),
      error = function(e) NULL
    )
  }
  motif
}

ssr_unit_seq <- function(rp, motif, unit) {
  if ("unit_seq" %in% names(rp)) {
    return(rp$unit_seq[1L])
  }
  if (!is.null(motif)) substr(motif, 1L, unit) else NULL
}

ssr_formula <- function(unit_seq, copies) {
  if (is.null(unit_seq) || is.na(unit_seq)) {
    return(sprintf("%d copies", copies))
  }
  sprintf("(%s)%d", unit_seq, copies)
}

# The Tm window is the definition's declared (`extra_scheme_defs()`) window; for hydrolysis probes
# it is a static proxy for the realised-primer-relative gate, so the status can differ from the gate.
# The `switch` is the fallback when a scheme has no definition or its definition
# declares no Tm window for this primer role (`sanger`, `crispr`).  Isothermal
# methods have no Tm gate, so their observed value is shown as neutral.
marker_tm_window <- function(scheme, primer = "") {
  def <- tryCatch(extra_scheme_defs()[[scheme]], error = function(e) NULL)
  family <- if (!is.null(def$family)) {
    def$family
  } else {
    tryCatch(marker_scheme(scheme)$family, error = function(e) NULL)
  }
  if (isTRUE(family == "rpa")) {
    return(NULL)
  }
  if (isTRUE(family == "crispr") && identical(primer, "guide")) {
    return(NULL)
  }
  probe <- grepl("^probe", primer)
  if (probe && !is.null(def$probe_tm_window)) {
    return(def$probe_tm_window)
  }
  if (probe && !is.null(def$probe_tm_floor)) {
    return(c(def$probe_tm_floor, def$probe_tm_max %||% Inf))
  }
  if (!is.null(def$ext_tm_window) && identical(primer, "extension")) {
    return(def$ext_tm_window)
  }
  if (!is.null(def$outer_tm_window) && primer %in% c("F3", "B3")) {
    return(def$outer_tm_window)
  }
  if (!is.null(def$primer_tm_window)) {
    return(def$primer_tm_window)
  }
  switch(family,
    lamp = c(58, 65),
    taqman = c(58, 62),
    dpcr = c(58, 62),
    castpcr = c(55, 65),
    sanger = c(50, 65),
    snapshot = c(50, 65),
    crispr = c(55, 65),
    c(55, 65)
  )
}

primer_tm_label <- function(primer) {
  if (identical(primer, "forward")) {
    return("melting temperature forward primer")
  }
  if (identical(primer, "reverse")) {
    return("melting temperature reverse primer")
  }
  paste0("Tm ", primer_label_short(primer))
}

primer_label_short <- function(nm) {
  nm <- sub("^outer_forward$", "oF", nm)
  nm <- sub("^outer_reverse$", "oR", nm)
  nm <- sub("^AS_ref$", "ASr", nm)
  nm <- sub("^AS_alt$", "ASa", nm)
  nm <- sub("^PCR_F$", "PCR F", nm)
  nm <- sub("^PCR_R$", "PCR R", nm)
  nm <- sub("^read_F$", "read F", nm)
  nm <- sub("^read_R$", "read R", nm)
  nm <- sub("^forward$", "F", nm)
  nm <- sub("^reverse$", "R", nm)
  nm <- sub("^probe_", "P", nm)
  nm <- sub("^probe$", "P", nm)
  nm <- sub("^extension$", "ext", nm)
  nm
}

# The marker-agnostic acceptance checks (the KASP_CHECK_PRIMER class), computed
# from the marker's own primers/amplicon/genome, so the non-KASP tumbler shows
# real observed values + ok/broken colours exactly like plot_checks().
marker_primer_checks <- function(marker, scheme, genome = NULL, limits = KASP_LIMITS,
                                 engines = NULL) {
  primers <- tryCatch(marker_primers(marker), error = function(e) character(0))
  primers <- primers[!is.na(primers) & nzchar(primers)]
  # a lower-case primer is the same primer (ADR 0122): the filter asks whether
  # the string is DNA, not how the caller spelled it; the label keeps that case
  primers <- primers[grepl("^[ACGT]+$", toupper(primers))]
  if (!length(primers)) {
    return(tibble::tibble())
  }
  generic <- marker_generic_checks(marker, scheme, genome, limits, engines = engines)
  thermo <- attr(generic, "thermo")
  base <- generic[generic$criterion %in% KASP_CHECK_PRIMER, , drop = FALSE]
  keep <- !is.na(base$status)
  out <- if (any(keep)) {
    name <- check_short(base$criterion[keep])
    tibble::tibble(
      level = base$level[keep],
      name = name,
      status = dplyr::case_when(
        as.character(base$status[keep]) == "pass" ~ "ok",
        as.character(base$status[keep]) == "fail" ~ "broken",
        as.character(base$status[keep]) == "unknown" ~ "unknown",
        TRUE ~ "not_applicable"
      ),
      value = format_check_value(name, base$observed[keep])
    )
  } else {
    tibble::tibble(level = character(), name = character(), status = character(), value = character())
  }
  if (!is.null(thermo) && nrow(thermo)) {
    nm <- names(primers)
    if (is.null(nm)) nm <- rep("primer", length(primers))
    tm_rows <- purrr::map2_dfr(
      nm, thermo$tm,
      function(primer, tm) {
        win <- marker_tm_window(scheme, primer)
        status <- if (is.null(win)) {
          "not_applicable"
        } else if (!is.finite(tm)) {
          "unknown"
        } else if (dplyr::between(tm, win[1L], win[2L])) {
          "ok"
        } else {
          "broken"
        }
        tibble::tibble(
          level = "feature", name = check_short(primer_tm_label(primer)),
          status = status, value = format_check_value("Tm", tm)
        )
      }
    )
    out <- dplyr::bind_rows(out, tm_rows)
  }
  pop <- marker_population_checks(marker)
  if (nrow(pop)) {
    pop$name <- check_short(pop$name)
  }
  dplyr::bind_rows(out, pop)
}

plot_marker_checks <- function(marker, scheme, genome = NULL) {
  if (inherits(marker, "marker_assay")) {
    return(plot_checks(marker))
  }
  # match the KASP column: acceptance checks only, each with an observed value
  checks <- marker_primer_checks(marker, scheme, genome)
  if (!nrow(checks)) {
    return(NULL)
  }
  # The tumbler palette has ok / broken / neutral only: an unevaluated or
  # inapplicable check is drawn neutral (never green).
  display <- c(ok = "ok", broken = "broken", unknown = "neutral", not_applicable = "neutral")
  checks$status <- unname(display[checks$status])
  checks$status[is.na(checks$status)] <- "neutral"
  checks$level <- factor(checks$level, levels = c("site", "feature", "alignment", "specificity"))
  tumbler_plot(checks)
}

marker_ideogram_cache <- new.env(parent = emptyenv())

marker_ideogram_snp <- function(marker) {
  snp <- marker$snp
  if (is.null(snp) && length(marker$assays)) {
    snp <- dplyr::bind_rows(lapply(marker$assays, function(a) a$snp))
  }
  snp
}

marker_ideogram_key <- function(marker) {
  snp <- marker_ideogram_snp(marker)
  p <- tryCatch(marker_primers(marker), error = function(e) character(0))
  if (is.null(snp) || !nrow(snp)) {
    return("")
  }
  paste(
    as.character(snp$chrom[[1L]]), snp$pos[[1L]], snp$ref[[1L]], snp$alt[[1L]],
    paste(unname(p), collapse = ","),
    sep = "|"
  )
}

marker_ideogram_cache_bars <- function(marker, bars) {
  key <- marker_ideogram_key(marker)
  if (nzchar(key)) {
    assign(key, bars, envir = marker_ideogram_cache)
  }
  invisible(NULL)
}

marker_ideogram_cached_bars <- function(marker) {
  key <- marker_ideogram_key(marker)
  if (nzchar(key) && exists(key, envir = marker_ideogram_cache, inherits = FALSE)) {
    return(get(key, envir = marker_ideogram_cache, inherits = FALSE))
  }
  NULL
}

marker_stored_ideogram_hits <- function(marker) {
  ot <- marker$off_targets
  if (is.null(ot) || !length(ot)) {
    return(NULL)
  }
  rows <- lapply(names(ot), function(nm) {
    d <- ot[[nm]]
    if (is.null(d) || !nrow(d) || !all(c("chrom", "start") %in% names(d))) {
      return(NULL)
    }
    tibble::tibble(
      primer = as.character(nm), chrom = as.character(d$chrom),
      pos = d$start, signal = as.character(nm)
    )
  })
  out <- dplyr::bind_rows(rows)
  if (!nrow(out)) NULL else out
}

marker_stored_products <- function(marker) {
  pr <- marker$products
  if (is.null(pr) || !length(pr)) {
    return(NULL)
  }
  rows <- lapply(names(pr), function(nm) {
    d <- pr[[nm]]
    if (is.null(d) || !nrow(d) || !all(c("start", "end") %in% names(d))) {
      return(NULL)
    }
    seq_sig <- if (identical(nm, "pair")) "PCR" else as.character(nm)
    out <- tibble::tibble(
      start = d$start, end = d$end, signal = seq_sig
    )
    if ("chrom" %in% names(d)) out$chrom <- as.character(d$chrom)
    out
  })
  out <- dplyr::bind_rows(rows)
  if (!nrow(out)) NULL else out
}

marker_derived_ideogram_bars <- function(marker, hits = NULL, prods = NULL) {
  snp <- marker_ideogram_snp(marker)
  entries <- tibble::tibble(chrom = character(), pos = numeric())
  if (!is.null(snp) && nrow(snp)) {
    entries <- dplyr::bind_rows(entries, tibble::tibble(
      chrom = as.character(snp$chrom), pos = as.numeric(snp$pos)
    ))
  }
  if (!is.null(hits) && nrow(hits)) {
    entries <- dplyr::bind_rows(entries, tibble::tibble(
      chrom = as.character(hits$chrom), pos = as.numeric(hits$pos)
    ))
  }
  if (!is.null(prods) && nrow(prods) && "chrom" %in% names(prods)) {
    entries <- dplyr::bind_rows(entries, tibble::tibble(
      chrom = as.character(prods$chrom),
      pos = as.numeric(pmax(prods$start, prods$end))
    ))
  }
  entries <- entries[!is.na(entries$chrom) & is.finite(entries$pos), , drop = FALSE]
  if (!nrow(entries)) {
    return(NULL)
  }
  chroms <- unique(entries$chrom)
  lens <- vapply(chroms, function(ch) max(entries$pos[entries$chrom == ch]), numeric(1))
  tibble::tibble(chrom = chroms, length = pmax(lens, 1))
}

marker_stored_ideogram_data <- function(marker) {
  stored <- marker$ideogram
  has_stored <- is.list(stored) && all(c("bars", "hits", "products") %in% names(stored))
  if (has_stored) {
    return(stored)
  }
  hits <- marker_stored_ideogram_hits(marker)
  prods <- marker_stored_products(marker)
  bars <- marker_ideogram_cached_bars(marker)
  if (is.null(bars)) {
    bars <- marker_derived_ideogram_bars(marker, hits, prods)
  }
  if (is.null(bars)) {
    return(NULL)
  }
  if (is.null(hits)) {
    hits <- tibble::tibble(primer = character(), chrom = character(), pos = integer(), signal = character())
  }
  if (is.null(prods)) {
    prods <- tibble::tibble(start = integer(), end = integer(), signal = character())
  }
  list(bars = bars, hits = hits, products = prods)
}

# Genome-wide off-site panel for any marker class, reusing the KASP ideogram
# brick (bars + exact primer hits + target cursor).  Uses the genome when given;
# otherwise derives the same panel from stored screen data / chrom lengths.
marker_ideogram <- function(marker, genome = NULL) {
  primers <- tryCatch(marker_primers(marker), error = function(e) character(0))
  primers <- primers[!is.na(primers) & nzchar(primers)]
  # a lower-case primer is the same primer (ADR 0122): the filter asks whether
  # the string is DNA, not how the caller spelled it; the label keeps that case
  primers <- primers[grepl("^[ACGT]+$", toupper(primers))]
  if (!length(primers)) {
    return(NULL)
  }
  snp <- marker_ideogram_snp(marker)
  if (is.null(genome)) {
    dat <- marker_stored_ideogram_data(marker)
    if (is.null(dat) || is.null(snp) || !nrow(snp)) {
      return(NULL)
    }
    p <- assay_ideogram(list(ideogram = dat, snp = snp), snp)
    attr(p, "tidymarkers_ideogram") <- TRUE
    return(p)
  }
  chroms <- genome_chroms(genome)
  bars <- tibble::tibble(
    chrom = chroms,
    length = vapply(chroms, function(ch) genome_length(genome, ch), numeric(1))
  )
  marker_ideogram_cache_bars(marker, bars)
  primer_core <- identical(marker$scheme, "primer")
  stored <- if (primer_core) NULL else marker$ideogram
  stored_hits <- if (!primer_core && is.list(stored) && "hits" %in% names(stored)) {
    stored$hits
  } else if (!primer_core) {
    marker_stored_ideogram_hits(marker)
  }
  stored_prods <- if (!primer_core && is.list(stored) && "products" %in% names(stored)) {
    stored$products
  } else if (!primer_core) {
    marker_stored_products(marker)
  }
  if (!is.null(stored_hits) || !is.null(stored_prods)) {
    if ((is.null(stored_prods) || !nrow(stored_prods)) && !is.null(genome)) {
      stored_prods <- marker_ideogram_products(marker, primers, genome, snp)
    }
    if (is.null(stored_hits)) {
      stored_hits <- tibble::tibble(
        primer = character(), chrom = character(), pos = integer(),
        signal = character()
      )
    }
    roles <- c(AS_ref = "AS-ref", AS_alt = "AS-alt", COM = "COM")
    if (!"signal" %in% names(stored_hits)) {
      sig <- unname(roles[stored_hits$primer])
      sig[is.na(sig)] <- stored_hits$primer[is.na(sig)]
      stored_hits$signal <- sig
    }
    if (is.null(stored_prods)) {
      stored_prods <- tibble::tibble(start = integer(), end = integer(), signal = character())
    }
    p <- assay_ideogram(
      list(ideogram = list(bars = bars, hits = stored_hits, products = stored_prods), snp = snp),
      snp
    )
    attr(p, "tidymarkers_ideogram") <- TRUE
    return(p)
  }
  hits <- tryCatch(primer_hits(primers, genome), error = function(e) NULL)
  if (is.null(hits)) {
    return(NULL)
  }
  if (!nrow(hits)) {
    hits <- tibble::tibble(primer = character(), chrom = character(), pos = integer())
  }
  roles <- c(AS_ref = "AS-ref", AS_alt = "AS-alt", COM = "COM")
  signal <- unname(roles[hits$primer])
  signal[is.na(signal)] <- hits$primer[is.na(signal)]
  hits$signal <- signal
  # paired markers also get the in-silico PCR products, as in the KASP ideogram
  prods <- marker_ideogram_products(marker, primers, genome, snp)
  fake <- list(
    ideogram = list(bars = bars, hits = hits, products = prods),
    snp = snp
  )
  p <- assay_ideogram(fake, snp)
  attr(p, "tidymarkers_ideogram") <- TRUE
  p
}

figure_has_ideogram <- function(p) {
  if (isTRUE(attr(p, "tidymarkers_ideogram"))) {
    return(TRUE)
  }
  if (inherits(p, "patchwork")) {
    pats <- tryCatch(p$patches$plots, error = function(e) NULL)
    if (is.list(pats) && length(pats)) {
      return(any(vapply(pats, figure_has_ideogram, logical(1))))
    }
  }
  FALSE
}

marker_has_offtarget_concept <- function(marker, scheme = NULL) {
  if (!is.null(scheme)) {
    labels <- tryCatch(marker_criteria(scheme = scheme)$label, error = function(e) character())
    if ("off-target exact primer hits (n)" %in% labels) {
      return(TRUE)
    }
  }
  !is.null(marker$off_targets) || !is.null(marker$off_target_counts) ||
    !is.null(marker$ideogram)
}

# Fragment analysis panel: what the capillary/gel actually reads.
plot_fragment_readout <- function(marker, scheme, genome = NULL) {
  d <- NULL
  if (identical(scheme, "ssr")) {
    amp <- marker$amplicon
    rp <- marker[["repeat"]]
    if (!is.null(amp) && !is.null(rp)) {
      ref <- amp$end[1L] - amp$start[1L] + 1L
      unit <- rp$unit[1L]
      motif <- ssr_motif(rp, genome, marker$snp$chrom[1L])
      unit_seq <- ssr_unit_seq(rp, motif, unit)
      # only the reference repeat is in the cache; do not invent an ALT repeat
      d <- tibble::tibble(
        allele = "REF",
        copies = rp$copies[1L],
        size = ref,
        delta = 0L
      )
      d$formula <- if (is.null(unit_seq)) "REF" else ssr_formula(unit_seq, d$copies)
    }
  } else if (identical(scheme, "indel_size")) {
    amp <- marker$amplicon
    if (!is.null(amp) && all(c("ref_size", "alt_size") %in% names(amp))) {
      d <- tibble::tibble(
        allele = c("REF", "ALT"),
        size = c(amp$ref_size[1L], amp$alt_size[1L]),
        delta = c(0L, amp$alt_size[1L] - amp$ref_size[1L])
      )
      d$formula <- d$allele
    }
  }
  if (is.null(d) || !nrow(d) || anyNA(d$size)) {
    return(NULL)
  }
  d$label <- paste0(d$formula, " \u00b7 ", d$size, " bp")
  d$label[d$delta != 0L] <- paste0(
    d$label[d$delta != 0L], " (",
    ifelse(d$delta[d$delta != 0L] > 0L, "+", ""), d$delta[d$delta != 0L], ")"
  )
  d$allele <- factor(d$allele, levels = d$allele)
  fills <- c(REF = "#E7E5E4", ALT = "#FECACA")
  lo <- min(d$size) - max(1, diff(range(d$size)) * 0.08)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$size, y = .data$allele)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = lo, xend = .data$size, y = .data$allele, yend = .data$allele),
      colour = "grey70", linewidth = 0.45
    ) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$allele), shape = 21, size = 2.9, colour = "grey35") +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), hjust = -0.18, size = 2.2) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.42))) +
    ggplot2::labs(x = "fragment size (bp)", y = NULL) +
    ggplot2::theme_minimal(base_size = 7) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 6.5)
    )
}

spec_row <- function(feature, start, end, strand = "+", kind = "primer",
                     status = "ok", label = NA_character_, cut = NA_integer_) {
  bad <- is.null(start) || is.null(end) || length(start) != 1L || length(end) != 1L
  if (bad || is.na(start) || is.na(end)) {
    return(NULL)
  }
  tibble::tibble(
    feature = feature, start = as.integer(start), end = as.integer(end),
    strand = strand, kind = kind, status = status, label = label,
    cut = as.integer(cut)
  )
}

spec_bind <- function(rows) {
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(tibble::tibble(
      feature = character(), start = integer(), end = integer(),
      strand = character(), kind = character(), status = character(),
      label = character(), cut = integer()
    ))
  }
  purrr::list_rbind(rows)
}

# The map contract.  Coordinates are plus-strand/genomic; primer lengths come
# from the sequences, so the arrows match the real oligos.  Every scheme owns
# its method, in its own file; the engine only knows this generic.
marker_map_spec <- function(marker, scheme = NULL, ...) {
  UseMethod("marker_map_spec")
}

#' @method marker_map_spec default
#' @export
#' @noRd
marker_map_spec.default <- function(marker, scheme = NULL, ...) {
  spec_bind(list())
}

# Common amplicon/paired-primer geometry, shared by the scheme methods.
map_amplicon <- function(marker) {
  amp <- marker$amplicon
  if (!inherits(amp, "data.frame")) {
    amp <- tibble::tibble(start = amp$start, end = amp$end)
  }
  c(start = as.integer(amp$start[1L]), end = as.integer(amp$end[1L]))
}

#' The amplicon sequence of a marker, from the marker or the genome
#'
#' Reuses a stored amplicon sequence (including the screened product's own
#' sequence), otherwise slices the genome between the recorded amplicon
#' coordinates.  Returns `NULL` when neither is available, so the map keeps its
#' block without letters rather than failing.
#' @param marker the marker object.
#' @param scheme optional scheme id.
#' @param genome optional genome (`marker_genome` or `DNAStringSet`).
#' @return one character sequence, or `NULL`.
#' @keywords internal
#' @noRd
marker_amplicon_sequence <- function(marker, genome = NULL, span = NULL) {
  direct <- marker[["amplicon_seq"]]
  if (length(direct) && !is.na(direct[[1L]]) && nzchar(as.character(direct[[1L]]))) {
    return(as.character(direct[[1L]]))
  }
  pr <- marker[["products"]]
  if (!is.null(pr) && length(pr)) {
    for (d in pr) {
      if (is.null(d) || !nrow(d)) next
      take <- if ("intended" %in% names(d) && any(d$intended)) d[d$intended, , drop = FALSE] else d
      for (col in c("amplicon", "seq")) {
        if (col %in% names(take)) {
          v <- as.character(take[[col]][[1L]])
          if (!is.na(v) && nzchar(v)) {
            return(v)
          }
        }
      }
    }
  }
  amp <- marker[["amplicon"]]
  snp <- marker[["snp"]]
  tmpl <- marker[["template"]]
  is_amp <- is.data.frame(amp) && nrow(amp) && all(c("start", "end") %in% names(amp))
  coords <- if (!is.null(span) && length(span) == 2L && all(is.finite(span))) {
    as.numeric(span)
  } else if (is_amp) {
    c(as.numeric(amp$start[[1L]]), as.numeric(amp$end[[1L]]))
  } else {
    NULL
  }
  if (is.null(coords) || is.null(snp) || !nrow(snp)) {
    return(NULL)
  }
  if (!is.null(tmpl) && !is.null(tmpl$seq) && !is.null(tmpl$snp_i)) {
    win_start <- as.numeric(snp$pos[[1L]]) - as.numeric(tmpl$snp_i[[1L]]) + 1
    seq <- as.character(tmpl$seq)
    lo <- coords[[1L]] - win_start + 1
    hi <- coords[[2L]] - win_start + 1
    if (is.finite(lo) && is.finite(hi) && lo >= 1 && hi <= nchar(seq) && hi >= lo) {
      return(substr(seq, lo, hi))
    }
  }
  if (!is.null(genome)) {
    seq <- tryCatch(
      as.character(genome_seq(
        genome, as.character(snp$chrom[[1L]]),
        as.integer(coords[[1L]]), as.integer(coords[[2L]])
      )),
      error = function(e) NULL
    )
    if (!is.null(seq) && length(seq) == 1L && !is.na(seq) && nzchar(seq)) {
      return(seq)
    }
  }
  NULL
}

map_pair_spec <- function(forward, reverse, start, end) {
  fwd <- forward %||% ""
  rev <- reverse %||% ""
  if (!nchar(fwd) || !nchar(rev)) {
    return(list())
  }
  list(
    spec_row("forward", start, start + nchar(fwd) - 1L, "+", "primer"),
    spec_row("reverse", end - nchar(rev) + 1L, end, "-", "primer")
  )
}

# One constructor for every scheme map.  A scheme supplies feature rows and the
# sequence of each row; the renderer supplies geometry, colour, letter size and
# labels.  No scheme method should rebuild the amplicon row itself.
map_spec_rows <- function(amplicon, features = list(), sequences = list()) {
  # Shared ordering rule for every scheme: oligo rows (primers, probes, guides,
  # blockers) sit above the amplicon letters; site/tract/readout blocks sit
  # below the amplicon; plot_marker_map() puts variants/feature rows at the
  # bottom.  KASP plot_primers() keeps its own layout.
  amp <- spec_row("amplicon", amplicon[1L], amplicon[2L], "+", "amplicon")
  feat <- spec_bind(features)
  oligo_kinds <- c("primer", "seq", "probe", "guide", "blocker")
  above <- if (nrow(feat)) feat[feat$kind %in% oligo_kinds, , drop = FALSE] else feat
  below <- if (nrow(feat)) feat[!feat$kind %in% oligo_kinds, , drop = FALSE] else feat
  spec <- spec_bind(list(above, amp, below))
  spec$seq <- NA_character_
  for (nm in names(sequences)) {
    spec <- map_set_seq(spec, nm, sequences[[nm]])
  }
  spec
}

map_spec <- function(marker, features = list(), sequences = list()) {
  spec <- map_spec_rows(map_amplicon(marker), features, sequences)
  if ("amplicon" %in% spec$feature) {
    amp_seq <- marker_amplicon_sequence(marker)
    if (!is.null(amp_seq)) {
      spec <- map_set_seq(spec, "amplicon", amp_seq)
    }
  }
  spec
}

feature_clamp_n <- function(kind) {
  # only an actual primer has a 3' GC clamp; probes, guides, sites and blockers
  # are features, not directional oligos
  ifelse(kind %in% c("primer", "seq"), 5L, 0L)
}

# The KASP "nose" readout for every primer row: Tm text just past the 3' end
# and a status dot one step further out.
primer_nose_spec <- function(spec, scheme, span = range(c(spec$start, spec$end))) {
  primers <- spec[
    spec$kind %in% c("primer", "seq") & !is.na(spec$seq), ,
    drop = FALSE
  ]
  if (!nrow(primers)) {
    return(NULL)
  }
  tm <- rep(NA_real_, nrow(primers))
  # a lower-case primer is the same primer (ADR 0122): fold before asking
  dna <- grepl("^[ACGT]+$", toupper(primers$seq))
  if (any(dna)) {
    tm[dna] <- suppressWarnings(primer_tm(primers$seq[dna]))
  }
  primers <- primers[is.finite(tm), , drop = FALSE]
  tm <- tm[is.finite(tm)]
  if (!nrow(primers)) {
    return(NULL)
  }
  forward <- primers$strand == "+"
  tip <- ifelse(forward, primers$end, primers$start)
  off <- max(2L, round(diff(span) * 0.02))
  status <- vapply(seq_len(nrow(primers)), function(i) {
    win <- marker_tm_window(scheme, as.character(primers$feature[i]))
    if (is.null(win)) "neutral" else if (dplyr::between(tm[i], win[1L], win[2L])) "ok" else "broken"
  }, character(1))
  tibble::tibble(
    x = tip,
    y = primers$y,
    tm = tm,
    label = paste0(round(tm), "\u00b0C"),
    label_x = ifelse(forward, tip + off, tip - off),
    dot_x = ifelse(forward, tip + 2L * off, tip - 2L * off),
    hjust = ifelse(forward, 0, 1),
    status = status,
    off = off
  )
}

map_probe_rows <- function(probes, prefix = "probe") {
  if (is.null(probes) || !nrow(probes) || !all(c("start", "end") %in% names(probes))) {
    return(list())
  }
  cut_of <- function(i) {
    if (!"variant_pos" %in% names(probes)) {
      return(NA_integer_)
    }
    vp <- suppressWarnings(as.integer(probes$variant_pos[i]))
    if (is.na(vp)) NA_integer_ else vp - 1L
  }
  if ("allele" %in% names(probes)) {
    return(lapply(seq_len(nrow(probes)), function(i) {
      spec_row(
        paste(prefix, probes$allele[i]), probes$start[i], probes$end[i], "+", "probe",
        label = paste(prefix, probes$allele[i]), cut = cut_of(i)
      )
    }))
  }
  list(spec_row(prefix, probes$start[1L], probes$end[1L], "+", "probe", label = prefix, cut = cut_of(1L)))
}

# The hydrolysis-probe schemes (TaqMan, dPCR) share one map: paired primers plus
# one or more allele-specific probes.
probe_map_spec <- function(marker) {
  sp <- map_amplicon(marker)
  pr <- marker$probes
  sequences <- list(forward = marker$primers$forward, reverse = marker$primers$reverse)
  if (!is.null(pr) && all(c("allele", "probe") %in% names(pr))) {
    for (i in seq_len(nrow(pr))) {
      sequences[[paste0("probe ", pr$allele[i])]] <- pr$probe[i]
    }
  } else if (!is.null(pr) && "probe" %in% names(pr)) {
    sequences$probe <- pr$probe[1L]
  }
  map_spec(
    marker,
    features = c(map_pair_rows(marker, sp[["start"]], sp[["end"]]), map_probe_rows(pr)),
    sequences = sequences
  )
}

map_set_seq <- function(spec, feature, value) {
  i <- match(feature, spec$feature)
  if (!is.na(i) && length(value) && !is.na(value[1L])) {
    spec$seq[i] <- as.character(value[1L])
  }
  spec
}

#' @noRd
marker_map_assay <- function(marker, scheme = NULL, ...) {
  aa <- marker$assay[1L, ]
  if (identical(marker$scheme %||% scheme, "primer")) {
    strand <- as.character(aa$strand[[1L]] %||% "+")
    rows <- list(
      spec_row("forward", aa$as_alt_start[1L], aa$as_alt_end[1L], strand, "primer"),
      spec_row(
        "reverse", aa$com_start[1L], aa$com_end[1L],
        if (identical(strand, "+")) "-" else "+", "primer"
      )
    )
    return(map_spec_rows(
      amplicon = c(
        min(aa$as_alt_start[1L], aa$com_start[1L]),
        max(aa$as_alt_end[1L], aa$com_end[1L])
      ),
      features = rows,
      sequences = list(
        forward = as.character(aa$as_alt[[1L]]),
        reverse = as.character(aa$com[[1L]])
      )
    ))
  }
  map_spec_rows(
    amplicon = c(
      min(aa$as_start, aa$as_alt_start, aa$com_start),
      max(aa$as_end, aa$as_alt_end, aa$com_end)
    ),
    features = list(
      spec_row("AS-ref", aa$as_start[1L], aa$as_end[1L], aa$strand[1L], "primer"),
      spec_row("AS-alt", aa$as_alt_start[1L], aa$as_alt_end[1L], aa$strand[1L], "primer"),
      spec_row(
        "COM", aa$com_start[1L], aa$com_end[1L],
        if (aa$strand[1L] == "+") "-" else "+", "primer"
      )
    ),
    sequences = list(
      "AS-ref" = aa$as_ref, "AS-alt" = aa$as_alt, COM = aa$com
    )
  )
}
plot_marker_map <- function(marker, scheme, variants = NULL, genome = NULL, features = NULL) {
  spec <- marker_map_spec(marker, scheme)
  if (!nrow(spec)) {
    return(empty_plot())
  }
  if ("amplicon" %in% spec$feature) {
    ai <- match("amplicon", spec$feature)
    if (is.na(spec$seq[ai]) || !nzchar(spec$seq[ai])) {
      amp_seq <- marker_amplicon_sequence(
        marker, genome,
        span = c(spec$start[ai], spec$end[ai])
      )
      if (!is.null(amp_seq)) {
        spec <- map_set_seq(spec, "amplicon", amp_seq)
      }
    }
  }
  snp_pos <- marker$snp$pos[1L]
  span <- range(c(spec$start, spec$end))
  letter_size <- letter_size_for_map(span)
  pad <- max(1L, round(diff(span) * 0.03))
  has_hap <- !is.null(marker$haplotypes) && nrow(marker$haplotypes) > 0L
  # A haplotype table is richer than a SNP strip: when it exists, replace the
  # single-position track with the haplotype rows.  SSR uses its fragment track.
  if (!identical(scheme, "ssr") && !has_hap) {
    spec <- dplyr::bind_rows(spec, spec_row("variants", snp_pos, snp_pos, "+", "variant"))
  }
  if (!is.null(features)) {
    spec <- dplyr::bind_rows(spec, spec_row("feature", span[1L], span[2L], "+", "feature"))
  }
  spec$feature <- factor(spec$feature, levels = rev(unique(spec$feature)))
  # one numeric y for every layer: mixing numeric rects with discrete text rows
  # was what put letters/labels outside their boxes
  spec$y <- as.integer(spec$feature)
  spec$forward <- spec$strand == "+"
  nose <- primer_nose_spec(spec, scheme, span)
  if (!is.null(nose)) {
    pad <- max(pad, max(abs(nose$dot_x - nose$x), 1L) + 2L)
  }
  # Primers (and sequencing primers) are the only arrowheads.  Every other
  # marker element is the same neutral block: same fill, same outline, same
  # aligned letters; its type is carried only by the superscript tag.
  arrows <- spec[spec$kind %in% c("primer", "seq"), ]
  blocks <- spec[spec$kind %in% c("amplicon", "probe", "site", "tract", "guide", "blocker"), ]
  outline <- function(x) {
    ifelse(x$status == "broken", MARKER_STATUS[["broken"]], "grey45")
  }
  kinds <- unique(spec$kind)
  # a neutral block must still be visible on white, otherwise the letters look
  # unboxed; outline + a slightly darker fill carry the box
  fills <- stats::setNames(rep("#E7E5E4", length(kinds)), kinds)
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = tibble::tibble(x = span[1L], xend = span[2L]),
      ggplot2::aes(x = .data$x, xend = .data$xend, y = 1, yend = 1),
      colour = "grey75", linewidth = 0.2
    )
  if (nrow(arrows)) {
    p <- p + gggenes::geom_gene_arrow(
      data = arrows,
      ggplot2::aes(
        xmin = .data$start, xmax = .data$end, y = .data$y,
        forward = .data$forward, fill = .data$kind
      ),
      colour = outline(arrows), linewidth = 0.35
    )
  }
  if (nrow(blocks)) {
    p <- p + ggplot2::geom_rect(
      data = blocks,
      ggplot2::aes(
        xmin = .data$start, xmax = .data$end,
        ymin = .data$y - 0.25,
        ymax = .data$y + 0.25,
        fill = .data$kind
      ),
      colour = outline(blocks), linewidth = 0.4
    )
  }
  # the same letters layer as plot_primers(): grey sequence, bold GC clamp,
  # red SSR / inverted-repeat bases
  lrows <- spec[!is.na(spec$seq), ]
  if (nrow(lrows)) {
    letters <- purrr::list_rbind(lapply(seq_len(nrow(lrows)), function(i) {
      cut <- if ("cut" %in% names(lrows)) lrows$cut[i] else NA_integer_
      bases <- NULL
      if (!is.na(cut) && is.finite(cut) && nchar(lrows$seq[i]) > 0L) {
        pos <- min(nchar(lrows$seq[i]), max(1L, as.integer(cut) + 1L))
        bases <- tibble::tibble(pos = pos, face = "bold", colour = "#d7301f")
      }
      d <- oligo_letters(
        lrows$seq[i], lrows$start[i], lrows$end[i], lrows$strand[i] == "+",
        as.character(lrows$feature[i]),
        clamp_n = feature_clamp_n(lrows$kind[i]),
        bases = bases
      )
      d$size <- letter_size_for_feature(
        lrows$end[i] - lrows$start[i] + 1L, letter_size
      )
      d$y <- lrows$y[i]
      d
    }))
    p <- p + letters_layer(letters, size = letter_size) +
      ggplot2::scale_colour_identity()
  }
  # KASP-style nose readout on every primer/sequencing-primer arrow
  if (!is.null(nose) && nrow(nose)) {
    p <- p + ggplot2::geom_text(
      data = nose,
      ggplot2::aes(x = .data$label_x, y = .data$y, label = .data$label, hjust = .data$hjust),
      inherit.aes = FALSE, size = 2.1, colour = "black"
    )
    for (st in unique(nose$status)) {
      fill <- switch(st,
        ok = MARKER_STATUS[["ok"]],
        broken = MARKER_STATUS[["broken"]],
        "#A8A29E"
      )
      p <- p + ggplot2::geom_point(
        data = nose[nose$status == st, , drop = FALSE],
        ggplot2::aes(x = .data$dot_x, y = .data$y),
        inherit.aes = FALSE, shape = 21, size = 2.2,
        fill = fill, colour = "grey40"
      )
    }
  }
  # the target label: an SSR locus is a repeat, not a REF>ALT SNP
  snp <- marker$snp
  if (!identical(scheme, "ssr") && !has_hap && !is.null(snp) && nrow(snp)) {
    var_y <- spec$y[match("variants", as.character(spec$feature))]
    p <- p + ggplot2::geom_text(
      data = tibble::tibble(
        x = snp$pos[1L], y = var_y,
        label = paste0(snp$ref[1L], ">", snp$alt[1L])
      ),
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      inherit.aes = FALSE, vjust = -0.55, size = 2.2, colour = "firebrick"
    )
  }
  # One superscript hook for every non-primer element: `PAM`, `EcoRI TTS^AA`,
  # `(AC)5`, `probe REF`, `blocker`, ...  The label never sits on the letters.
  labs <- spec[!is.na(spec$label) & !spec$kind %in% c("primer", "seq"), , drop = FALSE]
  if (nrow(labs)) {
    # fixed offset: just above the block, still inside this row
    labs$y <- labs$y + 0.34
    p <- p + ggplot2::geom_text(
      data = labs,
      ggplot2::aes(x = (.data$start + .data$end) / 2, y = .data$y, label = .data$label),
      size = 2.0, colour = "#292524", vjust = 0, fontface = "bold"
    )
  }
  # feature track, same gggenes arrow as plot_primers()
  feat <- if (!is.null(features)) {
    normalise_features(
      features, span,
      chrom = if (!is.null(snp) && nrow(snp)) snp$chrom[1L] else NULL
    )
  } else {
    NULL
  }
  if (!is.null(feat)) {
    feat_y <- spec$y[match("feature", as.character(spec$feature))]
    p <- p + gggenes::geom_gene_arrow(
      data = feat,
      ggplot2::aes(xmin = .data$start, xmax = .data$end, y = feat_y, forward = .data$forward),
      fill = "grey72", colour = "grey40"
    )
    lab_feat <- feat[!is.na(feat$name), ]
    if (nrow(lab_feat)) {
      lab_feat$x <- (pmax(lab_feat$start, span[1L]) + pmin(lab_feat$end, span[2L])) / 2
      p <- p + ggplot2::geom_text(
        data = lab_feat,
        ggplot2::aes(x = .data$x, y = feat_y, label = .data$name),
        size = 2.1, fontface = "bold"
      )
    }
  }
  p <- p +
    ggplot2::geom_vline(xintercept = snp_pos, linetype = "dashed", colour = "grey40") +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::scale_y_continuous(
      breaks = spec$y[!duplicated(spec$y)],
      labels = as.character(spec$feature[!duplicated(spec$y)]),
      expand = ggplot2::expansion(add = 0.45)
    ) +
    ggplot2::coord_cartesian(xlim = c(span[1L] - pad, span[2L] + pad)) +
    ggplot2::labs(x = glue::glue("{marker$snp$chrom[1L]} position (bp)"), y = NULL) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(colour = "black", size = 7)
    )
  parts <- list(p)
  heights <- 2.5
  if (has_hap) {
    p_hap <- haplotype_layers(marker, snp, span)
    if (!is.null(p_hap)) {
      parts <- c(parts, list(p_hap))
      heights <- c(heights, 0.22 * length(unique(marker$haplotypes$haplotype)))
    }
  }
  if (!has_hap && !is.null(variants) && nrow(variants)) {
    vw <- variants_in_window(variants, marker$snp$chrom[1L], span)
    if (nrow(vw)) {
      if (!"consequence" %in% names(vw)) vw$consequence <- "variant"
      pv <- ggplot2::ggplot() +
        ggplot2::annotate("rect",
          xmin = min(vw$pos) - 0.5, xmax = max(vw$pos) + 0.5,
          ymin = 0.5, ymax = 1.5, fill = "grey95"
        ) +
        variant_points(vw, 1) +
        ggplot2::geom_point(
          data = marker$snp, ggplot2::aes(.data$pos, 1),
          shape = 21, fill = "firebrick", colour = "white", size = 2.4
        ) +
        ggplot2::scale_colour_brewer(palette = "Dark2", name = NULL) +
        ggplot2::scale_y_continuous(limits = c(0.6, 1.4), breaks = NULL) +
        ggplot2::coord_cartesian(xlim = c(span[1L] - pad, span[2L] + pad)) +
        ggplot2::labs(x = NULL, y = "variants") +
        ggplot2::theme_minimal(base_size = 7) +
        ggplot2::theme(
          legend.position = "none", panel.grid = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_blank(),
          axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank()
        )
      parts <- c(parts, list(pv))
      heights <- c(heights, 0.25)
    }
  }
  if (!is.null(marker$traps) || !is.null(marker$trap_hits)) {
    p_trap <- trap_layers(marker, snp, span, genome)
    if (!is.null(p_trap)) {
      n_trap <- if (is.data.frame(marker$traps)) {
        nrow(marker$traps)
      } else if (is.data.frame(marker$trap_hits)) {
        length(unique(marker$trap_hits$homolog_id))
      } else {
        1L
      }
      parts <- c(parts, list(p_trap))
      heights <- c(heights, 0.22 * max(1L, n_trap))
    }
  }
  if (length(parts) > 1L) {
    patchwork::wrap_plots(parts, ncol = 1, heights = heights)
  } else {
    p
  }
}

# One row per result class: either a `marker_figure()` layout (`kind`, optional
# `above`/`below` panels and `heights`) or a `custom` drawing handled below.
MARKER_PLOT_LAYOUTS <- list(
  marker_assay = list(custom = "assay"),
  marker_doomed = list(custom = "doomed"),
  marker_caps = list(
    kind = "caps", above = plot_caps_gel, heights = c(0.8, 1),
    title = "CAPS / dCAPS: gel, amplicon map, class gates"
  ),
  marker_arms = list(
    kind = "arms", above = plot_arms_gel, heights = c(0.8, 1),
    title = "ARMS: gel, primer map, class gates"
  ),
  marker_hrm = list(kind = "hrm", title = "HRM: amplicon map, class gates"),
  marker_taqman = list(kind = "taqman", title = "TaqMan: probes on the amplicon"),
  marker_castpcr = list(
    kind = "castpcr",
    title = "castPCR: mutant ASP, WT blocker, locus probe"
  ),
  marker_dpcr = list(kind = "dpcr", title = "dPCR: hydrolysis probes on the amplicon"),
  marker_snapshot = list(
    kind = "snapshot",
    title = "SNaPshot: extension primer at the variant"
  ),
  marker_lamp = list(kind = "lamp", title = "LAMP: F3/B3 outer, FIP/BIP inner arms"),
  marker_rpa = list(kind = "rpa", title = "RPA: primers and exo probe"),
  marker_crispr = list(kind = "crispr", title = "CRISPR-Dx: guide + PAM"),
  marker_sanger = list(kind = "sanger", title = "Sanger: amplicon and read primers"),
  marker_ssr = list(
    kind = "ssr", below = plot_fragment_readout, heights = c(1, 0.28),
    title = "SSR: repeat tract and fragment sizes"
  ),
  marker_indel_size = list(
    kind = "indel_size", below = plot_fragment_readout, heights = c(1, 0.28),
    title = "InDel size: REF/ALT products"
  ),
  marker_duplex = list(custom = "duplex"),
  marker_lax = list(custom = "lax")
)

marker_plot_layout <- function(spec, x, variants = NULL, genome = NULL, features = NULL) {
  custom <- spec$custom
  if (identical(custom, "assay")) {
    if (identical(x$scheme, "primer")) {
      return(marker_figure(
        x, "primer", variants %||% empty_variants(), genome, features,
        title = "Primer pair: local map + primer checks"
      ))
    }
    # plot_primers() already carries the ideogram AND the check column
    return(plot_primers(
      x, variants %||% empty_variants(), x$snp,
      genome = genome, features = features
    ))
  }
  if (identical(custom, "doomed")) {
    return(plot_doomed_target(
      x, variants %||% empty_variants(), x$snp,
      features = features
    ))
  }
  if (identical(custom, "duplex")) {
    maps <- lapply(x$assays, function(a) {
      if (inherits(a, "marker_assay")) {
        plot_marker_map(a, "kasp", variants, genome, features)
      } else {
        plot_doomed_target(a, variants %||% empty_variants(), a$snp)
      }
    })
    return(marker_composite(
      patchwork::wrap_plots(maps, ncol = 1), x, "duplex",
      "Duplex: two loci in one tube",
      genome = genome
    ))
  }
  if (identical(custom, "lax")) {
    if (is.null(x$base)) {
      return(empty_plot())
    }
    if (inherits(x$base, "marker_assay")) {
      base <- x$base
      if (is.null(base$haplotypes) && !is.null(x$haplotypes)) {
        base$haplotypes <- x$haplotypes
      }
      if (is.null(base$traps) && !is.null(x$traps)) base$traps <- x$traps
      if (is.null(base$trap_hits) && !is.null(x$trap_hits)) base$trap_hits <- x$trap_hits
      base$scheme <- "lax"
      return(plot_primers(
        base, variants %||% empty_variants(), base$snp,
        genome = genome, features = features
      ))
    }
    return(plot_doomed_target(x$base, variants %||% empty_variants(), x$base$snp))
  }
  marker_figure(
    x, spec$kind, variants, genome, features,
    above = if (is.null(spec$above)) NULL else spec$above(x),
    below = if (is.null(spec$below)) NULL else spec$below(x, spec$kind, genome),
    heights = spec$heights, title = spec$title
  )
}
