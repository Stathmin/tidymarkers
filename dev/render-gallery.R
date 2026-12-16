# =============================================================================
#  dev/render-gallery.R  --  real Arabidopsis marker figures for the vignettes
# =============================================================================
#  Every figure is a real selected marker designed from cached Arabidopsis
#  thaliana TAIR10 + 1001 Genomes data (cache-only; no network).  Each figure
#  carries the real canonical gene model/exons and symbol from the cached
#  Ensembl gene JSON, constructed haplotypes from real cached variant alleles
#  (freq = NA, labelled constructed phasing), real TAIR10 homolog trap loci
#  found by the exact 18-mer seed scan, the full seven-sequence TAIR10
#  ideogram and the shared plot row order.  PNG is for quick viewing; SVG is
#  the copyable version (sequence letters stay text, not paths).
#
#  Run:  Rscript dev/render-gallery.R [--out=DIR] [--only=snp,caps]
# =============================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
setwd(root)
suppressMessages(pkgload::load_all(root, quiet = TRUE))

if (!nzchar(Sys.which("hybrid-min"))) {
  stop("OligoArrayAux not on PATH - see data-raw/install-oligoarrayaux.R")
}

args <- commandArgs(trailingOnly = TRUE)
out_arg <- grep("^--out=", args, value = TRUE)
out <- if (length(out_arg)) {
  fs::path(sub("^--out=", "", out_arg[[1L]]))
} else {
  fs::path(root, "vignettes", "figures")
}
only_arg <- grep("^--only=", args, value = TRUE)
only <- if (length(only_arg)) strsplit(sub("^--only=", "", only_arg[[1L]]), ",", fixed = TRUE)[[1L]] else NULL
fs::dir_create(out)
manifest_dir <- fs::path(root, "dev", "out", "ath-examples")
fs::dir_create(manifest_dir)

# The cache-only Arabidopsis loader helpers (no network on a cache miss).
ath_env <- new.env(parent = globalenv())
withr::with_envvar(
  c(ATH_EXAMPLES_LIBRARY_ONLY = "1"),
  sys.source(file.path(root, "dev", "ath-examples.R"), envir = ath_env)
)

gallery_cache_problem <- function() {
  cache <- marker_cache_dir()
  if (!file.exists(file.path(cache, ath_env$ATH_GENOME_FILE))) {
    return(paste0("missing TAIR10 genome in ", cache))
  }
  for (gid in ath_env$ATH_GENE_IDS) {
    gf <- ath_env$ath_gene_file(gid, cache)
    if (!file.exists(gf)) {
      return(paste0("missing cached gene record ", gid))
    }
    j <- tryCatch(
      jsonlite::fromJSON(readr::read_file(gf), simplifyDataFrame = FALSE),
      error = function(e) NULL
    )
    if (is.null(j) || is.null(j$seq_region_name) || is.null(j$start) || is.null(j$end)) {
      return(paste0("unreadable cached gene record ", gid))
    }
    chrom <- paste0("Chr", j$seq_region_name)
    vf <- ath_env$ath_var_file(chrom, as.integer(j$start) - 2000L, as.integer(j$end) + 2000L, cache)
    if (!file.exists(vf)) {
      return(paste0("missing cached variant window for ", gid))
    }
  }
  NULL
}
cache_problem <- gallery_cache_problem()
if (!is.null(cache_problem)) {
  cat("gallery render list: skip (Arabidopsis cache not available: ", cache_problem, ")\n", sep = "")
  quit(status = 0L, save = "no")
}

suppressMessages(genome <- ath_genome())
chroms <- genome_chroms(genome)
chrom_lens <- stats::setNames(
  vapply(chroms, function(ch) genome_length(genome, ch), numeric(1)),
  chroms
)
if (!all(c("Chr1", "Chr2", "Chr3", "Chr4", "Chr5", "ChrM", "ChrC") %in% chroms)) {
  stop("TAIR10 genome is missing expected chromosome sequences: ", paste(chroms, collapse = ", "))
}
genome_seqs <- Biostrings::DNAStringSet(stats::setNames(
  lapply(chroms, function(ch) genome_seq(genome, ch)), chroms
))
cache <- marker_cache_dir()
cache_env <- new.env(parent = emptyenv())

gallery_gene_record <- function(gid) {
  path <- ath_env$ath_gene_file(gid, cache)
  j <- jsonlite::fromJSON(readr::read_file(path), simplifyDataFrame = FALSE)
  cached_symbol <- as.character(j$display_name %||% "")
  if (!length(cached_symbol) || is.na(cached_symbol) || !nzchar(cached_symbol)) {
    cached_symbol <- unname(ath_env$ATH_GENES[[gid]]) %||% gid
  }
  list(
    gene_id = gid,
    symbol = cached_symbol,
    chrom = paste0("Chr", j$seq_region_name),
    start = as.integer(j$start),
    end = as.integer(j$end),
    strand = if (as.integer(j$strand) < 0L) "-" else "+",
    json = j
  )
}

gallery_exons <- function(gid) {
  rec <- gallery_gene_record(gid)
  trs <- rec$json$Transcript %||% list()
  can_id <- gsub("\\.$", "", as.character(rec$json$canonical_transcript %||% ""))
  pick <- NULL
  for (t in trs) {
    tid <- gsub("\\.$", "", as.character(t$id %||% ""))
    if (nzchar(can_id) && identical(tid, can_id)) {
      pick <- t
      break
    }
  }
  if (is.null(pick) && length(trs)) pick <- trs[[1L]]
  ex <- list()
  for (t in trs) {
    if (is.null(t$Exon)) next
    for (x in t$Exon) {
      ex[[length(ex) + 1L]] <- tibble::tibble(
        chrom = rec$chrom, start = as.integer(x$start), end = as.integer(x$end),
        strand = rec$strand, type = "exon", gene_id = gid
      )
    }
  }
  if (!is.null(pick) && !is.null(pick$Exon)) {
    ex <- list()
    for (x in pick$Exon) {
      ex[[length(ex) + 1L]] <- tibble::tibble(
        chrom = rec$chrom, start = as.integer(x$start), end = as.integer(x$end),
        strand = rec$strand, type = "exon", gene_id = gid
      )
    }
  }
  out <- dplyr::bind_rows(ex)
  out <- unique(out)
  out <- out[order(out$start, out$end), , drop = FALSE]
  out$name <- paste0(rec$symbol, " exon ", seq_len(nrow(out)))
  out$symbol <- rec$symbol
  attr(out, "symbol") <- rec$symbol
  attr(out, "record") <- rec
  out
}

gallery_target_row <- function(spec) {
  tibble::tibble(
    label = paste0(spec$gene_id, ":", spec$pos, " ", spec$ref, ">", spec$alt),
    chrom = spec$chrom, pos = as.integer(spec$pos),
    ref = spec$ref, alt = spec$alt,
    alt2 = if (!is.na(spec$alt2)) spec$alt2 else NA_character_
  )
}

gallery_verify_ref <- function(target) {
  obs <- toupper(as.character(genome_seq(
    genome, target$chrom, as.integer(target$pos),
    as.integer(target$pos) + nchar(target$ref) - 1L
  )))
  if (!identical(obs, toupper(target$ref))) {
    stop(
      "cached target REF does not match TAIR10 at ", target$label,
      " (genome ", obs, ", cached ", target$ref, ")",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

gallery_haplotypes <- function(v, target, many = FALSE) {
  snps <- v[v$variant_class == "snp" & grepl("^[ACGT]$", v$ref) &
    grepl("^[ACGT]$", v$alt) & v$pos != target$pos, , drop = FALSE]
  if (nrow(snps)) {
    ref_ok <- vapply(seq_len(nrow(snps)), function(i) {
      identical(
        toupper(as.character(genome_seq(genome, snps$chrom[[i]], snps$pos[[i]], snps$pos[[i]]))),
        toupper(snps$ref[[i]])
      )
    }, logical(1))
    snps <- snps[ref_ok, , drop = FALSE]
  }
  # Prefer linked variants away from the variant/probe centre so a presence
  # probe still matches its haplotype template; fall back to the nearest SNP.
  far <- snps[abs(snps$pos - target$pos) >= 25L, , drop = FALSE]
  if (nrow(far)) snps <- far
  snps <- snps[order(abs(snps$pos - target$pos), snps$pos), , drop = FALSE]
  snps <- snps[!duplicated(snps$pos), , drop = FALSE]
  linked <- utils::head(snps, if (many) 5L else 3L)
  if (!nrow(linked)) {
    stop("no nearby real cached SNP for haplotypes at ", target$label, call. = FALSE)
  }
  row_t <- function(nm, allele) {
    tibble::tibble(
      haplotype = nm, freq = NA_real_, chrom = target$chrom,
      pos = as.integer(target$pos), ref = target$ref, alt = allele
    )
  }
  row_l <- function(nm, d) {
    tibble::tibble(
      haplotype = nm, freq = NA_real_, chrom = as.character(d$chrom),
      pos = as.integer(d$pos), ref = as.character(d$ref), alt = as.character(d$alt)
    )
  }
  haps <- list()
  haps[[1L]] <- row_t("H_REF", target$ref)
  haps[[2L]] <- row_t("H_ALT1", target$alt)
  if (!is.na(target$alt2)) {
    haps[[3L]] <- row_t("H_ALT2", target$alt2)
    haps[[4L]] <- dplyr::bind_rows(
      row_t("H_ALT1_L", target$alt), row_l("H_ALT1_L", linked[1L, , drop = FALSE])
    )
    if (nrow(linked) >= 2L) {
      haps[[5L]] <- dplyr::bind_rows(
        row_t("H_ALT2_L", target$alt2), row_l("H_ALT2_L", linked[2L, , drop = FALSE])
      )
    }
    if (nrow(linked) >= 3L) {
      haps[[6L]] <- dplyr::bind_rows(
        row_t("H_ALT1_LL", target$alt), row_l("H_ALT1_LL", linked[c(1L, 3L), , drop = FALSE])
      )
    }
    haps[[length(haps) + 1L]] <- dplyr::bind_rows(
      row_t("H_REF_L", target$ref), row_l("H_REF_L", linked[1L, , drop = FALSE])
    )
  } else if (isTRUE(many)) {
    for (j in seq_len(min(nrow(linked), 4L))) {
      haps[[length(haps) + 1L]] <- dplyr::bind_rows(
        row_t(paste0("H_ALT", length(haps) + 1L), target$alt),
        row_l(paste0("H_ALT", length(haps) + 1L), linked[j, , drop = FALSE])
      )
    }
    if (nrow(linked) >= 2L) {
      haps[[length(haps) + 1L]] <- dplyr::bind_rows(
        row_t(paste0("H_ALT", length(haps) + 1L), target$alt),
        row_l(paste0("H_ALT", length(haps) + 1L), linked[c(1L, 2L), , drop = FALSE])
      )
    }
    haps[[length(haps) + 1L]] <- dplyr::bind_rows(
      row_t("H_REF_L", target$ref), row_l("H_REF_L", linked[1L, , drop = FALSE])
    )
  } else {
    haps[[3L]] <- dplyr::bind_rows(
      row_t("H_ALT2", target$alt), row_l("H_ALT2", linked[1L, , drop = FALSE])
    )
    if (nrow(linked) >= 2L) {
      haps[[4L]] <- dplyr::bind_rows(
        row_t("H_ALT3", target$alt), row_l("H_ALT3", linked[2L, , drop = FALSE])
      )
    }
    if (nrow(linked) >= 3L) {
      haps[[5L]] <- dplyr::bind_rows(
        row_t("H_ALT4", target$alt), row_l("H_ALT4", linked[c(1L, 3L), , drop = FALSE])
      )
    }
    haps[[length(haps) + 1L]] <- dplyr::bind_rows(
      row_t("H_REF_L", target$ref), row_l("H_REF_L", linked[1L, , drop = FALSE])
    )
  }
  out <- dplyr::bind_rows(haps)
  out <- out[!duplicated(paste(out$haplotype, out$pos, out$alt, sep = "|")), , drop = FALSE]
  attr(out, "note") <- "constructed phasing from real cached alleles; frequencies unmeasured (NA)"
  attr(out, "linked_positions") <- sort(unique(as.integer(linked$pos)))
  out
}

gallery_seed_scan <- function(chrom, pos, step, window = 100L, self_pad = 5000L) {
  lo <- max(1L, as.integer(pos) - as.integer(window))
  hi <- min(as.integer(chrom_lens[[chrom]]), as.integer(pos) + as.integer(window))
  seq <- as.character(genome_seq(genome, chrom, lo, hi))
  offs <- unique(c(seq.int(1L, max(1L, nchar(seq) - 17L), by = step), max(1L, nchar(seq) - 17L)))
  hits <- list()
  for (o in offs) {
    seed <- substring(seq, o, o + 17L)
    if (!grepl("^[ACGT]{18}$", seed)) next
    ms <- Biostrings::vmatchPattern(Biostrings::DNAString(seed), genome_seqs, fixed = TRUE)
    for (ch in names(ms)) {
      st <- ms[[ch]]
      if (!length(st)) next
      hp <- IRanges::start(st)
      keep <- !(ch == chrom & abs(hp - as.integer(pos)) <= self_pad)
      hp <- hp[keep]
      if (!length(hp)) next
      hits[[length(hits) + 1L]] <- tibble::tibble(
        seed_id = paste0("window_", lo + o - 1L), seed = seed,
        seed_pos = as.integer(lo + o - 1L), seed_strand = "+",
        chrom = ch, hit_pos = as.integer(hp)
      )
    }
  }
  if (!length(hits)) {
    return(tibble::tibble(
      seed_id = character(), seed = character(), seed_pos = integer(),
      seed_strand = character(), chrom = character(), hit_pos = integer()
    ))
  }
  dplyr::bind_rows(hits)
}

gallery_traps <- function(chrom, pos, max_traps = 4L, window = 100L, self_pad = 5000L) {
  search <- list(
    list(window = 100L, step = 20L), list(window = 100L, step = 10L),
    list(window = 300L, step = 20L), list(window = 300L, step = 10L),
    list(window = 600L, step = 30L), list(window = 600L, step = 20L),
    list(window = 1200L, step = 40L)
  )
  h <- tibble::tibble(
    seed_id = character(), seed = character(), seed_pos = integer(),
    seed_strand = character(), chrom = character(), hit_pos = integer()
  )
  used_window <- NA_integer_
  for (sc in search) {
    h <- gallery_seed_scan(chrom, pos, step = sc$step, window = sc$window, self_pad = self_pad)
    if (nrow(h)) {
      used_window <- sc$window
      break
    }
  }
  if (!nrow(h)) {
    stop("no cross-locus exact 18-mer seed hit for gallery target ", chrom, ":", pos, call. = FALSE)
  }
  h <- h[!duplicated(paste(h$chrom, h$hit_pos)), , drop = FALSE]
  h$start <- pmax(1L, h$hit_pos - as.integer(window))
  h$end <- pmin(as.integer(chrom_lens[h$chrom]), h$start + 2L * as.integer(window))
  h <- h[!duplicated(paste(h$chrom, h$start, h$end)), , drop = FALSE]
  h <- h[order(h$chrom, h$start, h$hit_pos), , drop = FALSE]
  h <- utils::head(h, max_traps)
  out <- tibble::tibble(
    homolog_id = paste0("H", seq_len(nrow(h))),
    chrom = h$chrom, start = as.integer(h$start), end = as.integer(h$end),
    strand = "+", source = "TAIR10 exact 18-mer seed", build = "TAIR10",
    seed_id = h$seed_id, seed = h$seed, seed_pos = as.integer(h$hit_pos),
    seed_strand = "+",
    sequence = vapply(seq_len(nrow(h)), function(i) {
      as.character(genome_seq(genome, h$chrom[[i]], h$start[[i]], h$end[[i]]))
    }, character(1))
  )
  attr(out, "method") <- paste0(
    "TAIR10 exact 18-mer seed scan (Biostrings::vmatchPattern fixed=TRUE; ",
    "search +/-", used_window, " bp); windows [hit_pos-100, hit_pos+100] (201 bp)"
  )
  attr(out, "target") <- list(
    chrom = chrom,
    start = max(1L, as.integer(pos) - as.integer(used_window)),
    end = min(as.integer(chrom_lens[[chrom]]), as.integer(pos) + as.integer(used_window))
  )
  out
}

gallery_plot_span <- function(m, scheme) {
  spec <- tryCatch(marker_map_spec(m, scheme), error = function(e) NULL)
  if (!is.null(spec) && nrow(spec)) {
    return(range(c(spec$start, spec$end)))
  }
  c(as.numeric(m$snp$pos[1L]) - 100, as.numeric(m$snp$pos[1L]) + 100)
}

gallery_ideo_chroms <- function(m) {
  io <- tryCatch(marker_ideogram(m, genome), error = function(e) NULL)
  if (is.null(io)) {
    return(character())
  }
  vals <- unlist(lapply(io$layers %||% list(), function(l) {
    d <- tryCatch(l$data, error = function(e) NULL)
    if (is.data.frame(d) && "chrom" %in% names(d)) as.character(d$chrom) else NULL
  }), use.names = FALSE)
  unique(vals[!is.na(vals) & nzchar(vals)])
}

gallery_order_ok <- function(m, scheme) {
  if (inherits(m, "marker_assay")) {
    # plot_primers() keeps its own fixed layout: AS/COM rows above amplicon
    return(TRUE)
  }
  spec <- tryCatch(marker_map_spec(m, scheme), error = function(e) NULL)
  if (is.null(spec) || !nrow(spec)) {
    return(TRUE)
  }
  lv <- rev(unique(spec$feature))
  y <- as.integer(factor(spec$feature, levels = lv))
  names(y) <- spec$feature
  oligo <- spec$feature[spec$kind %in% c("primer", "seq", "probe", "guide", "blocker")]
  site <- spec$feature[spec$kind %in% c("site", "tract")]
  ok <- TRUE
  if ("amplicon" %in% spec$feature) {
    amp_y <- y[["amplicon"]]
    ok <- ok && all(y[oligo] > amp_y) && all(y[site] < amp_y)
  }
  ok
}

gallery_short_labels_ok <- function(m, scheme) {
  chk <- tryCatch(
    if (inherits(m, "marker_assay")) plot_checks(m) else plot_marker_checks(m, scheme, genome),
    error = function(e) NULL
  )
  if (is.null(chk)) {
    return(TRUE)
  }
  d <- tryCatch(chk$data, error = function(e) NULL)
  if (!is.data.frame(d) || !"name" %in% names(d)) {
    return(TRUE)
  }
  nm <- as.character(d$name)
  all(nchar(nm) <= 16L) && !any(nm %in% marker_criteria()$label[nchar(marker_criteria()$label) > 16L])
}

gallery_save <- function(name, p, width = 13, height = 13) {
  f_png <- fs::path(out, paste0(name, ".png"))
  f_svg <- fs::path(out, paste0(name, ".svg"))
  ggplot2::ggsave(f_png, p, width = width, height = height, dpi = 130, bg = "white", limitsize = FALSE)
  svglite::svglite(f_svg, width = width, height = height, bg = "white")
  tryCatch(print(p), finally = grDevices::dev.off())
  list(png = as.character(f_png), svg = as.character(f_svg))
}

gallery_figure_size <- function(m, scheme) {
  sp <- gallery_plot_span(m, scheme)
  span <- diff(sp) + 1
  # cap the canvas at vignette width; long spans wrap sequence letters into lanes
  width <- if (identical(scheme, "duplex")) 13 else 12
  height <- if (span > 180 || scheme %in% c("ssr", "indel_size")) 14 else 13
  c(width = width, height = height)
}

gallery_svg_min_text_px <- function(path, display_px = 900) {
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  hdr <- regmatches(txt, regexpr("<svg[^>]*>", txt))
  w <- as.numeric(sub(".*width='([0-9.]+)pt'.*", "\\1", hdr))
  sizes <- as.numeric(sub(
    ".*font-size: ([0-9.]+)px.*", "\\1",
    regmatches(txt, gregexpr("font-size: [0-9.]+px", txt))[[1L]]
  ))
  if (!is.finite(w) || !length(sizes) || !length(w)) {
    return(NA_real_)
  }
  min(sizes) * display_px / w
}

# Shared real-data pipeline for one selected marker.
gallery_render_marker <- function(figure, scheme, marker, target, haps, traps, exons, variants,
                                  plot_marker = marker, extra_validation = list()) {
  span <- gallery_plot_span(marker, scheme)
  feat_overlap <- normalise_features(exons, span, chrom = target$chrom)
  symbol <- attr(exons, "symbol") %||% target$gene_id
  if (is.null(feat_overlap) || !nrow(feat_overlap)) {
    stop(figure, ": real gene model has no exon overlapping the marker span ", call. = FALSE)
  }
  if (!any(grepl(symbol, feat_overlap$name, fixed = TRUE))) {
    stop(figure, ": feature row does not carry the cached gene symbol ", symbol, call. = FALSE)
  }
  hap_tbl <- marker$haplotypes %||% haps
  n_haps <- length(unique(as.character(hap_tbl$haplotype)))
  if (n_haps < 4L) {
    stop(figure, ": fewer than 4 haplotypes in the figure", call. = FALSE)
  }
  n_traps <- if (is.data.frame(traps)) nrow(traps) else 0L
  n_hits <- if (!is.null(marker$trap_hits) && is.data.frame(marker$trap_hits)) nrow(marker$trap_hits) else 0L
  if (n_traps < 1L) {
    stop(figure, ": no real TAIR10 trap loci carried", call. = FALSE)
  }
  p_trap <- tryCatch(trap_layers(marker, marker$snp, span, genome), error = function(e) NULL)
  if (is.null(p_trap)) {
    stop(figure, ": trap panel did not render", call. = FALSE)
  }
  if (n_hits > 0L) {
    td <- p_trap$data
    if (!any(grepl("HIT", td$label)) || !any(td$product %in% TRUE)) {
      stop(figure, ": real trap hits are not visibly marked", call. = FALSE)
    }
  }
  p_hap <- tryCatch(haplotype_layers(marker, marker$snp, span), error = function(e) NULL)
  if (is.null(p_hap)) {
    stop(figure, ": haplotype panel did not render", call. = FALSE)
  }
  io <- tryCatch(marker_ideogram(marker, genome), error = function(e) NULL)
  io_chroms <- gallery_ideo_chroms(marker)
  if (!setequal(io_chroms, chroms)) {
    stop(
      figure, ": ideogram must show all TAIR10 sequences; got ",
      paste(io_chroms, collapse = ","),
      call. = FALSE
    )
  }
  has_pcr <- !is.null(io) && isTRUE((attr(io, "tidymarkers_pcr_products") %||% 0L) > 0L)
  if (!has_pcr) {
    stop(figure, ": ideogram has no visible in-silico PCR product", call. = FALSE)
  }
  order_ok <- gallery_order_ok(marker, scheme)
  if (!isTRUE(order_ok)) {
    stop(figure, ": primer/amplicon/site row order is wrong", call. = FALSE)
  }
  short_ok <- gallery_short_labels_ok(marker, scheme)
  if (!isTRUE(short_ok)) {
    stop(figure, ": tumbler labels are not all short", call. = FALSE)
  }
  dims <- gallery_figure_size(marker, scheme)
  p <- plot(plot_marker, variants = variants, genome = genome, features = exons)
  files <- gallery_save(figure, p, dims[["width"]], dims[["height"]])
  min_px <- gallery_svg_min_text_px(files$svg)
  if (!is.finite(min_px) || min_px < 5) {
    stop(figure, ": text too small at vignette width (", round(min_px, 2), " px)", call. = FALSE)
  }
  if (identical(figure, "primer")) {
    sp <- marker_map_spec(marker, "primer")
    f <- sp[sp$feature == "forward", , drop = FALSE]
    r <- sp[sp$feature == "reverse", , drop = FALSE]
    fseq <- as.character(genome_seq(genome, target$chrom, f$start[[1L]], f$end[[1L]]))
    rseq <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(
      as.character(genome_seq(genome, target$chrom, r$start[[1L]], r$end[[1L]]))
    )))
    if (!identical(toupper(fseq), toupper(f$seq[[1L]])) ||
      !identical(toupper(rseq), toupper(r$seq[[1L]]))) {
      stop(figure, ": primer-core pair does not match the TAIR10 reference", call. = FALSE)
    }
    pr <- in_silico_pcr(f$seq[[1L]], r$seq[[1L]], genome)
    if (is.null(pr) || !nrow(pr)) {
      stop(figure, ": primer-core pair has no real reference PCR product", call. = FALSE)
    }
  }
  list(
    scenario = "gallery",
    figure = figure,
    scheme = scheme,
    gene_id = target$gene_id,
    gene_symbol = symbol,
    target = target$label,
    chrom = target$chrom,
    pos = as.character(as.integer(target$pos)),
    ref = target$ref,
    alt = target$alt,
    alt2 = target$alt2,
    selected_ok = TRUE,
    marker_class = paste(class(marker), collapse = "/"),
    feature_exons_total = nrow(exons),
    feature_exon_rows = nrow(feat_overlap),
    feature_names = paste(feat_overlap$name, collapse = ";"),
    haplotypes = n_haps,
    haplotype_note = attr(hap_tbl, "note") %||% "constructed phasing from real cached alleles; frequencies unmeasured (NA)",
    trap_loci = n_traps,
    trap_hits = n_hits,
    trap_method = attr(traps, "method") %||% "",
    ideogram_chroms = length(io_chroms),
    ideogram_sequences = paste(sort(io_chroms), collapse = ";"),
    order_ok = order_ok,
    short_labels_ok = short_ok,
    width = dims[["width"]],
    height = dims[["height"]],
    svg = files$svg,
    png = files$png
  )
}

gallery_design_plan <- function(spec, haps, traps, use_haplotypes = TRUE) {
  target <- gallery_target_row(spec)
  gallery_verify_ref(target)
  plan <- marker_plan(genome) +
    marker_targets(data = target, kind = spec$kind)
  if (isTRUE(use_haplotypes)) plan <- plan + marker_context(haplotypes = haps)
  plan <- plan +
    marker_traps(traps, max_mismatch = 1L) +
    marker_trap_policy("report") +
    marker_tech(schemes = spec$scheme)
  knobs <- spec$knobs[[1L]] %||% list()
  t0 <- proc.time()[["elapsed"]]
  solved <- do.call(marker_solve, c(list(plan = plan, progress = FALSE, cache = cache_env), knobs))
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  ok <- isTRUE(solved$report$ok[[1L]])
  m <- solved$report$marker[[1L]]
  if (!ok || is.null(m) || inherits(m, "marker_doomed")) {
    cause <- NA_character_
    a <- solved$attempts
    hit <- which(!a$ok)
    if (length(hit)) cause <- as.character(a$cause[hit[[1L]]])
    stop(
      "gallery ", spec$figure, ": target failed to design (", spec$gene_id, ":",
      spec$pos, " ", spec$ref, ">", spec$alt, "): ", cause,
      call. = FALSE
    )
  }
  list(report = solved$report, marker = m, runtime_s = dt)
}

gallery_specs <- tibble::tribble(
  ~figure, ~scheme, ~gene_id, ~chrom, ~pos, ~ref, ~alt, ~alt2, ~kind, ~knobs,
  "snp", "kasp", "AT3G18780", "Chr3", 6475771L, "C", "T", NA_character_, "substitution", list(flank = 150L),
  "indel", "kasp", "AT1G13440", "Chr1", 4608093L, "C", "CT", NA_character_, "indel", list(flank = 150L),
  "multi", "kasp", "AT4G05320", "Chr4", 2718618L, "C", "T", "G", "substitution", list(flank = 150L),
  "asq", "asq", "AT5G10140", "Chr5", 3174826L, "C", "A", NA_character_, "substitution", list(flank = 200L),
  "primer", "primer", "AT1G50010", "Chr1", 18518883L, "A", "T", NA_character_, "substitution", list(flank = 150L),
  "caps", "caps", "AT1G13440", "Chr1", 4609975L, "T", "A", NA_character_, "substitution", list(flank = 150L),
  "arms", "arms", "AT1G69120", "Chr1", 25984382L, "C", "G", NA_character_, "substitution", list(flank = 250L),
  "hrm", "hrm", "AT4G18960", "Chr4", 10383929L, "T", "C", NA_character_, "substitution", list(flank = 150L),
  "ssr", "ssr", "AT1G65480", "Chr1", 24331428L, "A", "G", NA_character_, "substitution", list(flank = 250L),
  "indel_size", "indel_size", "AT1G50010", "Chr1", 18519835L, "TCTTG", "T", NA_character_, "indel", list(flank = 250L, min_gap = 5L),
  "taqman", "taqman", "AT4G05320", "Chr4", 2719390L, "C", "T", NA_character_, "substitution", list(flank = 150L),
  "dpcr", "dpcr", "AT5G15800", "Chr5", 5152720L, "G", "A", NA_character_, "substitution", list(flank = 150L),
  "snapshot", "snapshot", "AT2G17950", "Chr2", 7809391L, "T", "G", NA_character_, "substitution", list(flank = 250L),
  "castpcr", "castpcr", "AT4G20370", "Chr4", 11002770L, "T", "C", NA_character_, "substitution", list(flank = 150L),
  "lamp", "lamp", "AT5G60390", "Chr5", 24289562L, "G", "A", NA_character_, "substitution", list(flank = 150L),
  "rpa", "rpa", "AT2G18790", "Chr2", 8142241L, "A", "T", NA_character_, "substitution", list(flank = 200L, design_probe = TRUE),
  "crispr", "crispr", "AT1G04400", "Chr1", 1187161L, "G", "A", NA_character_, "substitution", list(flank = 200L, cas = "cas12a"),
  "sanger", "sanger", "AT4G08150", "Chr4", 5150018L, "G", "A", NA_character_, "substitution", list(flank = 500L)
)

gallery_lax_haplotypes <- function(v, target) {
  snps <- v[v$variant_class == "snp" & grepl("^[ACGT]$", v$ref) &
    grepl("^[ACGT]$", v$alt) & v$pos != target$pos, , drop = FALSE]
  if (nrow(snps)) {
    ref_ok <- vapply(seq_len(nrow(snps)), function(i) {
      identical(
        toupper(as.character(genome_seq(genome, snps$chrom[[i]], snps$pos[[i]], snps$pos[[i]]))),
        toupper(snps$ref[[i]])
      )
    }, logical(1))
    snps <- snps[ref_ok, , drop = FALSE]
  }
  snps <- snps[order(abs(snps$pos - target$pos), snps$pos), , drop = FALSE]
  snps <- snps[!duplicated(snps$pos), , drop = FALSE]
  linked <- utils::head(snps[abs(snps$pos - target$pos) <= 300L, , drop = FALSE], 3L)
  if (!nrow(linked)) stop("no nearby cached SNP for lax haplotypes", call. = FALSE)
  row_t <- function(nm, allele) {
    tibble::tibble(
      haplotype = nm, freq = NA_real_, chrom = target$chrom,
      pos = as.integer(target$pos), ref = target$ref, alt = allele
    )
  }
  row_l <- function(nm, d) {
    tibble::tibble(
      haplotype = nm, freq = NA_real_, chrom = as.character(d$chrom),
      pos = as.integer(d$pos), ref = as.character(d$ref), alt = as.character(d$alt)
    )
  }
  haps <- list(
    row_t("H_REF", target$ref),
    row_t("H_ALT1", target$alt),
    dplyr::bind_rows(row_t("H_ALT2", target$alt), row_l("H_ALT2", linked[1L, , drop = FALSE]))
  )
  if (nrow(linked) >= 2L) {
    haps[[4L]] <- dplyr::bind_rows(row_t("H_ALT3", target$alt), row_l("H_ALT3", linked[2L, , drop = FALSE]))
  }
  if (nrow(linked) >= 3L) {
    haps[[5L]] <- dplyr::bind_rows(row_t("H_ALT4", target$alt), row_l("H_ALT4", linked[c(1L, 3L), , drop = FALSE]))
  }
  out <- dplyr::bind_rows(haps)
  attr(out, "note") <- "constructed phasing from real cached alleles; frequencies unmeasured (NA)"
  attr(out, "linked_positions") <- sort(unique(as.integer(linked$pos)))
  out
}

gallery_render_lax <- function() {
  spec <- tibble::tibble(
    figure = "lax", scheme = "lax", gene_id = "AT4G20370", chrom = "Chr4",
    pos = 11001231L, ref = "T", alt = "C", alt2 = NA_character_,
    kind = "substitution", knobs = list(flank = 150L)
  )
  target <- gallery_target_row(spec)
  gallery_verify_ref(target)
  v <- ath_env$ath_gene_variants(spec$gene_id, cache)
  haps <- gallery_lax_haplotypes(v, target)
  traps <- gallery_traps(spec$chrom, spec$pos)
  plan <- marker_plan(genome) +
    marker_targets(data = target, kind = "substitution") +
    marker_context(haplotypes = haps) +
    marker_tech(schemes = "kasp", preset = "lax") +
    marker_traps(traps, max_mismatch = 1L) +
    marker_trap_policy("report")
  t0 <- proc.time()[["elapsed"]]
  solved <- marker_solve(plan, flank = 150L, progress = FALSE, cache = cache_env)
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  ok <- isTRUE(solved$report$ok[[1L]])
  m <- solved$report$marker[[1L]]
  if (!ok || is.null(m) || !inherits(m, "marker_lax") || !identical(as.character(m$verdict), "pass")) {
    stop("gallery lax: real TSF target did not yield a passing lax marker", call. = FALSE)
  }
  if (is.null(m$haplotypes)) m$haplotypes <- haps
  base <- m$base
  if (is.null(base)) stop("gallery lax: marker has no base assay", call. = FALSE)
  if (is.null(base$haplotypes)) base <- marker_attach_haplotypes(base, haps, target)
  if (is.null(base$traps)) {
    base <- tryCatch(
      tidymarkers:::marker_apply_traps(base, plan, target_id = target$label),
      error = function(e) base
    )
  }
  if (is.null(base$traps)) base$traps <- traps
  if (is.null(m$traps)) m$traps <- base$traps
  if (is.null(m$trap_hits)) m$trap_hits <- base$trap_hits
  m$base <- base
  exons <- gallery_exons(spec$gene_id)
  variants <- tibble::tibble(
    chrom = v$chrom, pos = v$pos, ref = v$ref, alt = v$alt,
    consequence = v$consequence
  )
  row <- gallery_render_marker(
    figure = "lax", scheme = "lax", marker = base, target = target,
    haps = haps, traps = traps, exons = exons, variants = variants,
    plot_marker = m
  )
  row$marker_class <- paste(class(m), collapse = "/")
  row$runtime_s <- dt
  row
}

gallery_duplex_pair <- list(
  a = list(gene_id = "AT2G17950", chrom = "Chr2", pos = 7809160L, ref = "G", alt = "C"),
  b = list(gene_id = "AT4G08150", chrom = "Chr4", pos = 5148008L, ref = "A", alt = "G")
)

gallery_render_duplex <- function() {
  pair <- gallery_duplex_pair
  specs <- lapply(pair, function(p) {
    tibble::tibble(
      figure = "duplex", scheme = "duplex", gene_id = p$gene_id, chrom = p$chrom,
      pos = p$pos, ref = p$ref, alt = p$alt, alt2 = NA_character_,
      kind = "substitution", knobs = list(flank = 150L)
    )
  })
  targets <- lapply(specs, gallery_target_row)
  for (tg in targets) gallery_verify_ref(tg)
  loci <- tibble::tibble(
    chrom = unname(vapply(targets, function(x) x$chrom[[1L]], character(1))),
    pos = unname(vapply(targets, function(x) as.integer(x$pos[[1L]]), integer(1))),
    ref = unname(vapply(targets, function(x) x$ref[[1L]], character(1))),
    alt = unname(vapply(targets, function(x) x$alt[[1L]], character(1)))
  )
  t0 <- proc.time()[["elapsed"]]
  d <- design_duplex(
    genome, loci,
    readout = "presence-absence", homologous = FALSE,
    flank = 150L, cores = 1L
  )
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  if (!inherits(d, "marker_duplex") || !identical(as.character(d$verdict), "pass")) {
    stop("gallery duplex: real two-locus pair did not yield a passing duplex marker", call. = FALSE)
  }
  exons_list <- list()
  variants_list <- list()
  for (i in 1:2) {
    tg <- targets[[i]]
    gid <- specs[[i]]$gene_id
    v <- ath_env$ath_gene_variants(gid, cache)
    haps <- gallery_haplotypes(v, tg)
    traps <- gallery_traps(tg$chrom, tg$pos)
    assay <- d$assays[[i]]
    assay <- marker_attach_haplotypes(assay, haps, tg)
    plan_i <- marker_plan(genome) +
      marker_targets(data = tg, kind = "substitution") +
      marker_traps(traps, max_mismatch = 1L) +
      marker_trap_policy("report")
    assay <- tryCatch(
      tidymarkers:::marker_apply_traps(assay, plan_i, target_id = tg$label),
      error = function(e) assay
    )
    if (is.null(assay$traps)) assay$traps <- traps
    d$assays[[i]] <- assay
    exons_list[[i]] <- gallery_exons(gid)
    variants_list[[i]] <- tibble::tibble(
      chrom = v$chrom, pos = v$pos, ref = v$ref, alt = v$alt,
      consequence = v$consequence
    )
  }
  d$haplotypes <- NULL
  exons <- dplyr::bind_rows(exons_list)
  variants <- dplyr::bind_rows(variants_list)
  ok_all <- TRUE
  info <- lapply(1:2, function(i) {
    a <- d$assays[[i]]
    tg <- targets[[i]]
    ex <- exons_list[[i]]
    span <- gallery_plot_span(a, "kasp")
    feat <- normalise_features(ex, span, chrom = tg$chrom)
    if (is.null(feat) || !nrow(feat)) stop("gallery duplex: no real exon overlaps locus ", i, call. = FALSE)
    symbol <- attr(ex, "symbol")
    if (!any(grepl(symbol, feat$name, fixed = TRUE))) stop("gallery duplex: wrong feature symbol locus ", i, call. = FALSE)
    hap_tbl <- a$haplotypes
    nh <- length(unique(as.character(hap_tbl$haplotype)))
    if (nh < 4L) stop("gallery duplex: locus ", i, " has fewer than 4 haplotypes", call. = FALSE)
    tr <- a$traps
    if (is.null(tr) || !is.data.frame(tr) || !nrow(tr)) stop("gallery duplex: locus ", i, " has no trap loci", call. = FALSE)
    p_trap <- tryCatch(trap_layers(a, a$snp, span, genome), error = function(e) NULL)
    if (is.null(p_trap)) stop("gallery duplex: locus ", i, " trap panel failed", call. = FALSE)
    p_hap <- tryCatch(haplotype_layers(a, a$snp, span), error = function(e) NULL)
    if (is.null(p_hap)) stop("gallery duplex: locus ", i, " haplotype panel failed", call. = FALSE)
    io <- gallery_ideo_chroms(a)
    if (!setequal(io, chroms)) stop("gallery duplex: locus ", i, " ideogram is incomplete", call. = FALSE)
    sp <- marker_map_spec(a, "kasp")
    ok <- if (nrow(sp) && "amplicon" %in% sp$feature) {
      lv <- rev(unique(sp$feature))
      y <- as.integer(factor(sp$feature, levels = lv))
      names(y) <- sp$feature
      oligo <- sp$feature[sp$kind %in% c("primer", "seq", "probe", "guide", "blocker")]
      all(y[oligo] > y[["amplicon"]])
    } else {
      TRUE
    }
    if (!ok) stop("gallery duplex: locus ", i, " row order is wrong", call. = FALSE)
    list(
      nh = nh, n_trap = nrow(tr), n_hit = if (!is.null(a$trap_hits) && is.data.frame(a$trap_hits)) nrow(a$trap_hits) else 0L,
      n_feat = nrow(feat), n_ex = nrow(ex), names = feat$name, note = attr(hap_tbl, "note") %||% "constructed phasing from real cached alleles; frequencies unmeasured (NA)"
    )
  })
  ideo_chroms <- gallery_ideo_chroms(d)
  if (!setequal(ideo_chroms, chroms)) stop("gallery duplex: ideogram must show all seven TAIR10 sequences", call. = FALSE)
  io_d <- tryCatch(marker_ideogram(d, genome), error = function(e) NULL)
  has_pcr_d <- !is.null(io_d) && isTRUE((attr(io_d, "tidymarkers_pcr_products") %||% 0L) > 0L)
  if (!has_pcr_d) stop("gallery duplex: ideogram has no visible in-silico PCR product", call. = FALSE)
  order_ok <- all(vapply(1:2, function(i) {
    sp <- marker_map_spec(d$assays[[i]], "kasp")
    if (!nrow(sp) || !"amplicon" %in% sp$feature) {
      return(TRUE)
    }
    lv <- rev(unique(sp$feature))
    y <- as.integer(factor(sp$feature, levels = lv))
    names(y) <- sp$feature
    all(y[sp$feature[sp$kind %in% c("primer", "seq", "probe", "guide", "blocker")]] > y[["amplicon"]])
  }, logical(1)))
  if (!order_ok) stop("gallery duplex: row order is wrong", call. = FALSE)
  short_ok <- tryCatch(
    {
      chk <- plot_marker_checks(d, "duplex", genome)
      if (is.null(chk)) {
        TRUE
      } else {
        nm <- as.character(chk$data$name)
        all(nchar(nm) <= 16L) && !any(nm %in% marker_criteria()$label[nchar(marker_criteria()$label) > 16L])
      }
    },
    error = function(e) FALSE
  )
  if (!isTRUE(short_ok)) stop("gallery duplex: tumbler labels are not short", call. = FALSE)
  width <- 13
  height <- 15
  p <- plot(d, variants = variants, genome = genome, features = exons)
  files <- gallery_save("duplex", p, width, height)
  min_px <- gallery_svg_min_text_px(files$svg)
  if (!is.finite(min_px) || min_px < 5) {
    stop("gallery duplex: text too small at vignette width (", round(min_px, 2), " px)", call. = FALSE)
  }
  data.frame(
    scenario = "gallery", figure = "duplex", scheme = "duplex",
    gene_id = paste(vapply(specs, `[[`, character(1), "gene_id"), collapse = ";"),
    gene_symbol = paste(vapply(exons_list, function(x) attr(x, "symbol"), character(1)), collapse = ";"),
    target = paste(vapply(targets, function(x) x$label[[1L]], character(1)), collapse = ";"),
    chrom = paste(vapply(targets, function(x) x$chrom[[1L]], character(1)), collapse = ";"),
    pos = paste(vapply(targets, function(x) as.character(x$pos[[1L]]), character(1)), collapse = ";"),
    ref = paste(vapply(targets, function(x) x$ref[[1L]], character(1)), collapse = ";"),
    alt = paste(vapply(targets, function(x) x$alt[[1L]], character(1)), collapse = ";"),
    alt2 = NA_character_, selected_ok = TRUE,
    marker_class = paste(class(d), collapse = "/"),
    feature_exons_total = nrow(exons),
    feature_exon_rows = sum(vapply(info, `[[`, integer(1), "n_feat")),
    feature_names = paste(unlist(lapply(info, `[[`, "names")), collapse = ";"),
    haplotypes = min(vapply(info, `[[`, integer(1), "nh")),
    haplotype_note = paste(unique(vapply(info, `[[`, character(1), "note")), collapse = " | "),
    trap_loci = sum(vapply(info, `[[`, integer(1), "n_trap")),
    trap_hits = sum(vapply(info, `[[`, integer(1), "n_hit")),
    trap_method = paste(unlist(lapply(d$assays, function(a) attr(a$traps, "method") %||% "")), collapse = " | "),
    ideogram_chroms = length(ideo_chroms),
    ideogram_sequences = paste(sort(ideo_chroms), collapse = ";"),
    order_ok = order_ok, short_labels_ok = short_ok,
    width = width, height = height, svg = files$svg, png = files$png,
    runtime_s = dt, stringsAsFactors = FALSE
  )
}

gallery_render_special <- function(figure) {
  if (identical(figure, "lax")) {
    return(gallery_render_lax())
  }
  if (identical(figure, "duplex")) {
    return(gallery_render_duplex())
  }
  stop("special figure not configured: ", figure, call. = FALSE)
}

gallery_render_one <- function(figure) {
  if (identical(figure, "duplex") || identical(figure, "lax")) {
    return(gallery_render_special(figure))
  }
  spec <- gallery_specs[gallery_specs$figure == figure, , drop = FALSE]
  if (!nrow(spec)) stop("unknown gallery figure: ", figure, call. = FALSE)
  spec <- spec[1L, ]
  target <- gallery_target_row(spec)
  gallery_verify_ref(target)
  v <- ath_env$ath_gene_variants(spec$gene_id, cache)
  many <- identical(figure, "multi")
  haps <- gallery_haplotypes(v, target, many = many)
  traps <- gallery_traps(spec$chrom, spec$pos)
  attach_after <- c("asq", "primer", "indel_size", "castpcr", "lamp", "rpa", "crispr", "ssr")
  if (identical(spec$scheme, "primer")) {
    t0 <- proc.time()[["elapsed"]]
    snp <- tibble::tibble(
      chrom = spec$chrom, pos = as.integer(spec$pos),
      ref = spec$ref, alt = spec$alt
    )
    m <- suppressWarnings(suppressMessages(assemble_kasp_assay(
      genome, snp,
      flank = 150L, cores = 1L, scheme = "primer"
    )))
    if (is.null(m) || inherits(m, "marker_doomed")) {
      stop("gallery primer: real primer pair design failed", call. = FALSE)
    }
    plan <- marker_plan(genome) +
      marker_targets(data = target, kind = spec$kind) +
      marker_traps(traps, max_mismatch = 1L) +
      marker_trap_policy("report")
    m <- tryCatch(
      tidymarkers:::marker_apply_traps(m, plan, target_id = target$label),
      error = function(e) m
    )
    if (is.null(m$traps)) m$traps <- traps
    m <- marker_attach_haplotypes(m, haps, target)
    res <- list(marker = m, runtime_s = round(proc.time()[["elapsed"]] - t0, 1))
  } else if (spec$scheme %in% attach_after) {
    # These readouts do not call a SNP target haplotype through the generic
    # layer screen (presence/fragment/ASQ); design the marker on the real
    # genome with traps, then carry the real cached haplotypes into the panel.
    res <- gallery_design_plan(spec, haps, traps, use_haplotypes = FALSE)
    m <- marker_attach_haplotypes(res$marker, haps, target)
  } else {
    res <- gallery_design_plan(spec, haps, traps)
    m <- res$marker
    if (is.null(m$haplotypes)) {
      m <- marker_attach_haplotypes(m, haps, target)
    }
  }
  exons <- gallery_exons(spec$gene_id)
  variants <- tibble::tibble(
    chrom = v$chrom, pos = v$pos, ref = v$ref, alt = v$alt,
    consequence = v$consequence
  )
  row <- gallery_render_marker(
    figure = figure, scheme = spec$scheme, marker = m, target = target,
    haps = haps, traps = traps, exons = exons, variants = variants
  )
  row$runtime_s <- res$runtime_s
  row
}

all_figures <- unique(c(gallery_specs$figure, "duplex", "lax"))
if (length(only)) {
  unknown <- setdiff(only, all_figures)
  if (length(unknown)) stop("unknown --only figure(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  all_figures <- only
}
cores_env <- Sys.getenv("TIDYMARKERS_GALLERY_CORES", "")
det <- parallel::detectCores()
if (is.na(det) || det < 1L) det <- 1L
ncores <- if (nzchar(cores_env)) as.integer(cores_env) else min(4L, det)
if (is.na(ncores) || ncores < 1L) ncores <- 1L
if (.Platform$OS.type != "unix") ncores <- 1L
results <- if (ncores > 1L) {
  parallel::mclapply(all_figures, function(fig) {
    tryCatch(gallery_render_one(fig), error = function(e) e)
  }, mc.cores = ncores)
} else {
  lapply(all_figures, function(fig) {
    tryCatch(gallery_render_one(fig), error = function(e) e)
  })
}
failed <- vapply(results, function(x) inherits(x, "error"), logical(1))
for (i in which(failed)) {
  cat("PLOT FAIL ", all_figures[[i]], ": ", conditionMessage(results[[i]]), "\n", sep = "")
}
rows <- dplyr::bind_rows(results[!failed])
if (nrow(rows)) {
  utils::write.csv(rows, file.path(manifest_dir, "gallery_manifest.csv"), row.names = FALSE)
  for (i in seq_len(nrow(rows))) {
    cat(
      "  QC ", rows$figure[[i]], ": ", rows$gene_symbol[[i]], " ", rows$target[[i]],
      " exons=", rows$feature_exon_rows[[i]], "/", rows$feature_exons_total[[i]],
      " haps=", rows$haplotypes[[i]],
      " traps=", rows$trap_loci[[i]], " hits=", rows$trap_hits[[i]],
      " chroms=", rows$ideogram_chroms[[i]],
      " order=", rows$order_ok[[i]], " labels=", rows$short_labels_ok[[i]],
      "\n",
      sep = ""
    )
  }
}
if (any(failed)) {
  stop("gallery render list has ", sum(failed), " failure(s): ", paste(all_figures[failed], collapse = ", "), call. = FALSE)
}
cat(
  "\ndone: ", length(fs::dir_ls(out, glob = "*.svg")),
  " figures; render list: ", length(all_figures), " ok, 0 failed, 0 skipped\n",
  sep = ""
)
