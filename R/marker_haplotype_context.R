# =============================================================================
#  marker_haplotype_context.R  --  unique context-signature haplotype groups
# =============================================================================
#  The population table is a long table of phased haplotypes over a wide
#  context.  Analysis and display only need the unique allele signatures in the
#  target context window: haplotypes with the same signature share one primer
#  template and one frequency, while variants outside the window do not split
#  them.  The full source table and the sample->haplotype map stay intact; this
#  layer adds the compressed signature groups and their real sample membership.

#' Check and normalise the context window around a target
#' @keywords internal
#' @noRd
haplotype_context_window <- function(snp, window = NULL) {
  pos <- as.integer(snp$pos[[1L]])
  if (is.null(window)) {
    window <- c(pos - max(KASP_AS_LENGTHS), pos + max(KASP_AS_LENGTHS))
  }
  if (!is.numeric(window) || !length(window) %in% c(1L, 2L) || anyNA(window)) {
    abort_msg("`window` must be one or two finite bp values.")
  }
  if (length(window) == 1L) {
    window <- c(pos - window, pos + window)
  }
  lo <- as.integer(floor(min(window)))
  hi <- as.integer(ceiling(max(window)))
  if (lo < 1L) lo <- 1L
  if (hi < pos) hi <- pos
  if (lo > pos) lo <- pos
  c(lo, hi)
}

#' The context signature of one haplotype
#' @keywords internal
#' @noRd
haplotype_context_signature <- function(h, hp, snp, lo, hi) {
  tgt <- h[h$haplotype == hp & h$pos == snp$pos, , drop = FALSE]
  base <- if (nrow(tgt)) {
    toupper(as.character(tgt$alt[[1L]]))
  } else {
    toupper(as.character(snp$ref[[1L]]))
  }
  d <- h[
    h$haplotype == hp & h$pos != snp$pos & h$pos >= lo & h$pos <= hi,
    c("pos", "ref", "alt"),
    drop = FALSE
  ]
  d <- d[!duplicated(d), , drop = FALSE]
  flank <- if (nrow(d)) {
    d <- d[order(d$pos, d$ref, d$alt), , drop = FALSE]
    paste(d$pos, toupper(d$ref), toupper(d$alt), sep = ">")
  } else {
    character()
  }
  sig <- paste(
    c(paste0(snp$pos, ":", toupper(as.character(snp$ref[[1L]])), ">", base), flank),
    collapse = ";"
  )
  list(base = base, flank = flank, signature = sig)
}

#' Compress haplotypes to unique context-signature groups
#'
#' Groups the haplotypes of one chromosome by the alleles they carry at the
#' target and inside `window`; variants outside `window` never split a group.
#' Each group keeps its member haplotype ids, summed frequency (NA for an
#' entirely unmeasured cohort), real sample ids/counts when `sample_map` is
#' supplied, and the target allele / AS primer it maps to.  The full source
#' table and sample map are returned alongside the groups, not discarded.
#' @keywords internal
#' @noRd
haplotype_context_compress <- function(haplotypes, snp, window = NULL,
                                       sample_map = NULL,
                                       hits = NULL,
                                       max_groups = 8L) {
  max_groups <- as.integer(max_groups[[1L]])
  if (is.na(max_groups) || max_groups < 1L) {
    abort_msg("`max_groups` must be one positive whole number.")
  }
  h <- haplotypes_on_snp(normalise_haplotypes(haplotypes), snp)
  win <- haplotype_context_window(snp, window)
  lo <- win[[1L]]
  hi <- win[[2L]]
  chrom <- as.character(snp$chrom[[1L]])

  map <- NULL
  if (!is.null(sample_map)) {
    if (!is.data.frame(sample_map)) {
      abort_msg("`sample_map` must be a data frame.")
    }
    need_cols(sample_map, c("sample", "haplotype_index", "chrom", "haplotype"),
      arg = "sample_map"
    )
    map <- tibble::tibble(
      sample = as.character(sample_map$sample),
      haplotype_index = suppressWarnings(as.integer(sample_map$haplotype_index)),
      chrom = as.character(sample_map$chrom),
      haplotype = as.character(sample_map$haplotype)
    )
    map <- map[map$chrom == chrom, , drop = FALSE]
    blank_map <- anyNA(map$sample) || any(!nzchar(map$sample))
    blank_map <- blank_map || anyNA(map$haplotype) || any(!nzchar(map$haplotype))
    if (blank_map) {
      abort_msg("`sample_map` needs non-blank sample and haplotype ids.")
    }
    if (anyNA(map$haplotype_index) || any(!map$haplotype_index %in% c(1L, 2L))) {
      abort_msg("`sample_map$haplotype_index` must be 1 or 2.")
    }
    if (anyDuplicated(paste(map$sample, map$chrom, map$haplotype_index, sep = "\r")) > 0L) {
      abort_msg("`sample_map` repeats a sample/chromosome/haplotype index.")
    }
    if (nrow(map)) {
      per_sample <- table(map$sample)
      if (any(per_sample != 2L)) {
        abort_msg("Each sample must map to exactly two haplotypes on a chromosome.")
      }
    }
  }

  has_map <- !is.null(map) && nrow(map) > 0L
  hp_h <- unique(as.character(h$haplotype))
  hp_map <- if (is.null(map)) character() else unique(map$haplotype)
  hp_universe <- unique(c(hp_h, hp_map))
  freqs <- if (nrow(h)) {
    unique(h[, c("haplotype", "freq"), drop = FALSE])
  } else {
    tibble::tibble(haplotype = character(), freq = numeric())
  }
  measured <- nrow(freqs) > 0L && all(!is.na(freqs$freq))
  freq_by_hap <- stats::setNames(rep(NA_real_, length(hp_universe)), hp_universe)
  residual <- 0
  if (measured) {
    freq_by_hap[as.character(freqs$haplotype)] <- as.numeric(freqs$freq)
    nonref_sum <- sum(freq_by_hap[hp_h])
    residual <- 1 - nonref_sum
    if (residual < -1e-6) {
      abort_msg("Haplotype frequencies sum above 1 on this chromosome.")
    }
    residual <- max(0, residual)
    map_only <- setdiff(hp_map, hp_h)
    if (length(map_only)) {
      counts <- table(map$haplotype)[map_only] / nrow(map)
      if (abs(sum(as.numeric(counts)) - residual) > 1e-6) {
        abort_msg("Sample-map frequencies disagree with the haplotype table.")
      }
      freq_by_hap[map_only] <- as.numeric(counts)
    } else if (residual > 1e-6) {
      all_ref <- paste0("chr", chrom, "_H0000")
      if (!all_ref %in% hp_universe) {
        hp_universe <- c(hp_universe, all_ref)
        freq_by_hap[all_ref] <- residual
      } else {
        freq_by_hap[all_ref] <- freq_by_hap[[all_ref]] + residual
      }
    } else if (has_map) {
      # every sample haplotype must resolve to a known haplotype
      unknown <- setdiff(unique(map$haplotype), hp_universe)
      if (length(unknown)) {
        abort_msg("Sample-map names a haplotype absent from the haplotype table.")
      }
    }
    if (has_map) {
      counts <- table(map$haplotype) / nrow(map)
      common <- intersect(names(counts), hp_h)
      if (length(common)) {
        expected <- as.numeric(freqs$freq[match(common, freqs$haplotype)])
        if (any(abs(as.numeric(counts[common]) - expected) > 1e-6)) {
          abort_msg("Sample-map frequencies disagree with the haplotype table.")
        }
      }
      if (abs(sum(counts) - 1) > 1e-6) {
        abort_msg("Sample-map rows do not cover all haplotypes on the chromosome.")
      }
    }
  }

  if (!length(hp_universe)) {
    out <- tibble::tibble(
      chrom = character(), group_id = character(), signature = character(), representative = character(),
      target_allele = character(), primer = character(), freq = numeric(),
      n_haplotypes = integer(), n_sample_haplotypes = integer(),
      n_samples = integer(), member_haplotypes = list(),
      member_samples = list(), context_snps = character(),
      n_context_variants = integer(), primer_role = character(),
      flanking_primers = character(), readout_class = character(),
      readout_simulated = logical()
    )
    attr(out, "window") <- win
    attr(out, "measured") <- measured
    attr(out, "frequency_sum") <- 0
    attr(out, "sample_map") <- map
    return(list(
      groups = out, display = out, window = win, measured = measured,
      frequency_sum = 0, sample_map = map,
      input_haplotypes = character(), input_sample_haplotypes = 0L,
      input_freq_sum = if (measured) 0 else NA_real_
    ))
  }

  sigs <- lapply(hp_universe, function(hp) {
    haplotype_context_signature(h, hp, snp, lo, hi)
  })
  names(sigs) <- hp_universe
  keys <- vapply(sigs, `[[`, character(1), "signature")
  ord_keys <- sort(unique(keys))
  rows <- lapply(ord_keys, function(key) {
    members <- sort(hp_universe[keys == key])
    first <- sigs[[members[[1L]]]]
    freq <- if (measured) sum(freq_by_hap[members]) else NA_real_
    member_samples <- if (is.null(map)) {
      character()
    } else {
      sort(unique(map$sample[map$haplotype %in% members]))
    }
    n_sample_haps <- if (is.null(map)) {
      NA_integer_
    } else {
      as.integer(sum(map$haplotype %in% members))
    }
    primer <- NA_character_
    if (is.data.frame(hits) && nrow(hits) && all(c("haplotype", "primer") %in% names(hits))) {
      at <- hits$haplotype %in% members & !is.na(hits$primer) & nzchar(as.character(hits$primer))
      if (any(at)) {
        primer <- paste(sort(unique(as.character(hits$primer[at]))), collapse = ";")
      }
    }
    tibble::tibble(
      chrom = chrom,
      signature = key,
      representative = members[[1L]],
      target_allele = first$base,
      primer = primer,
      freq = freq,
      n_haplotypes = length(members),
      n_sample_haplotypes = n_sample_haps,
      n_samples = if (is.null(map)) NA_integer_ else length(member_samples),
      member_haplotypes = list(members),
      member_samples = list(member_samples),
      context_snps = key,
      n_context_variants = length(first$flank),
      primer_role = NA_character_, flanking_primers = NA_character_,
      readout_class = NA_character_, readout_simulated = NA
    )
  })
  groups <- dplyr::bind_rows(rows)
  groups$group_id <- paste0("sig", seq_len(nrow(groups)))
  groups <- groups[, c(
    "chrom", "group_id", "signature", "representative", "target_allele", "primer",
    "freq", "n_haplotypes", "n_sample_haplotypes", "n_samples",
    "member_haplotypes", "member_samples", "context_snps",
    "n_context_variants", "primer_role", "flanking_primers",
    "readout_class", "readout_simulated"
  )]
  groups$remainder <- FALSE
  if (is.null(map)) {
    for (i in seq_len(nrow(groups))) {
      groups$member_samples[[i]] <- character()
    }
  }
  freq_sum <- if (measured) sum(groups$freq) else NA_real_
  if (measured && abs(freq_sum - 1) > 1e-6 && has_map) {
    abort_msg("Compressed context-signature frequencies do not sum to 1.")
  }
  if (measured && abs(freq_sum - 1) > 1e-6 && !has_map) {
    expected <- sum(freqs$freq)
    if (freq_sum < expected - 1e-6 || freq_sum > 1 + 1e-6) {
      abort_msg("Compressed context-signature frequencies disagree with the input.")
    }
  }
  if (measured && freq_sum < 1 - 1e-6 && !has_map) {
    # no all-REF row was representable in the long table: the remainder is an
    # implicit REF group when the input is measured and below 1
    rem <- 1 - freq_sum
    if (rem > 1e-6) {
      base_sig <- haplotype_context_signature(
        tibble::tibble(
          haplotype = character(), freq = numeric(), chrom = character(),
          pos = integer(), ref = character(), alt = character()
        ), "all_ref", snp, lo, hi
      )
      exist <- which(groups$signature == base_sig$signature)
      if (length(exist)) {
        groups$freq[[exist[[1L]]]] <- groups$freq[[exist[[1L]]]] + rem
      } else {
        groups <- dplyr::bind_rows(groups, tibble::tibble(
          chrom = chrom,
          group_id = paste0("sig", nrow(groups) + 1L),
          signature = base_sig$signature,
          representative = "all-REF",
          target_allele = base_sig$base,
          primer = NA_character_,
          freq = rem,
          n_haplotypes = 0L,
          n_sample_haplotypes = NA_integer_,
          n_samples = NA_integer_,
          member_haplotypes = list(character()),
          member_samples = list(character()),
          context_snps = base_sig$signature,
          n_context_variants = length(base_sig$flank),
          primer_role = NA_character_, flanking_primers = NA_character_,
          readout_class = NA_character_, readout_simulated = NA,
          remainder = FALSE
        ))
      }
    }
  }

  ordered <- order(
    if (measured) -groups$freq else rep(0, nrow(groups)),
    groups$signature
  )
  groups <- groups[ordered, , drop = FALSE]
  display <- haplotype_context_display(groups, max_groups = max_groups)
  attr(groups, "window") <- win
  attr(groups, "measured") <- measured
  attr(groups, "frequency_sum") <- if (measured) sum(groups$freq) else NA_real_
  attr(groups, "sample_map") <- map
  list(
    groups = groups,
    display = display,
    window = win,
    measured = measured,
    frequency_sum = if (measured) sum(groups$freq) else NA_real_,
    sample_map = map,
    input_haplotypes = hp_h,
    input_sample_haplotypes = if (is.null(map)) 0L else nrow(map),
    input_freq_sum = if (measured) sum(freqs$freq) else NA_real_
  )
}

#' Collapse a signature group table to a small deterministic display table
#' @keywords internal
#' @noRd
haplotype_context_display <- function(groups, max_groups = 8L) {
  max_groups <- as.integer(max_groups[[1L]])
  if (nrow(groups) <= max_groups) {
    return(groups)
  }
  keep_n <- max(1L, max_groups - 1L)
  ordered <- order(
    if (all(is.na(groups$freq))) rep(0, nrow(groups)) else -groups$freq,
    groups$signature
  )
  groups <- groups[ordered, , drop = FALSE]
  keep <- groups[seq_len(keep_n), , drop = FALSE]
  rest <- groups[-seq_len(keep_n), , drop = FALSE]
  remain <- tibble::tibble(
    chrom = if ("chrom" %in% names(rest)) rest$chrom[[1L]] else NA_character_,
    group_id = "other",
    signature = paste0("other (", nrow(rest), " signatures)"),
    representative = paste0(nrow(rest), " signatures"),
    target_allele = NA_character_,
    primer = NA_character_,
    freq = if (all(is.na(rest$freq))) NA_real_ else sum(rest$freq),
    n_haplotypes = sum(rest$n_haplotypes),
    n_sample_haplotypes = if (all(is.na(rest$n_sample_haplotypes))) {
      NA_integer_
    } else {
      sum(rest$n_sample_haplotypes[!is.na(rest$n_sample_haplotypes)])
    },
    n_samples = if (all(is.na(rest$n_samples))) {
      NA_integer_
    } else {
      length(unique(unlist(rest$member_samples, use.names = FALSE)))
    },
    member_haplotypes = list(sort(unique(unlist(rest$member_haplotypes, use.names = FALSE)))),
    member_samples = list(sort(unique(unlist(rest$member_samples, use.names = FALSE)))),
    context_snps = NA_character_,
    n_context_variants = NA_integer_,
    primer_role = NA_character_, flanking_primers = NA_character_,
    readout_class = NA_character_, readout_simulated = NA,
    remainder = TRUE
  )
  out <- dplyr::bind_rows(keep, remain)
  out
}

#' Build the compressed long haplotype table for a context group table
#'
#' One row per ALT allele in the context window per signature group; the target
#' row carries the group's target base (the REF group carries ref=alt) so the
#' group's summed frequency is present without becoming a false ALT carrier.
#' @keywords internal
#' @noRd
haplotype_context_long <- function(comp, haplotypes, snp) {
  h <- haplotypes_on_snp(normalise_haplotypes(haplotypes), snp)
  groups <- comp$groups
  win <- comp$window
  out <- list()
  for (i in seq_len(nrow(groups))) {
    g <- groups[i, , drop = FALSE]
    rep_hp <- g$representative[[1L]]
    rows <- h[
      h$haplotype == rep_hp & h$pos != snp$pos &
        h$pos >= win[[1L]] & h$pos <= win[[2L]],
      c("chrom", "pos", "ref", "alt"),
      drop = FALSE
    ]
    rows <- rows[!duplicated(rows), , drop = FALSE]
    tgt <- tibble::tibble(
      chrom = as.character(snp$chrom[[1L]]), pos = as.integer(snp$pos[[1L]]),
      ref = toupper(as.character(snp$ref[[1L]])),
      alt = toupper(as.character(g$target_allele[[1L]]))
    )
    rows <- dplyr::bind_rows(tgt, rows)
    if (!nrow(rows)) next
    out[[length(out) + 1L]] <- tibble::tibble(
      haplotype = rep(g$group_id[[1L]], nrow(rows)),
      freq = rep(g$freq[[1L]], nrow(rows)),
      chrom = rows$chrom, pos = as.integer(rows$pos),
      ref = rows$ref, alt = rows$alt
    )
  }
  if (!length(out)) {
    return(tibble::tibble(
      haplotype = character(), freq = numeric(), chrom = character(),
      pos = integer(), ref = character(), alt = character()
    ))
  }
  dplyr::bind_rows(out)
}

#' The context window of a designed marker (amplicon/primer span)
#' @keywords internal
#' @noRd
marker_context_span <- function(marker, span = NULL) {
  if (!is.null(span) && length(span) >= 2L && all(is.finite(span))) {
    return(range(as.integer(span)))
  }
  snp <- marker$snp
  pos <- if (!is.null(snp) && nrow(snp)) as.integer(snp$pos[[1L]]) else NA_integer_
  amp <- marker$amplicon
  if (is.data.frame(amp) && nrow(amp) && all(c("start", "end") %in% names(amp))) {
    return(as.integer(c(min(amp$start), max(amp$end))))
  }
  aa <- marker$assay
  if (is.data.frame(aa) && nrow(aa)) {
    cols <- intersect(
      c("as_start", "as_end", "as_alt_start", "as_alt_end", "com_start", "com_end", "amplicon"),
      names(aa)
    )
    vals <- unlist(aa[cols], use.names = FALSE)
    vals <- vals[is.finite(vals)]
    if (length(vals) >= 2L) {
      return(as.integer(range(vals)))
    }
  }
  if (!is.na(pos)) {
    return(c(max(1L, pos - max(KASP_AS_LENGTHS)), pos + max(KASP_AS_LENGTHS)))
  }
  NULL
}

#' Compute and attach the context-signature groups to a marker (in memory)
#' @keywords internal
#' @noRd
marker_haplotype_context <- function(marker, span = NULL, sample_map = NULL,
                                     max_groups = 8L) {
  snp <- marker$snp
  if (is.null(snp) || !nrow(snp) || is.null(marker$haplotypes) || !nrow(marker$haplotypes)) {
    return(NULL)
  }
  window <- marker$context_window
  if (is.null(window)) window <- marker_context_span(marker, span)
  map <- sample_map %||% marker$sample_haplotypes
  comp <- haplotype_context_compress(
    marker$haplotypes, snp,
    window = window, sample_map = map,
    hits = marker$haplotype_hits, max_groups = max_groups
  )
  attr(comp$groups, "window") <- comp$window
  attr(comp$groups, "measured") <- comp$measured
  attr(comp$groups, "frequency_sum") <- comp$frequency_sum
  comp
}

#' Attach full raw haplotypes, compressed groups and per-locus variants to a
#' handoff marker without changing its designed primers or verdict
#' @keywords internal
#' @noRd
handoff_attach_context <- function(marker, raw_haps, sample_map, snp,
                                   variants, window) {
  marker$variants <- variants
  marker$context_window <- as.integer(window)
  marker$haplotypes_full <- raw_haps
  comp <- haplotype_context_compress(
    raw_haps, snp,
    window = window, sample_map = sample_map,
    hits = NULL, max_groups = 8L
  )
  marker$sample_haplotypes <- sample_map
  meta <- marker_primer_context(marker)
  comp$groups <- haplotype_context_primer_meta(comp$groups, meta)
  comp$display <- haplotype_context_display(comp$groups, max_groups = 8L)
  marker$haplotype_context_groups <- comp$groups
  marker$haplotype_context_display <- comp$display
  marker$haplotype_context_window <- comp$window
  marker$haplotype_context_measured <- comp$measured
  marker$haplotype_context_frequency_sum <- comp$frequency_sum
  if (!is.null(marker$haplotype_hits)) {
    hits <- marker$haplotype_hits
    hit_map <- stats::setNames(
      as.character(hits$primer %||% rep(NA_character_, nrow(hits))),
      as.character(hits$haplotype)
    )
    groups <- marker$haplotype_context_groups
    groups$primer <- vapply(groups$group_id, function(id) {
      val <- hit_map[[id]]
      if (is.null(val) || is.na(val)) "" else val
    }, character(1))
    groups$primer[!nzchar(groups$primer)] <- NA_character_
    groups <- haplotype_context_primer_meta(groups, meta)
    marker$haplotype_context_groups <- groups
    marker$haplotype_context_display <- haplotype_context_display(groups, 8L)
  }
  marker
}

#' Primer role and readout metadata for a chemistry's haplotype groups
#' @keywords internal
#' @noRd
marker_primer_context <- function(marker) {
  scheme <- tryCatch(marker_scheme_of(marker), error = function(e) NULL)
  if (is.null(scheme)) scheme <- as.character(marker$scheme %||% NA_character_)
  p <- tryCatch(marker_primers(marker), error = function(e) character())
  if (is.list(p)) p <- unlist(p)
  p <- p[!is.na(p) & nzchar(as.character(p))]
  flank_names <- intersect(names(p), c("forward", "reverse", "F", "R"))
  flanking <- if (length(flank_names)) {
    paste(paste0(flank_names, "=", as.character(p[flank_names])), collapse = ";")
  } else if (length(p)) {
    paste(paste0(names(p), "=", as.character(p)), collapse = ";")
  } else {
    ""
  }
  has_as <- any(c("AS_ref", "AS_alt") %in% names(p))
  role <- if (identical(scheme, "hrm")) {
    "flanking_amplicon"
  } else if (has_as) {
    "AS_primer"
  } else if (nzchar(flanking)) {
    "flanking_primers"
  } else {
    NA_character_
  }
  readout <- tryCatch(marker_readout(marker), error = function(e) {
    list(scheme = scheme, simulated = FALSE, model = NA_character_, note = NA_character_)
  })
  list(
    primer_role = role,
    flanking_primers = if (nzchar(flanking)) flanking else NA_character_,
    readout_class = if (identical(scheme, "hrm")) "melt" else as.character(scheme),
    readout_simulated = isTRUE(readout$simulated),
    readout_model = as.character(readout$model %||% NA_character_),
    readout_note = as.character(readout$note %||% NA_character_)
  )
}

#' Add primer/readout columns to a group table (display and full)
#' @keywords internal
#' @noRd
haplotype_context_primer_meta <- function(groups, meta) {
  if (!is.data.frame(groups) || !nrow(groups)) {
    return(groups)
  }
  for (nm in names(meta)) {
    groups[[nm]] <- rep(meta[[nm]], nrow(groups))
  }
  groups
}
