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

#' Classify a variant allele pair (SNP, insertion, deletion, MNP or complex)
#' @keywords internal
#' @noRd
haplotype_variant_class <- function(ref, alt) {
  ref <- toupper(as.character(ref))
  alt <- toupper(as.character(alt))
  n_ref <- nchar(ref)
  n_alt <- nchar(alt)
  out <- rep("complex", length(ref))
  ok <- !is.na(ref) & !is.na(alt)
  out[ok & n_ref == 1L & n_alt == 1L] <- "SNP"
  ins <- ok & n_alt > n_ref & startsWith(alt, ref)
  out[ins] <- "insertion"
  del <- ok & n_ref > n_alt & startsWith(ref, alt)
  out[del] <- "deletion"
  out[ok & n_ref == n_alt & n_ref > 1L] <- "MNP"
  out[!ok] <- NA_character_
  out
}

haplotype_short_allele <- function(x, max_chars = 8L) {
  x <- as.character(x)
  vapply(x, function(v) {
    if (is.na(v) || !nzchar(v) || nchar(v) <= max_chars) {
      return(v)
    }
    paste0(substr(v, 1L, max_chars), "~")
  }, character(1), USE.NAMES = FALSE)
}

#' One compact allele glyph for a variant on a haplotype row
#' @keywords internal
#' @noRd
haplotype_variant_allele_label <- function(ref, alt, class) {
  vapply(seq_along(ref), function(i) {
    r <- toupper(as.character(ref[[i]]))
    a <- toupper(as.character(alt[[i]]))
    cl <- as.character(class[[i]])
    if (identical(cl, "SNP")) {
      return(a)
    }
    if (identical(cl, "insertion") && startsWith(a, r)) {
      return(paste0("+", haplotype_short_allele(substring(a, nchar(r) + 1L))))
    }
    if (identical(cl, "deletion") && startsWith(r, a)) {
      return(paste0("-", haplotype_short_allele(substring(r, nchar(a) + 1L))))
    }
    paste0(haplotype_short_allele(r), ">", haplotype_short_allele(a))
  }, character(1), USE.NAMES = FALSE)
}

haplotype_variant_short_label <- function(pos, ref, alt, target_pos, class = NULL) {
  pos <- as.integer(pos)
  target_pos <- as.integer(target_pos[[1L]])
  if (is.null(class)) class <- haplotype_variant_class(ref, alt)
  delta <- pos - target_pos
  offset <- vapply(delta, function(d) {
    if (is.na(d)) {
      return("")
    }
    if (d == 0L) {
      return("target")
    }
    if (abs(d) < 1000L) sprintf("%+d bp", d) else sprintf("%+.1f kb", d / 1000)
  }, character(1))
  paste0(
    offset, " ", haplotype_short_allele(toupper(ref), 6L), ">",
    haplotype_short_allele(toupper(alt), 6L)
  )
}

haplotype_empty_variants <- function() {
  tibble::tibble(
    pos = integer(), ref = character(), alt = character(),
    is_target = logical(), class = character(),
    ref_len = integer(), alt_len = integer(), length_delta = integer(),
    change = character()
  )
}

haplotype_variant_table <- function(pos, ref, alt, is_target = FALSE) {
  if (!length(pos)) {
    return(haplotype_empty_variants())
  }
  ref <- toupper(as.character(ref))
  alt <- toupper(as.character(alt))
  out <- tibble::tibble(
    pos = as.integer(pos),
    ref = ref,
    alt = alt,
    is_target = as.logical(is_target)
  )
  cls <- haplotype_variant_class(out$ref, out$alt)
  cls[out$is_target %in% TRUE] <- "target"
  out$class <- cls
  out$ref_len <- nchar(out$ref)
  out$alt_len <- nchar(out$alt)
  out$length_delta <- out$alt_len - out$ref_len
  out$change <- paste0(out$ref, ">", out$alt)
  out
}

haplotype_parse_signature <- function(signature) {
  sig <- as.character(signature[[1L]])
  if (is.na(sig) || !nzchar(sig) || startsWith(sig, "other")) {
    return(haplotype_empty_variants())
  }
  parts <- strsplit(sig, ";", fixed = TRUE)[[1L]]
  rows <- lapply(parts, function(part) {
    is_tgt <- grepl(":", part, fixed = TRUE)
    if (is_tgt) {
      bits <- strsplit(part, ":", fixed = TRUE)[[1L]]
      pos <- suppressWarnings(as.integer(bits[[1L]]))
      allele <- strsplit(bits[[2L]], ">", fixed = TRUE)[[1L]]
    } else {
      bits <- strsplit(part, ">", fixed = TRUE)[[1L]]
      pos <- suppressWarnings(as.integer(bits[[1L]]))
      allele <- bits[-1L]
    }
    if (is.na(pos) || length(allele) < 2L) {
      return(NULL)
    }
    tibble::tibble(
      pos = pos, ref = allele[[1L]], alt = allele[[2L]], is_target = is_tgt
    )
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(haplotype_empty_variants())
  }
  v <- dplyr::bind_rows(rows)
  haplotype_variant_table(v$pos, v$ref, v$alt, v$is_target)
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
  variants <- haplotype_variant_table(
    c(as.integer(snp$pos[[1L]]), if (nrow(d)) as.integer(d$pos) else integer()),
    c(toupper(as.character(snp$ref[[1L]])), if (nrow(d)) toupper(as.character(d$ref)) else character()),
    c(base, if (nrow(d)) toupper(as.character(d$alt)) else character()),
    c(TRUE, rep(FALSE, if (nrow(d)) nrow(d) else 0L))
  )
  list(base = base, flank = flank, signature = sig, variants = variants)
}

#' Short deterministic labels for context-signature groups and a reversible map
#' @keywords internal
#' @noRd
haplotype_signature_ids <- function(n) {
  n <- suppressWarnings(as.integer(n[[1L]]))
  if (is.na(n) || n < 1L) {
    return(character())
  }
  width <- max(2L, nchar(n))
  sprintf(paste0("S%0", width, "d"), seq_len(n))
}

haplotype_context_labels <- function(groups) {
  if (!is.data.frame(groups) || !nrow(groups)) {
    if (is.data.frame(groups) && !"signature_id" %in% names(groups)) {
      groups$signature_id <- character()
    }
    if (is.data.frame(groups) && !"signature_variants" %in% names(groups)) {
      groups$signature_variants <- list()
    }
    return(groups)
  }
  remainder <- if ("remainder" %in% names(groups)) {
    groups$remainder %in% TRUE
  } else {
    rep(FALSE, nrow(groups))
  }
  has_id <- "signature_id" %in% names(groups)
  ids <- if (has_id) as.character(groups$signature_id) else rep(NA_character_, nrow(groups))
  nonrem <- which(!remainder)
  bad_id <- !has_id || anyNA(ids[nonrem]) || any(!nzchar(ids[nonrem])) ||
    anyDuplicated(ids[nonrem]) > 0L
  if (bad_id && length(nonrem)) {
    freq <- if ("freq" %in% names(groups)) {
      suppressWarnings(as.numeric(groups$freq[nonrem]))
    } else {
      rep(NA_real_, length(nonrem))
    }
    ord <- order(
      if (all(is.na(freq))) rep(0, length(nonrem)) else -freq,
      as.character(groups$signature[nonrem])
    )
    ids[nonrem[ord]] <- haplotype_signature_ids(length(nonrem))
    groups$signature_id <- ids
  } else if (!has_id) {
    groups$signature_id <- ids
  }
  if (any(remainder)) {
    groups$signature_id[remainder] <- "OTHER"
  }
  if (!"signature_variants" %in% names(groups)) {
    groups$signature_variants <- rep(list(NULL), nrow(groups))
  }
  missing <- vapply(groups$signature_variants, function(x) !is.data.frame(x), logical(1))
  for (i in which(missing)) {
    groups$signature_variants[[i]] <- if (remainder[[i]]) {
      haplotype_empty_variants()
    } else {
      haplotype_parse_signature(groups$signature[[i]])
    }
  }
  groups
}

haplotype_signature_map <- function(groups) {
  empty <- tibble::tibble(
    signature_id = character(), signature = character(), group_id = character(),
    target_allele = character(), primer = character(), freq = numeric(),
    n_haplotypes = integer(), n_sample_haplotypes = integer(),
    n_samples = integer(), variants = list()
  )
  if (!is.data.frame(groups) || !nrow(groups)) {
    return(empty)
  }
  groups <- haplotype_context_labels(groups)
  rem <- if ("remainder" %in% names(groups)) groups$remainder %in% TRUE else rep(FALSE, nrow(groups))
  g <- groups[!rem, , drop = FALSE]
  if (!nrow(g)) {
    return(empty)
  }
  n <- nrow(g)
  tibble::tibble(
    signature_id = as.character(g$signature_id),
    signature = as.character(g$signature),
    group_id = if ("group_id" %in% names(g)) as.character(g$group_id) else rep(NA_character_, n),
    target_allele = if ("target_allele" %in% names(g)) as.character(g$target_allele) else rep(NA_character_, n),
    primer = if ("primer" %in% names(g)) as.character(g$primer) else rep(NA_character_, n),
    freq = if ("freq" %in% names(g)) as.numeric(g$freq) else rep(NA_real_, n),
    n_haplotypes = if ("n_haplotypes" %in% names(g)) as.integer(g$n_haplotypes) else rep(NA_integer_, n),
    n_sample_haplotypes = if ("n_sample_haplotypes" %in% names(g)) {
      as.integer(g$n_sample_haplotypes)
    } else {
      rep(NA_integer_, n)
    },
    n_samples = if ("n_samples" %in% names(g)) as.integer(g$n_samples) else rep(NA_integer_, n),
    variants = lapply(g$signature_variants, function(v) {
      if (is.data.frame(v)) v else haplotype_empty_variants()
    })
  )
}

#' Look up short context-signature labels and their full allele signatures
#'
#' Context-signature groups carry a short deterministic label (`S01`, `S02`, ...)
#' and the full allele signature string in `$signature` plus the per-variant
#' `pos`/`ref`/`alt`/`class` table in `$signature_variants`.  This helper returns
#' the reversible map from a marker, a group table or a cached RDS marker.  With
#' `query`, either short labels or full signature strings can be supplied in
#' either direction; the result follows the query order and errors on an unknown
#' value instead of returning a silent empty answer.
#'
#' @param x a marker object (with `$haplotype_signature_map` or
#'   `$haplotype_context_groups`), a context group/display table, or a
#'   compressed-context result list.
#' @param query optional character vector of short labels (`S01`) or full
#'   signature strings; `NULL` returns the whole map.
#' @return a tibble with `signature_id`, `signature`, `group_id`,
#'   `target_allele`, `primer`, `freq`, `n_haplotypes`,
#'   `n_sample_haplotypes`, `n_samples` and the list-column `variants`
#'   (`pos`, `ref`, `alt`, `is_target`, `class`, `ref_len`, `alt_len`,
#'   `length_delta`, `change`).
#' @family haplotypes
#' @export
haplotype_signature_lookup <- function(x, query = NULL) {
  map <- NULL
  if (is.data.frame(x)) {
    map <- haplotype_signature_map(x)
  } else if (is.list(x)) {
    map_ok <- is.data.frame(x$haplotype_signature_map) &&
      all(c("signature_id", "signature") %in% names(x$haplotype_signature_map))
    if (map_ok) {
      map <- tibble::as_tibble(x$haplotype_signature_map)
    } else if (is.data.frame(x$haplotype_context_groups)) {
      map <- haplotype_signature_map(x$haplotype_context_groups)
    } else if (is.data.frame(x$groups)) {
      map <- haplotype_signature_map(x$groups)
    } else if (is.data.frame(x$haplotypes)) {
      comp <- marker_haplotype_context(x)
      map <- if (is.null(comp)) {
        haplotype_signature_map(NULL)
      } else {
        haplotype_signature_map(comp$groups)
      }
    }
  }
  if (is.null(map)) {
    abort_msg("`x` must carry context-signature groups, a signature map or haplotypes.")
  }
  if (is.null(query)) {
    return(map)
  }
  key <- as.character(query)
  if (!length(key)) {
    return(map[integer(), , drop = FALSE])
  }
  id_hit <- match(toupper(key), toupper(as.character(map$signature_id)))
  sig_hit <- match(key, as.character(map$signature))
  idx <- ifelse(is.na(id_hit), sig_hit, id_hit)
  if (anyNA(idx)) {
    abort_msg("Unknown context signature label or signature: {key[is.na(idx)][[1L]]}.")
  }
  tibble::as_tibble(map[idx, , drop = FALSE])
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
      chrom = character(), group_id = character(), signature_id = character(),
      signature = character(), signature_variants = list(),
      representative = character(), target_allele = character(),
      primer = character(), freq = numeric(),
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
      signature_map = haplotype_signature_map(out),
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
      signature_variants = list(first$variants),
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
    "chrom", "group_id", "signature", "signature_variants",
    "representative", "target_allele", "primer",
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
          signature_variants = list(base_sig$variants),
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
  groups <- haplotype_context_labels(groups)
  groups <- groups[, c(
    "chrom", "group_id", "signature_id", "signature", "signature_variants",
    "representative", "target_allele", "primer",
    "freq", "n_haplotypes", "n_sample_haplotypes", "n_samples",
    "member_haplotypes", "member_samples", "context_snps",
    "n_context_variants", "primer_role", "flanking_primers",
    "readout_class", "readout_simulated", "remainder"
  ), drop = FALSE]
  display <- haplotype_context_display(groups, max_groups = max_groups)
  attr(groups, "window") <- win
  attr(groups, "measured") <- measured
  attr(groups, "frequency_sum") <- if (measured) sum(groups$freq) else NA_real_
  attr(groups, "sample_map") <- map
  list(
    groups = groups,
    display = display,
    signature_map = haplotype_signature_map(groups),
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
  groups <- haplotype_context_labels(groups)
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
    signature_id = "OTHER",
    signature = paste0("other (", nrow(rest), " signatures)"),
    signature_variants = list(haplotype_empty_variants()),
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
  marker$haplotype_signature_map <- haplotype_signature_map(comp$groups)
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
    marker$haplotype_signature_map <- haplotype_signature_map(groups)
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
