# =============================================================================
#  marker_alignment.R  --  a gene's transcripts -> an alignment -> haplotypes
# =============================================================================
#  A multi-sequence FASTA (e.g. an NCBI *seqdump* of one gene across accessions
#  or cultivars) is a ready-made **haplotype set**: align the transcripts, take
#  one as the reference, and every other sequence is a haplotype carrying its own
#  variants.  That is exactly the `haplotypes=` input [assemble_kasp_assay()] and
#  [marker_context()] understand - so a public gene family becomes an *offline*
#  design fixture, with no genome download.
#
#  The alignment is a DECIPHER multiple alignment (already a dependency).  Variants
#  are called against the reference row and mapped to reference coordinates, with
#  substitutions and indels both reported (VCF-anchored: an indel's `pos` is the
#  base immediately before it, `ref`/`alt` the anchored allele strings).
# =============================================================================

#' Read a transcript FASTA into a haplotype set
#'
#' Reads a FASTA of one gene's transcripts (e.g. a NCBI *seqdump* across
#' accessions or cultivars) and returns one sequence per accession.  A seqdump
#' often splits an accession into coordinate-range records (`:257-1327` and
#' `:1395-1452`); with `merge_accessions = TRUE` those parts are joined in file
#' order to reconstruct the transcript (the region between the ranges is absent
#' from the dump, so the join is taken as given).
#' @param path a FASTA file.
#' @param merge_accessions join records that share an accession (the header up to
#'   `:`)?  `FALSE` keeps every record separate.
#' @return a named `DNAStringSet`, one sequence per accession (or per record).
#' @examples
#' f <- system.file("extdata", "sat2_transcripts.fa", package = "tidymarkers")
#' read_transcripts(f)
#' @family haplotypes
#' @export
read_transcripts <- function(path, merge_accessions = TRUE) {
  path <- reader_path(path, "FASTA")
  # Biostrings warns and drops an unknown letter, moving every later base
  # (ADR 0022); the genome reader already refuses that file (ZV16)
  s <- read_fasta_strict(path, function() Biostrings::readDNAStringSet(path))
  if (!merge_accessions) {
    return(s)
  }
  acc <- sub(":.*$", "", names(s))
  parts <- split(as.character(s), factor(acc, levels = unique(acc)))
  Biostrings::DNAStringSet(vapply(parts, paste0, collapse = "", character(1)))
}

#' Call one haplotype's variants against the (gapped) reference row
#'
#' Walks the alignment columns, tracking the reference position, and emits a
#' substitution, an insertion or a deletion row per event (reference coordinates).
#' @keywords internal
#' @noRd
call_haplotype_variants <- function(ref_aln, seq_aln, ref_seq, chrom, hap) {
  r <- strsplit(ref_aln, "", fixed = TRUE)[[1L]]
  q <- strsplit(seq_aln, "", fixed = TRUE)[[1L]]
  n <- length(r)
  rp <- 0L
  i <- 1L
  pos <- integer(0)
  ref <- character(0)
  alt <- character(0)
  while (i <= n) {
    rc <- r[i]
    qc <- q[i]
    if (rc != "-" && qc != "-") {
      rp <- rp + 1L
      if (rc != qc) {
        pos <- c(pos, rp)
        ref <- c(ref, rc)
        alt <- c(alt, qc)
      }
      i <- i + 1L
    } else if (rc == "-" && qc != "-") {
      ins <- character(0)
      while (i <= n && r[i] == "-" && q[i] != "-") {
        ins <- c(ins, q[i])
        i <- i + 1L
      }
      if (rp < 1L) {
        abort_msg("Haplotype {hap} has an insertion before the reference start; cannot anchor it.")
      }
      a <- substr(ref_seq, rp, rp)
      pos <- c(pos, rp)
      ref <- c(ref, a)
      alt <- c(alt, paste0(a, paste0(ins, collapse = "")))
    } else if (rc != "-" && qc == "-") {
      del <- character(0)
      while (i <= n && r[i] != "-" && q[i] == "-") {
        del <- c(del, r[i])
        rp <- rp + 1L
        i <- i + 1L
      }
      anchor <- rp - length(del)
      if (anchor < 1L) {
        abort_msg("Haplotype {hap} has a deletion at the reference start; cannot anchor it.")
      }
      a <- substr(ref_seq, anchor, anchor)
      pos <- c(pos, anchor)
      ref <- c(ref, paste0(a, paste0(del, collapse = "")))
      alt <- c(alt, a)
    } else {
      i <- i + 1L
    }
  }
  tibble::tibble(haplotype = hap, chrom = chrom, pos = pos, ref = ref, alt = alt)
}

#' Deterministic global pairwise alignment of two nucleotide strings
#'
#' T18b: the reference is fixed, so each haplotype is aligned to it in a
#' semi-global/global pairwise pass (match +2, mismatch -3, gap -4) instead of
#' a multiple alignment.  Returns the two gapped strings.
#' @keywords internal
#' @noRd
pairwise_align_global <- function(a, b, match = 2L, mismatch = -3L, gap = -4L) {
  a <- strsplit(toupper(as.character(a)), "", fixed = TRUE)[[1L]]
  b <- strsplit(toupper(as.character(b)), "", fixed = TRUE)[[1L]]
  n <- length(a)
  m <- length(b)
  dp <- matrix(0L, n + 1L, m + 1L)
  dp[, 1L] <- gap * (0L:n)
  dp[1L, ] <- gap * (0L:m)
  if (n > 0L && m > 0L) {
    for (i in seq_len(n)) {
      ai <- a[[i]]
      for (j in seq_len(m)) {
        diag <- dp[i, j] + if (identical(ai, b[[j]])) match else mismatch
        up <- dp[i, j + 1L] + gap
        left <- dp[i + 1L, j] + gap
        dp[i + 1L, j + 1L] <- max(diag, up, left)
      }
    }
  }
  ia <- n
  ib <- m
  ra <- character()
  rb <- character()
  while (ia > 0L || ib > 0L) {
    if (ia > 0L && ib > 0L) {
      score <- if (identical(a[[ia]], b[[ib]])) match else mismatch
      if (dp[ia + 1L, ib + 1L] == dp[ia, ib] + score) {
        ra <- c(a[[ia]], ra)
        rb <- c(b[[ib]], rb)
        ia <- ia - 1L
        ib <- ib - 1L
        next
      }
    }
    up_left <- if (ib == 0L) TRUE else dp[ia + 1L, ib + 1L] == dp[ia, ib + 1L] + gap
    if (ia > 0L && up_left) {
      ra <- c(a[[ia]], ra)
      rb <- c("-", rb)
      ia <- ia - 1L
    } else {
      ra <- c("-", ra)
      rb <- c(b[[ib]], rb)
      ib <- ib - 1L
    }
  }
  c(ref = paste0(ra, collapse = ""), hap = paste0(rb, collapse = ""))
}

#' Star alignment of haplotypes from their variant rows against the reference
#' @keywords internal
#' @noRd
haplotypes_star_msa <- function(ref_seq, names_all, variants) {
  L <- nchar(ref_seq)
  ref_chars <- strsplit(ref_seq, "", fixed = TRUE)[[1L]]
  # per haplotype maps: sub[pos], deleted positions, inserted after anchor
  subs <- list()
  dels <- list()
  inss <- list()
  for (h in names_all) {
    subs[[h]] <- list()
    dels[[h]] <- integer()
    inss[[h]] <- list()
  }
  max_ins <- integer(L + 1L)
  if (nrow(variants)) {
    for (v in seq_len(nrow(variants))) {
      h <- as.character(variants$haplotype[[v]])
      pos <- as.integer(variants$pos[[v]])
      ref <- as.character(variants$ref[[v]])
      alt <- as.character(variants$alt[[v]])
      if (!h %in% names_all) next
      if (nchar(ref) == 1L && nchar(alt) == 1L) {
        subs[[h]][[as.character(pos)]] <- alt
      } else if (nchar(alt) > nchar(ref) && startsWith(alt, ref)) {
        ins <- substr(alt, nchar(ref) + 1L, nchar(alt))
        inss[[h]][[as.character(pos)]] <- ins
        idx <- min(pos, L) + 1L
        max_ins[[idx]] <- max(max_ins[[idx]], nchar(ins))
      } else if (nchar(ref) > nchar(alt) && startsWith(ref, alt)) {
        del <- nchar(ref) - nchar(alt)
        if (del > 0L) {
          dels[[h]] <- c(dels[[h]], seq.int(pos + nchar(alt), pos + nchar(ref) - 1L))
        }
      } else {
        # fallback: replace the first reference column with the alt string
        subs[[h]][[as.character(pos)]] <- alt
      }
    }
  }
  rows <- unlist(lapply(names_all, function(h) {
    out <- character()
    for (pos in seq_len(L)) {
      out <- c(out, if (pos %in% dels[[h]]) {
        "-"
      } else if (!is.null(subs[[h]][[as.character(pos)]])) {
        subs[[h]][[as.character(pos)]]
      } else {
        ref_chars[[pos]]
      })
      w <- max_ins[[pos + 1L]]
      if (w > 0L) {
        ins <- inss[[h]][[as.character(pos)]] %||% ""
        out <- c(out, strsplit(paste0(ins, strrep("-", w - nchar(ins))), "", fixed = TRUE)[[1L]])
      }
    }
    paste0(out, collapse = "")
  }))
  names(rows) <- names_all
  Biostrings::DNAMultipleAlignment(Biostrings::DNAStringSet(rows))
}

#' Align transcripts and call haplotypes against a reference
#'
#' Aligns each haplotype to the fixed reference with a deterministic global
#' pairwise alignment (T18b), takes the reference as a one-sequence genome and
#' returns a tidy **haplotype table** (`haplotype`, `freq`, `chrom`, `pos`,
#' `ref`, `alt`) in reference coordinates - the `haplotypes=` input of
#' [assemble_kasp_assay()] / [marker_context()]. Substitutions and indels are
#' reported.
#' @param seqs a `DNAStringSet` (or a character vector) of transcripts.
#' @param reference index or name of the reference sequence (default: the first).
#' @param chrom the chromosome name to give the reference (the haplotype table's
#'   `chrom`, and the genome's name).
#' @param freq haplotype frequencies: `NULL` (equal), a single number, a named
#'   vector, or a two-column table (`haplotype`, `freq`).
#' @param maf optional per-variant minor-allele-frequency table.
#' @param ... unused.
#' @return a list: `reference`, `genome`, `reference_length`, `haplotypes`,
#'   `variants`, `alignment` and `reference_name`.
#' @examples
#' seqs <- c(
#'   ref = "ACGTACGTACGTACGTACGT", hap1 = "ACGTACGAACGTACGTACGT",
#'   hap2 = "ACGTACGTACGTACGTACGA"
#' )
#' hp <- haplotypes_from_alignment(seqs, chrom = "GENE")
#' hp$haplotypes
#' @family haplotypes
#' @export
haplotypes_from_alignment <- function(seqs, reference = 1L, chrom = "SAT2",
                                      freq = NULL, maf = NULL, ...) {
  if (is.character(seqs)) seqs <- Biostrings::DNAStringSet(seqs)
  if (!inherits(seqs, "DNAStringSet")) {
    abort_msg("`seqs` must be a DNAStringSet or a character vector.")
  }
  if (length(seqs) < 2L) {
    abort_msg("Need at least two sequences to call haplotypes.")
  }
  a <- stats::setNames(as.character(seqs), names(seqs))
  ref_name <- if (is.numeric(reference)) {
    if (reference < 1L || reference > length(a)) {
      abort_msg("`reference` is out of range (1..{length(a)}).")
    }
    names(a)[[reference]]
  } else {
    if (!reference %in% names(a)) {
      abort_msg("`reference` = {reference} is not a sequence name.")
    }
    reference
  }
  ref_seq <- toupper(a[[ref_name]])
  others <- setdiff(names(a), ref_name)
  variants <- purrr::map(others, function(h) {
    aln <- pairwise_align_global(ref_seq, a[[h]])
    call_haplotype_variants(aln[["ref"]], aln[["hap"]], ref_seq, chrom, h)
  }) |>
    purrr::list_rbind()
  f <- normalise_hap_freq(freq, names(a))
  hap_tbl <- tibble::tibble(
    haplotype = variants$haplotype,
    freq = unname(f[variants$haplotype]),
    chrom = variants$chrom, pos = variants$pos, ref = variants$ref, alt = variants$alt
  )
  aln <- haplotypes_star_msa(ref_seq, names(a), variants)
  list(
    reference = Biostrings::DNAString(ref_seq),
    reference_length = nchar(ref_seq),
    chrom = chrom,
    genome = Biostrings::DNAStringSet(stats::setNames(ref_seq, chrom)),
    haplotypes = hap_tbl,
    variants = variants_from_haplotypes(hap_tbl, maf = maf),
    alignment = aln,
    reference_name = ref_name
  )
}

#' Normalise a haplotype-frequency input to one value per sequence
#' @keywords internal
#' @noRd
normalise_hap_freq <- function(freq, nms) {
  n <- length(nms)
  if (is.null(freq)) {
    return(stats::setNames(rep(1 / n, n), nms))
  }
  if (is.data.frame(freq)) {
    need_cols(freq, c("haplotype", "freq"), arg = "freq")
  }
  raw <- if (is.data.frame(freq)) freq$freq else freq
  # an unparseable share used to become 0 below, removing that haplotype from
  # the population without a word (ADR 0086); a *missing row* is still an
  # absence and keeps its documented 0
  if (any(is.na(raw) | bad_proportion(raw))) {
    abort_msg(
      "`freq` must be one finite proportion in [0, 1] for every haplotype it names."
    )
  }
  if (is.data.frame(freq)) {
    v <- stats::setNames(as.numeric(freq$freq), as.character(freq$haplotype))
    out <- v[nms]
    out[is.na(out)] <- 0
    return(out)
  }
  if (length(freq) == 1L) {
    return(stats::setNames(rep(as.numeric(freq), n), nms))
  }
  if (is.null(names(freq))) {
    abort_msg("A `freq` vector must be named by haplotype.")
  }
  v <- stats::setNames(as.numeric(freq), names(freq))
  out <- v[nms]
  out[is.na(out)] <- 0
  out
}

#' Each variant's pop_freq from a haplotype table (with optional MAF overrides)
#'
#' A variant's weight is the summed frequency of the haplotypes that carry it
#' (capped at 1); an optional `maf` table replaces it for the matching `(chrom,
#' pos, ref, alt)` rows - so real minor-allele frequencies win over the count
#' implied by the alignment.
#' @keywords internal
#' @noRd
variants_from_haplotypes <- function(hap_tbl, maf = NULL) {
  v <- hap_tbl |>
    dplyr::group_by(.data$chrom, .data$pos, .data$ref, .data$alt) |>
    dplyr::summarise(pop_freq = min(1, sum(.data$freq)), .groups = "drop")
  v$consequence <- NA_character_
  apply_maf(v, maf)[, c("chrom", "pos", "ref", "alt", "pop_freq", "consequence")]
}

#' Override a variants table's pop_freq from a MAF table
#' @keywords internal
#' @noRd
apply_maf <- function(v, maf = NULL) {
  if (is.null(maf)) {
    return(v)
  }
  m <- tibble::as_tibble(maf)
  fcol <- intersect(c("maf", "freq"), names(m))[1L]
  if (!all(c("pos", "ref", "alt") %in% names(m)) || is.na(fcol)) {
    abort_msg("A `maf` table needs `pos`, `ref`, `alt` and `maf`/`freq`.")
  }
  m <- m[, c(intersect("chrom", names(m)), "pos", "ref", "alt", fcol)]
  # the join key is a base: `g` and `G` are one base, and a literal join let a
  # lower-case spell of the same allele override nothing (ZV221, ADR 0163)
  m$ref <- toupper(as.character(m$ref))
  m$alt <- toupper(as.character(m$alt))
  # a fractional `pos` matched no variant, so the override was silently lost;
  # a percent or negative `maf` was joined as if it were a frequency (ADR 0086)
  if (any(bad_position(m$pos))) {
    abort_msg("A `maf` table needs a positive whole `pos` on every row.")
  }
  bad <- bad_proportion(m[[fcol]])
  if (any(bad)) {
    abort_msg(
      "A `maf` table needs one frequency in [0, 1] per row; row {which(bad)[[1L]]} is {format(m[[fcol]][bad][[1L]])}."
    )
  }
  names(m)[names(m) == fcol] <- "maf"
  m$pos <- as.integer(m$pos)
  m$maf <- suppressWarnings(as.numeric(m$maf))
  by <- intersect(c("chrom", "pos", "ref", "alt"), names(m))
  v <- dplyr::left_join(v, m, by = by, suffix = c("", "_maf"))
  v$pop_freq <- dplyr::coalesce(v$maf, v$pop_freq)
  v$maf <- NULL
  v
}

# nucleotide fill for the alignment view
.aln_base_colours <- c(A = "#4daf4a", C = "#377eb8", G = "#ff7f00", T = "#e41a1c", "-" = "grey88", N = "grey70")

#' Plot an alignment of the haplotypes (a base x sequence matrix)
#'
#' A compact view of [haplotypes_from_alignment()]: one row per haplotype (the
#' reference first), one column per site, filled by the base - so SNPs, MNPs and
#' indels read at a glance.  `type = "variants"` (default) keeps only the columns
#' that differ from the reference; `type = "all"` plots the whole alignment.
#' @param hp a list from [haplotypes_from_alignment()].
#' @param type `"variants"` (only the variant columns) or `"all"`.
#' @param features optional feature table (`start`, `end` in reference
#'   coordinates; optional `name`/`symbol`, `strand`) drawn as a `feature` track
#'   under the alignment (e.g. the GenBank `gene`/`CDS` of the reference).
#' @return a `ggplot`.
#' @examples
#' f <- system.file("extdata", "sat2_transcripts.fa", package = "tidymarkers")
#' plot_alignment(haplotypes_from_alignment(read_transcripts(f), chrom = "SAT2"))
#' @family haplotypes
#' @export
plot_alignment <- function(hp, type = c("variants", "all"), features = NULL) {
  rlang::check_installed("ggplot2", reason = gettext("to plot an alignment"))
  if (!is.list(hp) || is.null(hp$alignment)) {
    abort_msg("`hp` must come from haplotypes_from_alignment().")
  }
  type <- match.arg(type)
  A <- as.character(hp$alignment)
  m <- do.call(rbind, strsplit(A, "", fixed = TRUE))
  rownames(m) <- names(A)
  ref_row <- m[hp$reference_name, ]
  ref_mat <- matrix(ref_row, nrow = nrow(m), ncol = ncol(m), byrow = TRUE)
  variant_cols <- which(colSums(m != ref_mat) > 0L)
  cols <- if (identical(type, "variants")) variant_cols else seq_len(ncol(m))
  lv <- c(hp$reference_name, setdiff(rownames(m), hp$reference_name))
  # the feature track sits below the sequences
  feat <- normalise_features(features, c(1L, hp$reference_length))
  if (!is.null(feat)) lv <- c(lv, "feature")
  d <- tibble::tibble(
    haplotype = factor(rep(rownames(m), times = length(cols)), levels = lv),
    col = rep(cols, each = nrow(m)),
    base = as.vector(m[, cols, drop = FALSE])
  )
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$col, y = .data$haplotype, fill = .data$base)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_manual(values = .aln_base_colours, na.value = "white", name = "base") +
    ggplot2::labs(
      x = "alignment column", y = NULL,
      title = glue::glue("Haplotype alignment ({length(variant_cols)} variant columns)")
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
  if (!is.null(feat)) {
    # the alignment axis is *columns*, so map each feature's reference span onto
    # the reference row's non-gap columns, then clamp to the drawn columns
    cols_of_ref <- which(ref_row != "-")
    nref <- length(cols_of_ref)
    feat$c1 <- cols_of_ref[pmax(pmin(feat$start, nref), 1L)]
    feat$c2 <- cols_of_ref[pmax(pmin(feat$end, nref), 1L)]
    keep <- feat$c2 >= min(cols) & feat$c1 <= max(cols)
    feat <- feat[keep, , drop = FALSE]
    feat$c1 <- pmax(feat$c1, min(cols))
    feat$c2 <- pmin(feat$c2, max(cols))
    if (nrow(feat)) {
      yf <- length(lv)
      p <- p + ggplot2::geom_rect(
        data = feat,
        ggplot2::aes(
          xmin = .data$c1 - 0.5, xmax = .data$c2 + 0.5,
          ymin = yf - 0.42, ymax = yf + 0.42
        ),
        inherit.aes = FALSE, fill = "grey72", colour = "grey40"
      )
      if (any(!is.na(feat$name))) {
        p <- p + ggplot2::geom_text(
          data = feat[!is.na(feat$name), ],
          ggplot2::aes(x = (.data$c1 + .data$c2) / 2, y = yf, label = .data$name),
          inherit.aes = FALSE, size = 2.1, fontface = "bold"
        )
      }
    }
  }
  p
}
