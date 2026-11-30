# =============================================================================
#  marker_depth.R  --  sequencing depth as a confidence weight (roadmap Y5.3)
# =============================================================================
#  A genotype is only as good as the reads behind it.  Low depth hurts EVERY
#  call, not just heterozygotes (a hexaploid/paralog mapping can flip even a
#  homozygote), so the depth term 1 - exp(-depth / min_depth) weights every
#  genotype, and a heterozygote balance term down-weights only an imbalanced het
#  (its alt fraction is far from 1/2).  `read_variant_depth()` pulls DP/AD/GT
#  from a VCF, `variant_confidence()` turns them into `weight`/`confident`, and
#  `filter_targets_by_depth()` gates the solver on the confident rows.
# =============================================================================

# a POS that vroom could not cast to integer is NA; without this guard the
# locus silently disappears or collides with a real one.  An absent CHROM is
# refused before ath_chrom(), like the other VCF readers (ADR 0017).
check_depth_pos <- function(pos, chrom) {
  bad_chrom <- is.na(chrom) | !nzchar(chrom)
  if (any(bad_chrom)) {
    abort_msg(gettextf(
      "VCF record %d has no chromosome name.", which(bad_chrom)[[1L]]
    ))
  }
  bad <- is.na(pos) | pos < 1L
  if (any(bad)) {
    abort_msg(gettextf(
      "%s VCF record(s) have a POS outside the positive integer range (first on %s).",
      sum(bad), chrom[[which(bad)[[1L]]]]
    ))
  }
  invisible(pos)
}

#' Read per-sample depth (DP/AD/GT) from a VCF
#'
#' Streams the DP/AD/GT fields of one sample out of a VCF into a tidy table, one
#' row per ALT allele (a multi-allelic `ALT` is split on `,`; its `AD` is
#' `ref,alt1,alt2,...`, so the ALT's depth is `AD[alt_index + 1]`).  `chrom` is
#' normalised with `ath_chrom()`.  Alleles are admitted by the same rule as
#' [read_variants_vcf()]: a symbolic, absent or empty ALT (`<DEL>`, `*`, `.`,
#' `""`, `NA`) is dropped and counted, and the kept `ref`/`alt` are normalised with
#' [normalise_allele()] (ADR 0018).  When the VCF has no sample columns, the
#' reader falls back to `INFO/DP` and leaves `alt_depth`/`genotype` as `NA`.
#' Missing values stay `NA`; an absent DP/AD/GT never errors.  A `DP` or `AD`
#' component that is negative, fractional or outside the integer range is not a
#' count, so it is reported as `NA` too: that is the domain
#' [write_variants_vcf()] admits (ADR 0038).
#' @param path VCF path; plain (`vcf`) or bgzipped (`vcf.gz`) are both read by
#'   `vroom`.
#' @param sample which sample column to read: an index (default `1L`, the first)
#'   or a column name.
#' @return a tibble with columns `chrom`, `pos`, `ref`, `alt`, `depth` (DP),
#'   `alt_depth` (AD of that ALT) and `genotype` (GT string), one row per ALT
#'   allele.
#' @examples
#' vcf <- withr::local_tempfile(fileext = ".vcf")
#' writeLines(c(
#'   "##fileformat=VCFv4.2",
#'   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
#'   "1\t250\t.\tA\tG\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10"
#' ), vcf)
#' read_variant_depth(vcf)
#' @family input
#' @export
read_variant_depth <- function(path, sample = 1L) {
  rlang::check_installed("vroom", reason = gettext("to read VCF files"))
  path <- reader_path(path, "VCF")
  hdr <- vcf_header_line(path)
  nms <- strsplit(sub("^#", "", hdr), "\t", fixed = TRUE)[[1L]]

  fmt_i <- match("FORMAT", nms)
  sample_names <- if (!is.na(fmt_i)) nms[seq.int(fmt_i + 1L, length(nms))] else character(0)
  if (!length(sample_names)) {
    return(read_variant_depth_sites(path, nms))
  }

  sample_col <- resolve_depth_sample(sample, sample_names)
  cols <- list(
    .default = vroom::col_skip(),
    CHROM = vroom::col_character(),
    POS = vroom::col_integer(),
    REF = vroom::col_character(),
    ALT = vroom::col_character(),
    FORMAT = vroom::col_character()
  )
  cols[[sample_col]] <- vroom::col_character()
  d <- vroom::vroom(
    path,
    comment = "#", col_names = nms,
    col_types = do.call(vroom::cols, cols),
    progress = FALSE,
    altrep = FALSE # a returned table must not keep the VCF open (Windows)
  )
  depth_from_samples(d, sample_col)
}

#' Resolve the `sample` selector to a sample-column name
#' @keywords internal
#' @noRd
resolve_depth_sample <- function(sample, sample_names) {
  if (is.numeric(sample)) {
    # 2.9 used to become sample 2; a row of the VCF is named, not rounded
    if (!is_whole_number(sample) || sample > length(sample_names)) {
      abort_msg(
        "`sample` must be a sample index (1..N) or a column name in the VCF."
      )
    }
    return(sample_names[[as.integer(sample)]])
  }
  s <- as.character(sample)
  if (length(s) != 1L || is.na(s) || !s %in% sample_names) {
    abort_msg(
      "Sample '{s}' is not in the VCF (samples: {paste(sample_names, collapse = ', ')})."
    )
  }
  s
}

#' DP/AD/GT of one sample, one row per ALT allele
#' @keywords internal
#' @noRd
depth_from_samples <- function(d, sample_col) {
  check_depth_pos(d$POS, d$CHROM)
  alts <- stringr::str_split(d$ALT, ",")
  n_alt <- lengths(alts)
  idx <- rep(seq_len(nrow(d)), n_alt)
  alt_index <- sequence(n_alt)
  fmt <- stringr::str_split(d$FORMAT[idx], ":")
  smp <- stringr::str_split(d[[sample_col]][idx], ":")

  pick <- function(key) {
    vapply(seq_along(smp), function(i) {
      j <- match(key, fmt[[i]])
      if (is.na(j) || j > length(smp[[i]])) NA_character_ else smp[[i]][[j]]
    }, character(1))
  }

  depth <- clean_vcf_value(pick("DP"))
  ad <- clean_vcf_value(pick("AD"))
  genotype <- clean_vcf_value(pick("GT"))

  ad_split <- strsplit(ad, ",", fixed = TRUE)
  alt_depth <- vapply(seq_along(ad_split), function(i) {
    a <- ad_split[[i]]
    k <- alt_index[[i]]
    if (is.na(a[[1L]]) || k + 1L > length(a)) {
      return(NA_character_)
    }
    # one AD field, one admission rule: if either of its two counts is not a
    # count, the ALT depth it names is not evidence (ADR 0038)
    counts <- vcf_count(a[seq_len(min(2L, length(a)))])
    if (length(counts) < 2L || anyNA(counts) || sum(counts) > .Machine$integer.max) {
      return(NA_character_)
    }
    a[[k + 1L]]
  }, character(1))

  tibble::tibble(
    chrom = ath_chrom(d$CHROM[idx]),
    pos = as.integer(d$POS[idx]),
    ref = d$REF[idx],
    # `unlist(list())` is NULL, and a NULL column is no column: on a 0-record
    # VCF `alt` disappeared, the reader warned "Unknown or uninitialised
    # column" twice and the column came back last (ADR 0136).  An empty file
    # still has its columns.
    alt = as.character(unlist(alts, use.names = FALSE)),
    depth = vcf_count(depth),
    alt_depth = vcf_count(alt_depth),
    genotype = genotype
  ) |>
    depth_admit_alleles()
}

# One allele admission rule for all three VCF readers (ADR 0016, ADR 0018): a
# symbolic or absent allele is dropped and counted, and the kept alleles are
# normalised, so a join on (chrom, pos, ref, alt) means one thing.
depth_admit_alleles <- function(x) {
  drop <- vcf_symbolic_allele(x$ref) | vcf_symbolic_allele(x$alt)
  inform_absent_alleles(sum(drop))
  x <- x[!drop, , drop = FALSE]
  x$ref <- normalise_allele(x$ref)
  x$alt <- normalise_allele(x$alt)
  x
}

#' Sites-only VCF: `INFO/DP`, no per-sample fields
#' @keywords internal
#' @noRd
read_variant_depth_sites <- function(path, nms) {
  cols <- vroom::cols(
    .default = vroom::col_skip(),
    CHROM = "c", POS = "i", REF = "c", ALT = "c", INFO = "c"
  )
  d <- vroom::vroom(
    path,
    comment = "#", col_names = nms, col_types = cols,
    progress = FALSE,
    altrep = FALSE # a returned table must not keep the VCF open (Windows)
  )
  check_depth_pos(d$POS, d$CHROM)
  alts <- stringr::str_split(d$ALT, ",")
  n_alt <- lengths(alts)
  idx <- rep(seq_len(nrow(d)), n_alt)
  tibble::tibble(
    chrom = ath_chrom(d$CHROM[idx]),
    pos = as.integer(d$POS[idx]),
    ref = d$REF[idx],
    alt = as.character(unlist(alts, use.names = FALSE)),
    depth = vcf_count(info_dp(d$INFO[idx])),
    alt_depth = NA_real_,
    genotype = NA_character_
  ) |>
    depth_admit_alleles()
}

#' `DP=` out of an INFO field (`NA` when absent)
#' @keywords internal
#' @noRd
info_dp <- function(info) {
  vapply(strsplit(info, ";", fixed = TRUE), function(kv) {
    dp <- kv[startsWith(kv, "DP=")]
    if (!length(dp) || is.na(dp[[1L]])) {
      return(NA_character_)
    }
    sub("^DP=", "", dp[[1L]])
  }, character(1))
}

#' Turn a VCF `.`/empty field into `NA`, leave everything else
#' @keywords internal
#' @noRd
clean_vcf_value <- function(x) {
  x[!is.na(x) & x %in% c(".", "")] <- NA_character_
  x
}

#' A VCF count the writer accepts, or `NA` (ADR 0038)
#'
#' `DP` and the components of `AD` are VCF `Integer` read counts.  A negative,
#' fractional or overflowing value is not a count: `write_variants_vcf()` refuses
#' it, so the readers report it as absent rather than as a depth.
#' @keywords internal
#' @noRd
vcf_count <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  ok <- !is.na(v) & is.finite(v) & v >= 0 & v == floor(v) &
    v <= .Machine$integer.max
  v[!ok] <- NA_real_
  v
}

#' Turn DP/AD/GT into a confidence weight
#'
#' Adds, to a table of `chrom`/`pos`/`depth` (and optional `alt_depth`/`genotype`):
#'
#' - `alt_fraction` = `alt_depth / depth` (`NA` when either is `NA`, `depth` is
#'   0, or the pair cannot be true: a negative or infinite count, or
#'   `alt_depth > depth`);
#' - `genotype_class` from GT when present: a biallelic `0`/`1` call in either
#'   order and either phase separator (`"0/1"`, `"1/0"`, `"0|1"`, `"1|0"` ->
#'   `"het"`, `"0/0"` -> `"hom_ref"`, `"1/1"` -> `"hom_alt"`, otherwise
#'   `"unknown"`); when GT is absent,
#'   derived from `alt_fraction` (`< 0.2` hom_ref, `> 0.8` hom_alt, else het);
#' - `weight` in `[0, 1]`: the depth term `1 - exp(-depth / min_depth)` applies to
#'   **every** genotype (so the weight rises with depth; the penalty falls).  A
#'   `"het"` with an `alt_fraction` is multiplied by the balance term
#'   `pmax(0, 1 - abs(alt_fraction - 0.5) / 0.5)`; homozygotes are never penalised
#'   (their fraction is legitimately 0 or 1).  `NA` depth or a read count that
#'   cannot be true -> `NA` weight.
#' - `confident` = `!is.na(weight) & depth > 0 & weight >= min_weight`.
#'
#' The depth term is the point of roadmap Y5.3: low coverage degrades every
#' genotype, not just heterozygotes, so a low-depth homozygote is not confident.
#' @param depth a table with `chrom`, `pos`, `depth` (DP) and optional `alt_depth`
#'   (AD of the ALT) and `genotype` (GT), e.g. from [read_variant_depth()].
#' @param min_depth the depth scale of the exponential term (default `3L`): at
#'   this depth the weight is `1 - exp(-1)` ~ 0.632.
#' @param min_weight the `weight` a genotype must reach to be `confident`
#'   (default `0.5`).
#' @return the input with columns `alt_fraction`, `genotype_class`, `weight` and
#'   `confident` appended.
#' @examples
#' variant_confidence(tibble::tibble(
#'   chrom = "Chr1", pos = 1L, depth = 10L, alt_depth = 0L, genotype = "0/0"
#' ))
#' @family QC
#' @export
variant_confidence <- function(depth, min_depth = 3L, min_weight = 0.5) {
  if (!is.numeric(min_depth) || length(min_depth) != 1L || !is.finite(min_depth) || min_depth <= 0) {
    abort_msg("`min_depth` must be a single positive number.")
  }
  if (
    !is.numeric(min_weight) || length(min_weight) != 1L || !is.finite(min_weight) ||
      min_weight < 0 || min_weight > 1
  ) {
    abort_msg("`min_weight` must be one number in [0, 1].")
  }
  x <- tibble::as_tibble(depth)
  need_cols(x, c("chrom", "pos", "depth"), arg = "depth")
  x$chrom <- ath_chrom(x$chrom)

  d <- as.numeric(x$depth)
  ad <- if ("alt_depth" %in% names(x)) as.numeric(x$alt_depth) else rep(NA_real_, nrow(x))
  gt <- if ("genotype" %in% names(x)) as.character(x$genotype) else rep(NA_character_, nrow(x))

  alt_fraction <- ifelse(is.na(d) | is.na(ad) | d == 0, NA_real_, ad / d)
  # A table can say 20 ALT reads out of 10, a negative ALT count, or an infinite
  # depth.  Dividing such a pair produces a "fraction" above 1 (or `Inf`) and a
  # homozygote keeps the full depth weight, so the row reads as a confident
  # call from impossible input.  It carries no evidence: fraction and weight go
  # `NA`, which `confident` already refuses (ADR 0096).  A negative DP stays on
  # ADR 0039's floor: it means "no reads", weight 0, not an abort.
  impossible <- (!is.na(d) & !is.finite(d)) |
    (!is.na(ad) & (!is.finite(ad) | ad < 0 | (!is.na(d) & ad > d)))
  alt_fraction[impossible] <- NA_real_
  genotype_class <- genotype_class(gt, alt_fraction)

  # A negative DP is not evidence of anything; without the floor the depth term
  # is negative and `weight` leaves its documented [0, 1] (ADR 0039).
  depth_weight <- pmax(0, 1 - exp(-d / min_depth))
  balance <- pmax(0, 1 - abs(alt_fraction - 0.5) / 0.5)
  balance[is.na(balance)] <- 1 # no alt_fraction -> no balance penalty
  weight <- depth_weight * ifelse(genotype_class == "het", balance, 1)
  weight[is.na(d)] <- NA_real_
  weight[impossible] <- NA_real_

  out <- x
  out$alt_fraction <- alt_fraction
  out$genotype_class <- genotype_class
  out$weight <- weight
  out$confident <- !is.na(weight) & d > 0 & weight >= min_weight
  out
}

#' Classify a genotype, deriving from `alt_fraction` when GT is absent
#' @keywords internal
#' @noRd
genotype_class <- function(gt, alt_fraction) {
  gt <- as.character(gt)
  frac <- alt_fraction
  out <- rep(NA_character_, length(gt))
  called <- !is.na(gt)
  out[called] <- "unknown" # GT present but not a biallelic 0/1 call
  # `1/0` and `1|0` are the same call as `0/1` and `0|1`: the class is the
  # allele multiset, not the order or the phase separator (ADR 0041).
  dosage <- biallelic_gt_dosage(gt)
  has <- !is.na(dosage)
  out[has] <- c("hom_ref", "het", "hom_alt")[dosage[has] + 1L]

  absent <- is.na(gt)
  out[absent & !is.na(frac) & frac < 0.2] <- "hom_ref"
  out[absent & !is.na(frac) & frac > 0.8] <- "hom_alt"
  out[absent & !is.na(frac) & frac >= 0.2 & frac <= 0.8] <- "het"
  out[absent & is.na(frac)] <- "unknown"
  out
}

#' Drop solver targets that a depth table marks not confident (internal)
#'
#' A target row is dropped when the depth table has a row at the same
#' `(chrom, pos)` with `confident == FALSE`.  A target with **no** depth row is
#' kept: absence of DP is "unknown", not "low confidence".  `NULL` depth leaves
#' the targets unchanged.  If nothing survives, this aborts naming the depth gate
#' and its knobs.
#' @keywords internal
#' @noRd
filter_targets_by_depth <- function(targets, depth) {
  if (is.null(depth)) {
    return(targets)
  }
  tg <- tibble::as_tibble(targets)
  if (!nrow(tg)) {
    return(targets)
  }
  d <- tibble::as_tibble(depth)
  need_cols(d, c("chrom", "pos", "confident"), arg = "depth")
  low <- paste(ath_chrom(d$chrom), d$pos, sep = "|")[!is.na(d$confident) & !d$confident]
  key <- paste(ath_chrom(tg$chrom), tg$pos, sep = "|")
  out <- tg[!key %in% low, , drop = FALSE]
  if (!nrow(out)) {
    msg <- glue::glue(
      "Every target was dropped by the depth gate ",
      "(min_depth = {attr(depth, 'min_depth') %||% 3L}, ",
      "min_weight = {attr(depth, 'min_weight') %||% 0.5})."
    )
    cli::cli_abort(msg)
  }
  out
}
