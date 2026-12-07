# =============================================================================
#  marker_phase.R  --  phase one locus locally, not a whole genome
# =============================================================================
#  GmHapMap ships unphased genotypes.  A primer decides between haplotypes over
#  a few hundred bp, and Beagle only needs a local slice to resolve those.  The
#  slice is `flank` bp around the lead SNP; the returned haplotypes cover a
#  narrower `window` (where a primer can actually sit).  This is deliberately
#  *local* phasing: it says nothing about phase outside the slice.
# =============================================================================

BEAGLE_VERSION <- "5.5 (27Feb25.75f)"
BEAGLE_SOURCE <- list(
  url = "https://faculty.washington.edu/browning/beagle/beagle.27Feb25.75f.jar",
  sha256 = "7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70",
  size = 316844L,
  licence = "GPL-3"
)

#' Cache and verify the Beagle 5.5 jar
#'
#' @param cache_dir tool cache directory; defaults to
#'   `~/.cache/tidymarkers/tools/beagle`.
#' @param verify verify the cached jar against the pinned sha256.
#' @return the path to the jar.
#' @family haplotypes
marker_beagle_jar <- function(cache_dir = NULL, verify = TRUE) {
  dir <- cache_dir %||% fs::path(path.expand("~/.cache"), "tidymarkers", "tools", "beagle")
  fs::dir_create(dir)
  jar <- fs::path(dir, fs::path_file(BEAGLE_SOURCE$url))
  if (fs::file_exists(jar)) {
    if (!verify || identical(hash_file(jar), BEAGLE_SOURCE$sha256)) {
      return(jar)
    }
    fs::file_delete(jar)
  }
  part <- paste0(jar, ".part")
  genome_download(BEAGLE_SOURCE$url, part)
  got <- hash_file(part)
  if (verify && !identical(got, BEAGLE_SOURCE$sha256)) {
    fs::file_delete(part)
    abort_msg(gettextf(
      "Checksum mismatch for the Beagle jar: expected %s, got %s.",
      BEAGLE_SOURCE$sha256, got
    ))
  }
  genome_move(part, jar)
  jar
}

#' Phase a local slice around one lead SNP
#'
#' Extracts `lead +/- flank` from a VCF, phases it with Beagle 5.5, and returns
#' the distinct phased haplotypes over `lead +/- window` (the primer zone).
#' Only biallelic SNPs are used.  The result is local: phase outside the slice
#' is not estimated.
#'
#' If Beagle or its jar is unavailable the function does not invent
#' haplotypes.  It returns an empty haplotype table and a `phasing` record with
#' `fallback = "ld_tags"`: the crate then keeps using the LD tag, and the loss
#' is explicit.
#'
#' @param vcf path to a VCF (a `.tbi`/`.csi` index is created if absent).
#' @param locus one-row data frame or named list with `chrom`, `pos`, `ref`,
#'   `alt`.
#' @param flank half-width (bp) of the phased slice.
#' @param window half-width (bp) of the returned primer zone.
#' @param cache_dir tool cache for the Beagle jar.
#' @param phasing optional named list of Beagle settings: `beagle` (path to an
#'   existing jar; `NULL` uses the cached jar, downloading it once), `java` (the
#'   executable) and `threads` (passed to Beagle).
#' @param maf minimum minor-allele frequency for a variant in the window.
#' @param fallback return the documented LD-tag fallback instead of an error
#'   when phasing is unavailable.
#' @return a list with `haplotypes` (tidy table), `variants` (per-variant MAF
#'   and r2 with the lead), and `phasing` (method and measured parameters).
#' @examples
#' \dontrun{
#' lead <- data.frame(chrom = "Gm06", pos = 18429048, ref = "C", alt = "T")
#' phase <- marker_phase_locus("GmHapMap.vcf.gz", lead)
#' }
#' @family haplotypes
#' @export
marker_phase_locus <- function(vcf, locus, flank = 100000L, window = 2000L,
                               cache_dir = NULL, maf = 0.01, fallback = TRUE,
                               phasing = list()) {
  if (!is.list(phasing)) abort_msg("`phasing` must be a named list.")
  phasing <- utils::modifyList(
    list(beagle = NULL, java = "java", threads = 1L), phasing
  )
  lead <- phase_locus(locus)
  dir <- fs::path_temp(paste0("phase-", lead$chrom, "-", lead$pos))
  fs::dir_create(dir)
  slice <- phase_slice_vcf(
    vcf, lead$chrom, lead$pos - as.integer(flank),
    lead$pos + as.integer(flank),
    dir = dir
  )
  jar <- tryCatch(
    phasing$beagle %||% marker_beagle_jar(cache_dir = cache_dir),
    error = function(e) e
  )
  if (inherits(jar, "error")) {
    if (!fallback) {
      stop(jar)
    }
    return(phase_fallback(lead, flank, window, maf, conditionMessage(jar)))
  }
  phased <- tryCatch(
    {
      read <- phase_read_vcf(beagle_phase(
        slice, jar,
        java = phasing$java, threads = phasing$threads, dir = dir
      ))
      # the VCF may name the contig `glyma.Wm82.gnm2.Gm06`; the caller's locus
      # says `Gm06`, and the crate contract matches on the caller's name
      read$variants$chrom <- lead$chrom
      read
    },
    error = function(e) e
  )
  if (inherits(phased, "error")) {
    if (!fallback) {
      stop(phased)
    }
    return(phase_fallback(lead, flank, window, maf, conditionMessage(phased)))
  }
  phase_haplotypes(phased, lead,
    window = window, maf = maf, flank = flank,
    jar = jar
  )
}

phase_locus <- function(locus) {
  if (is.data.frame(locus)) {
    if (nrow(locus) != 1L) {
      abort_msg("`locus` must have exactly one row.")
    }
    locus <- as.list(locus[1L, , drop = FALSE])
  }
  if (!is.list(locus) || is.null(locus$chrom) || is.null(locus$pos)) {
    abort_msg("`locus` needs `chrom`, `pos`, `ref` and `alt`.")
  }
  if (any(bad_position(locus$pos))) {
    abort_msg(gettextf(
      "`locus$pos` must be a positive whole base pair, not %s.", locus$pos[[1L]]
    ))
  }
  out <- list(
    chrom = as.character(locus$chrom),
    pos = as.integer(locus$pos),
    ref = toupper(as.character(locus$ref %||% NA_character_)),
    alt = toupper(as.character(locus$alt %||% NA_character_))
  )
  if (is.na(out$pos) || out$pos < 1L || is.na(out$chrom) || !nzchar(out$chrom)) {
    abort_msg("`locus` needs a non-empty `chrom` and a positive `pos`.")
  }
  out
}

# A diversity VCF names contigs in its own dialect (SoyBase uses
# `glyma.Wm82.gnm2.Gm06`); a locus names the chromosome (`Gm06`).  Accept an
# exact match, else a unique `.<chrom>`/`_<chrom>` suffix.
phase_contig <- function(vcf, chrom, bcftools = "bcftools") {
  listed <- processx::run(
    bcftools, c("index", "-s", vcf),
    error_on_status = FALSE, echo = FALSE
  )
  if (!identical(listed$status, 0L)) {
    return(chrom)
  }
  contigs <- sub("\t.*$", "", strsplit(listed$stdout, "\n", fixed = TRUE)[[1L]])
  contigs <- contigs[nzchar(contigs)]
  if (chrom %in% contigs) {
    return(chrom)
  }
  hit <- contigs[
    endsWith(contigs, paste0(".", chrom)) | endsWith(contigs, paste0("_", chrom))
  ]
  if (length(hit) == 1L) hit else chrom
}

# The slice is a plain VCF; bcftools does the region seek.  An index is built
# once next to the VCF when the directory is writable; otherwise `-t` streams
# the file (slower, but never writes beside a read-only reference).
phase_slice_vcf <- function(vcf, chrom, start, end, dir, bcftools = "bcftools") {
  if (!fs::file_exists(vcf)) {
    abort_msg("VCF not found: {.path {vcf}}")
  }
  # `start` may be clamped to 1, but a fraction is a refused spelling, not a
  # window to widen.
  if (any(bad_position(start, min = 0L)) || any(bad_position(end))) {
    abort_msg(gettextf("The slice window %s-%s is not stated in whole base pairs.", start, end))
  }
  start <- max(1L, as.integer(start))
  indexed <- any(fs::file_exists(paste0(vcf, c(".tbi", ".csi"))))
  if (!indexed) {
    idx <- processx::run(
      bcftools, c("index", "-t", "-f", vcf),
      error_on_status = FALSE, echo = FALSE
    )
    indexed <- identical(idx$status, 0L)
  }
  if (indexed) {
    chrom <- phase_contig(vcf, chrom, bcftools)
  }
  region <- paste0(chrom, ":", start, "-", as.integer(end))
  out <- fs::path(dir, "slice.vcf")
  args <- c(
    "view", if (indexed) "-r" else "-t", region,
    "-m2", "-M2", "-v", "snps", "-o", out, vcf
  )
  run <- processx::run(bcftools, args, error_on_status = FALSE, echo = FALSE)
  if (!identical(run$status, 0L) || !fs::file_exists(out)) {
    abort_msg(gettextf("bcftools could not slice %s: %s", region, run$stderr))
  }
  out
}

beagle_phase <- function(slice, jar, java = "java", threads = 1L, dir,
                         seed = 42L) {
  out <- fs::path(dir, "phased")
  run <- processx::run(
    java,
    c(
      "-Xmx4g", "-jar", jar, paste0("gt=", slice), paste0("out=", out),
      paste0("nthreads=", as.integer(threads)), paste0("seed=", as.integer(seed))
    ),
    error_on_status = FALSE, echo = FALSE
  )
  phased <- paste0(out, ".vcf.gz")
  if (!identical(run$status, 0L) || !fs::file_exists(phased)) {
    abort_msg(gettextf("Beagle failed: %s", run$stderr))
  }
  phased
}

# Read a phased VCF into an ALT matrix: one row per variant, one column per
# haplotype copy.  `NA` stays `NA`; Beagle normally fills it.
phase_read_vcf <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path) else file(path)
  open(con)
  on.exit(close(con), add = TRUE)
  header <- NULL
  repeat {
    line <- readLines(con, n = 1L, warn = FALSE)
    if (!length(line)) break
    if (startsWith(line, "#CHROM")) {
      header <- line
      break
    }
  }
  if (is.null(header)) {
    abort_msg("The phased VCF has no #CHROM header.")
  }
  fields <- strsplit(header, "\t", fixed = TRUE)[[1L]]
  samples <- fields[-(1:9)]
  dat <- readr::read_tsv(
    path,
    comment = "#", progress = FALSE,
    col_names = c(
      "chrom", "pos", "id", "ref", "alt", "qual", "filter", "info", "format",
      samples
    ),
    col_types = readr::cols(.default = readr::col_character())
  )
  if (nrow(dat) == 0L) {
    abort_msg("The phased VCF has no variants in the slice.")
  }
  bad <- bad_position(dat$pos)
  if (any(bad)) {
    abort_msg(gettextf(
      "The phased VCF states POS %s, which is not a positive whole base pair.",
      dat$pos[[which(bad)[[1L]]]]
    ))
  }
  format <- strsplit(dat$format[[1L]], ":", fixed = TRUE)[[1L]]
  if (!"GT" %in% format) {
    abort_msg("The phased VCF has no GT field.")
  }
  gt <- as.matrix(dat[samples])
  gt <- sub(":.*$", "", gt)
  alt <- matrix(NA, nrow(dat), 2L * length(samples))
  for (i in seq_len(nrow(dat))) {
    for (j in seq_along(samples)) {
      a <- strsplit(gt[i, j], "[|/]", perl = TRUE)[[1L]]
      if (length(a) == 2L && all(a %in% c("0", "1"))) {
        alt[i, 2L * j - 1L] <- a[[1L]] == "1"
        alt[i, 2L * j] <- a[[2L]] == "1"
      }
    }
  }
  list(
    variants = tibble::tibble(
      chrom = dat$chrom, pos = as.integer(dat$pos),
      ref = toupper(dat$ref), alt = toupper(dat$alt)
    ),
    alt = alt,
    n_samples = length(samples)
  )
}

phase_haplotypes <- function(phased, lead, window, maf, flank, jar) {
  v <- phased$variants
  lead_i <- which(v$chrom == lead$chrom & v$pos == lead$pos)
  if (!length(lead_i)) {
    abort_msg(gettextf(
      "Lead SNP %s:%d is not in the phased slice.", lead$chrom, lead$pos
    ))
  }
  lead_i <- lead_i[[1L]]
  if (!is.na(lead$ref) && !identical(v$ref[[lead_i]], lead$ref)) {
    abort_msg(gettextf(
      "Lead SNP %s:%d has REF %s in the VCF, not %s.",
      lead$chrom, lead$pos, v$ref[[lead_i]], lead$ref
    ))
  }
  in_window <- v$pos >= lead$pos - as.integer(window) &
    v$pos <= lead$pos + as.integer(window)
  hap <- phased$alt[in_window, , drop = FALSE]
  vw <- v[in_window, , drop = FALSE]
  p <- rowMeans(hap, na.rm = TRUE)
  maf_v <- pmin(p, 1 - p)
  keep <- (!is.na(maf_v) & maf_v >= maf) | vw$pos == lead$pos
  hap <- hap[keep, , drop = FALSE]
  vw <- vw[keep, , drop = FALSE]
  if (!nrow(vw)) {
    abort_msg("No variant in the primer window passed the MAF filter.")
  }
  dosage <- hap[, seq(1L, ncol(hap), by = 2L), drop = FALSE] +
    hap[, seq(2L, ncol(hap), by = 2L), drop = FALSE]
  lead_dosage <- dosage[match(lead$pos, vw$pos), ]
  r2 <- vapply(seq_len(nrow(hap)), function(i) {
    dose <- dosage[i, ]
    ok <- !is.na(dose) & !is.na(lead_dosage)
    if (sum(ok) < 3L || stats::sd(dose[ok]) == 0 || stats::sd(lead_dosage[ok]) == 0) {
      return(NA_real_)
    }
    stats::cor(dose[ok], lead_dosage[ok])^2
  }, numeric(1))
  variants <- tibble::tibble(
    chrom = vw$chrom, pos = vw$pos, ref = vw$ref, alt = vw$alt,
    maf = maf_v[keep], r2 = r2
  )
  pattern <- apply(hap, 2L, function(col) {
    paste(which(col %in% TRUE), collapse = ",")
  })
  tab <- table(pattern)
  tab <- tab[names(tab) != ""]
  tab <- tab[order(-as.integer(tab))]
  if (!length(tab)) {
    abort_msg("The phased slice has no ALT haplotype in the primer window.")
  }
  rows <- lapply(seq_along(tab), function(k) {
    idx <- as.integer(strsplit(names(tab)[[k]], ",", fixed = TRUE)[[1L]])
    tibble::tibble(
      haplotype = sprintf("%s:%d:H%03d", lead$chrom, lead$pos, k),
      freq = as.numeric(tab[[k]]) / ncol(hap),
      chrom = vw$chrom[idx], pos = vw$pos[idx],
      ref = vw$ref[idx], alt = vw$alt[idx]
    )
  })
  haplotype <- dplyr::bind_rows(rows)
  list(
    haplotypes = haplotype,
    variants = variants,
    phasing = list(
      phaser = "beagle",
      version = BEAGLE_VERSION,
      method = "targeted_local",
      flank = as.integer(flank),
      window = as.integer(window),
      n_samples = phased$n_samples,
      n_variants = nrow(vw),
      n_haplotypes = length(tab),
      maf = maf,
      r2 = if (all(is.na(r2))) NA_real_ else max(r2, na.rm = TRUE),
      jar_sha256 = hash_file(jar),
      phased_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    )
  )
}

phase_fallback <- function(lead, flank, window, maf, reason) {
  empty <- tibble::tibble(
    haplotype = character(), freq = numeric(), chrom = character(),
    pos = integer(), ref = character(), alt = character()
  )
  list(
    haplotypes = empty,
    variants = NULL,
    phasing = list(
      phaser = "none",
      version = NA_character_,
      method = "targeted_local",
      fallback = "ld_tags",
      loss = "no phased haplotypes; the crate keeps the LD tag",
      reason = reason,
      flank = as.integer(flank),
      window = as.integer(window),
      maf = maf,
      r2 = NA_real_,
      lead = lead
    )
  )
}
