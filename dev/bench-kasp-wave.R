#!/usr/bin/env Rscript
# W-T-KASP wave: can the same 60 GmHapMap SNPs reach 80-90% marker design?
#
# Measures, on one fixed cohort and one 10 kb slice per SNP:
#   1. KASP at the plant_m physics profile (the current production profile);
#   2. CAPS/dCAPS fallback for every KASP failure (the marker_tech("gel") route);
#   3. the accepted T1c oracle (best KASP band over six physics profiles) as the
#      counterfactual that bounds "widen the thresholds", joined by locus.
#
# A design counts only when its own checks do not report a specificity failure.
# Slice-level population checks are absent by construction; the report says so.
#
#   Rscript dev/bench-kasp-wave.R [cohort.csv] [out-prefix] [cores]
#
# Cache: ~/.cache/tidymarkers (Wm82.a2.v1 FASTA).

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
cohort <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "dev/bench-kasp-success-2026-11-30-cohort.csv"
}
out_prefix <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "/tmp/opencode/bench-kasp-wave"
}
cores <- if (length(args) >= 3L) {
  as.integer(args[[3L]])
} else {
  max(1L, min(16L, parallel::detectCores() - 1L))
}
limit <- suppressWarnings(as.integer(Sys.getenv("WAVE_LIMIT", "")))
if (is.na(limit) || limit < 1L) limit <- Inf

fa_gz <- marker_genome_fetch("soybean", "Wm82.a2.v1")
fa_plain <- sub("\\.gz$", "", fa_gz)
if (!file.exists(fa_plain)) stop("genome FASTA not found: ", fa_plain, call. = FALSE)

snps <- utils::read.csv(cohort)
snps$chrom <- as.character(snps$chrom)
snps <- snps[seq_len(min(nrow(snps), limit)), , drop = FALSE]
message("cohort: ", nrow(snps), " SNPs from ", cohort)

plant_m <- list(
  flank = 800L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 64),
  as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150,
  com_tm_range = c(55, 66),
  limits = utils::modifyList(KASP_LIMITS, list(
    gc = c(0.30, 0.70), as_tm = c(52, 64), com_tm = c(55, 66),
    amplicon = c(50, 150), max_run = 5L
  ))
)
oracle_csv <- "docs/metrics/kasp-optimization-2026-12-01.oracle.csv"
oracle <- utils::read.csv(oracle_csv)
oracle$chrom <- as.character(oracle$chrom)
oracle <- oracle[, c("chrom", "pos", "ref", "alt", "band", "reason")]
names(oracle)[names(oracle) == "band"] <- "oracle_band"
names(oracle)[names(oracle) == "reason"] <- "oracle_reason"
empty_variants <- tibble::tibble(
  chrom = character(), pos = integer(), ref = character(), alt = character()
)

slice_target <- function(snp) {
  start <- max(1L, snp$pos - 5000L)
  end <- snp$pos + 5000L
  gr <- GenomicRanges::GRanges(snp$chrom, IRanges::IRanges(start, end))
  slice <- Rsamtools::scanFa(fa_plain, gr)
  names(slice) <- snp$chrom
  snp$pos <- snp$pos - start + 1L
  list(genome = slice, snp = snp)
}

# The grader is dev/bench-kasp-success.R's, unchanged: a slice cannot reach a
# population verdict, so `unknown` + every measured check passing is usable.
grade_kasp <- function(m) {
  if (inherits(m, "error")) {
    return(list(
      band = "fail", reason = conditionMessage(m), spec_ok = NA,
      stage = "error", failed = NA_character_
    ))
  }
  verdict <- evaluation_verdict(m)
  ev <- m$evaluation
  checked <- !is.null(ev) && nrow(ev) > 0L
  all_ok <- checked && !any(ev$pass %in% FALSE)
  if (identical(verdict, "unknown") && all_ok) verdict <- "usable"
  risk <- marker_risk(m)
  band <- if (inherits(m, "marker_doomed")) {
    "fail"
  } else if (identical(verdict, "usable")) {
    if (identical(as.character(risk$disc_risk), "medium")) "medium" else "pass"
  } else if (checked && any(ev$pass %in% FALSE)) {
    "fail"
  } else {
    "unknown"
  }
  failed <- if (checked) ev$criterion[ev$pass %in% FALSE] else character()
  reason <- if (inherits(m, "marker_doomed")) {
    if (is.null(m$reason)) "doomed" else m$reason
  } else if (identical(band, "medium")) {
    "discrimination medium"
  } else if (band == "pass") {
    NA_character_
  } else if (length(failed)) {
    failed[[1L]]
  } else {
    verdict
  }
  spec_ok <- if (!checked) {
    NA
  } else {
    spec <- grepl(
      "off-target|in-silico|specificity|mismatch", ev$criterion,
      ignore.case = TRUE
    )
    if (!any(spec)) NA else !any(ev$pass[spec] %in% FALSE)
  }
  list(
    band = band, reason = reason, spec_ok = spec_ok,
    stage = if (inherits(m, "marker_doomed")) m$stage else NA_character_,
    failed = if (length(failed)) {
      paste(failed, collapse = "; ")
    } else {
      NA_character_
    }
  )
}

design_kasp <- function(genome, snp, profile) {
  tryCatch(
    suppressWarnings(do.call(
      marker_design_at,
      c(
        list(
          genome = genome, snp = snp, scheme = "snp",
          variants = empty_variants
        ),
        profile
      )
    )),
    error = function(e) e
  )
}

# CAPS/dCAPS returns NULL when no enzyme route exists.  The designer's pair
# confirm already requires exactly one in-silico product; recompute it here so
# the report can print the number instead of trusting that it ran.
grade_caps <- function(m, genome) {
  if (is.null(m) || !inherits(m, "marker") || inherits(m, "marker_doomed")) {
    return(list(
      ok = FALSE, type = NA_character_, spec_ok = NA,
      products = NA_integer_, off_hits = NA_integer_
    ))
  }
  f <- m$primers$forward[[1L]]
  r <- m$primers$reverse[[1L]]
  radius <- if (isTRUE(m$dcaps)) 1L else 0L
  products <- tryCatch(
    nrow(in_silico_pcr(f, r, genome, max_mismatch = radius)),
    error = function(e) NA_integer_
  )
  hits <- tryCatch(primer_hits(c(f, r), genome), error = function(e) NULL)
  off_hits <- if (is.null(hits) || !nrow(hits)) {
    0L
  } else {
    max(table(hits$primer))
  }
  spec_ok <- isTRUE(!is.na(products) && products == 1L && off_hits <= 1L)
  list(
    ok = TRUE, type = if (isTRUE(m$dcaps)) "dcaps" else "caps",
    spec_ok = spec_ok, products = products, off_hits = off_hits
  )
}

design_caps <- function(genome, snp) {
  tryCatch(
    suppressWarnings(marker_design_at(genome, snp, scheme = "caps", flank = 800L)),
    error = function(e) NULL
  )
}

one_locus <- function(i) {
  raw <- snps[i, c("chrom", "pos", "ref", "alt")]
  sl <- slice_target(raw)
  genome <- sl$genome
  snp <- sl$snp
  timings <- c(kasp = NA_real_, caps = NA_real_)

  t0 <- proc.time()[["elapsed"]]
  km <- design_kasp(genome, snp, plant_m)
  timings[["kasp"]] <- proc.time()[["elapsed"]] - t0
  kg <- grade_kasp(km)
  kasp_ok <- kg$band %in% c("pass", "medium") && !identical(kg$spec_ok, FALSE)

  caps <- list(
    ok = FALSE, type = NA_character_, spec_ok = NA,
    products = NA_integer_, off_hits = NA_integer_
  )
  if (!kasp_ok) {
    t0 <- proc.time()[["elapsed"]]
    cm <- design_caps(genome, snp)
    timings[["caps"]] <- proc.time()[["elapsed"]] - t0
    caps <- grade_caps(cm, genome)
  }
  caps_ok <- isTRUE(caps$ok) && !identical(caps$spec_ok, FALSE)

  combined_ok <- kasp_ok || caps_ok

  tibble::tibble(
    chrom = raw$chrom, pos = raw$pos, ref = raw$ref, alt = raw$alt,
    kasp_band = kg$band, kasp_reason = kg$reason, kasp_stage = kg$stage,
    kasp_failed = kg$failed, kasp_spec_ok = kg$spec_ok,
    kasp_ok = kasp_ok,
    caps_type = caps$type, caps_ok = caps_ok, caps_spec_ok = caps$spec_ok,
    caps_products = caps$products, caps_off_hits = caps$off_hits,
    combined_ok = combined_ok,
    kasp_sec = timings[["kasp"]], caps_sec = timings[["caps"]]
  )
}

message("running ", nrow(snps), " loci on ", min(cores, nrow(snps)), " cores")
t_start <- proc.time()[["elapsed"]]
rows <- parallel::mclapply(
  seq_len(nrow(snps)), one_locus,
  mc.cores = min(cores, nrow(snps)), mc.preschedule = FALSE
)
res <- dplyr::bind_rows(rows)
res$elapsed_sec <- proc.time()[["elapsed"]] - t_start
res <- dplyr::left_join(
  res, oracle,
  by = c("chrom", "pos", "ref", "alt")
)
res$oracle_ok <- res$oracle_band %in% c("pass", "medium")
# A locus the six-profile KASP oracle cannot design and CAPS/dCAPS cannot
# design either is unreachable by every path measured in T1c and this wave.
res$structural <- !res$oracle_ok & !res$caps_ok

utils::write.csv(res, paste0(out_prefix, ".csv"), row.names = FALSE)

n <- nrow(res)
rate <- function(x) round(sum(x) / n, 3)
spec_bad <- (res$kasp_ok & res$kasp_spec_ok %in% FALSE) |
  (res$caps_ok & res$caps_spec_ok %in% FALSE)
counts <- tibble::tibble(
  metric = c(
    "n", "kasp_plant_m", "kasp_plant_m_rate", "caps_attempted",
    "caps_natural", "caps_dcaps", "caps_ok", "combined_success",
    "combined_rate", "failed_both", "no_caps_route", "spec_rejections",
    "t1c_oracle", "t1c_oracle_mismatch"
  ),
  value = c(
    n, sum(res$kasp_ok), rate(res$kasp_ok), sum(!res$kasp_ok),
    sum(res$caps_type == "caps", na.rm = TRUE),
    sum(res$caps_type == "dcaps", na.rm = TRUE), sum(res$caps_ok),
    sum(res$combined_ok), rate(res$combined_ok),
    sum(!res$combined_ok), sum(!res$kasp_ok & is.na(res$caps_type)),
    sum(spec_bad), sum(res$oracle_ok), sum(res$kasp_ok != res$oracle_ok)
  )
)
print(counts, n = 20)

reasons <- res |>
  dplyr::filter(!.data$combined_ok) |>
  dplyr::count(
    .data$oracle_band, .data$kasp_stage, .data$kasp_reason,
    .data$caps_type,
    sort = TRUE
  )
print(reasons, n = 40)

timing <- res |>
  dplyr::summarise(
    kasp_s = round(mean(.data$kasp_sec, na.rm = TRUE), 2),
    caps_s = round(mean(.data$caps_sec, na.rm = TRUE), 2),
    wall_s = round(max(.data$elapsed_sec), 1)
  )
print(timing)

utils::write.csv(counts, paste0(out_prefix, ".summary.csv"), row.names = FALSE)
utils::write.csv(reasons, paste0(out_prefix, ".reasons.csv"), row.names = FALSE)
message("wrote ", paste0(out_prefix, ".csv"))
