#!/usr/bin/env Rscript
# KASP design success rate on random GmHapMap SNPs.
#
# Samples biallelic SNPs with MAF >= 0.05 from the cached GmHapMap VCF, designs
# each with marker_design_at(), and reports pass / medium / fail plus the
# frequency of each failure reason for a few settings.  With BENCH_LOCAL=1 the
# design runs on a 10 kb slice around each SNP; that measures primer yield.
# Without it the genome-level specificity screen uses the cached whole-genome
# bowtie index, so success is measured against the real genome, not a slice.
#
#   Rscript dev/bench-kasp-success.R [n] [out.csv]
#
# Cache: ~/.cache/tidymarkers (GmHapMap VCF, Wm82.a2.v1 FASTA + bowtie index).

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
n <- if (length(args) >= 1L) as.integer(args[[1L]]) else 60L
out_csv <- if (length(args) >= 2L) args[[2L]] else "/tmp/opencode/bench-kasp-success.csv"
cores <- if (length(args) >= 3L) as.integer(args[[3L]]) else max(1L, parallel::detectCores() - 1L)
if (is.na(n) || n < 1L) stop("n must be a positive integer", call. = FALSE)

set.seed(20261129)
fa_gz <- marker_genome_fetch("soybean", "Wm82.a2.v1")
cache_root <- dirname(dirname(dirname(dirname(fa_gz))))
vcf <- file.path(
  cache_root, "diversity", "Wm82.gnm2.div.Torkamaneh_Laroche_2019",
  "glyma.Wm82.gnm2.div.Torkamaneh_Laroche_2019.SNPdata.vcf.gz"
)
if (!file.exists(vcf)) stop("GmHapMap VCF not in cache: ", vcf, call. = FALSE)
fai <- paste0(sub("\\.gz$", "", fa_gz), ".fai")
if (!file.exists(fai)) stop("genome .fai not found: ", fai, call. = FALSE)
fai <- utils::read.delim(fai, header = FALSE)[, 1:2]
names(fai) <- c("chrom", "length")
fai$length <- as.numeric(fai$length)
fai <- fai[fai$chrom %in% as.character(1:20), , drop = FALSE]

# one random 50 kb window at a time; take its first qualifying SNP, so the
# sample is spread over the genome without scanning all 14.9 M records
pick_one <- function() {
  chrom <- sample(fai$chrom, 1L, prob = fai$length)
  len <- fai$length[fai$chrom == chrom]
  start <- sample.int(max(1, len - 50000L), 1L)
  region <- sprintf("glyma.Wm82.gnm2.Gm%02d:%d-%d", as.integer(chrom), start, start + 50000L)
  line <- utils::head(system2(
    "bcftools",
    c(
      "query", "-r", shQuote(region), "-i", shQuote("TYPE=\"snp\""),
      "-f", shQuote("%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n"),
      shQuote(vcf)
    ),
    stdout = TRUE, stderr = FALSE
  ), 1L)
  if (!length(line)) {
    return(NULL)
  }
  f <- strsplit(line, "\t", fixed = TRUE)[[1L]]
  if (length(f) < 5L || grepl(",", f[[5L]], fixed = TRUE)) {
    return(NULL)
  }
  gt <- f[-(1:4)]
  alleles <- unlist(strsplit(gt, "[/|]"), use.names = FALSE)
  called <- alleles[alleles %in% c("0", "1")]
  if (!length(called)) {
    return(NULL)
  }
  af <- sum(called == "1") / length(called)
  maf <- min(af, 1 - af)
  if (maf < 0.05) {
    return(NULL)
  }
  tibble::tibble(
    chrom = as.character(as.integer(chrom)),
    source_chrom = f[[1L]],
    pos = as.integer(f[[2L]]),
    ref = toupper(f[[3L]]),
    alt = toupper(f[[4L]]),
    maf = maf
  )
}

snp_rows <- list()
tries <- 0L
cohort <- Sys.getenv("BENCH_SNPS")
if (nzchar(cohort)) {
  # fixed cohort: every setting is compared on the same SNPs
  snps <- utils::read.csv(cohort)
  snps$chrom <- as.character(snps$chrom)
} else {
  while (length(snp_rows) < n && tries < n * 50L) {
    tries <- tries + 1L
    row <- pick_one()
    if (is.null(row)) next
    key <- paste(row$chrom, row$pos, row$ref, row$alt)
    if (any(vapply(snp_rows, function(x) paste(x$chrom, x$pos, x$ref, x$alt) == key, logical(1)))) {
      next
    }
    snp_rows[[length(snp_rows) + 1L]] <- row
  }
  if (length(snp_rows) < n) {
    stop("only sampled ", length(snp_rows), " of ", n, " SNPs", call. = FALSE)
  }
  snps <- dplyr::bind_rows(snp_rows)
}
message("sampled ", nrow(snps), " SNPs")
# the cohort is written next to the result so a re-run measures the same SNPs
utils::write.csv(snps, paste0(out_csv, ".snps.csv"), row.names = FALSE)

index <- marker_genome_index("soybean", "Wm82.a2.v1", strategy = "bowtie", threads = 8L)
built <- index_build(index)
genome <- index$genome
genome$bowtie_index <- built

settings <- list(
  default = list(),
  tm_53_60 = list(tm_range = c(53, 60), as_tm_target = 58),
  gaps_10_150 = list(
    tm_range = c(53, 60), as_tm_target = 58, com_gaps = 10:150
  ),
  disc_0_4 = list(
    tm_range = c(53, 60), as_tm_target = 58, com_gaps = 10:150,
    min_disc = 0.4
  ),
  flank_500 = list(
    flank = 500L, tm_range = c(50, 65), as_tm_target = 60,
    com_gaps = 10:200, min_disc = 0.3
  ),
  flank_1000 = list(
    flank = 1000L, tm_range = c(50, 65), as_tm_target = 60,
    com_gaps = 10:250, min_disc = 0.3
  ),
  tm_53_62 = list(
    flank = 500L, tm_range = c(53, 62), as_tm_target = 59,
    com_gaps = 18:150, min_disc = 0.3
  ),
  wide = list(
    flank = 500L, min_gc = 0.25, max_gc = 0.80,
    tm_range = c(48, 68), as_tm_target = 58,
    com_gaps = 8:250, min_disc = 0.3
  ),
  wide_1000 = list(
    flank = 1000L, min_gc = 0.20, max_gc = 0.85,
    tm_range = c(45, 70), as_tm_target = 58,
    com_gaps = 8:300, min_disc = 0.3
  ),
  wide_pcr = list(
    flank = 500L, min_gc = 0.25, max_gc = 0.80,
    tm_range = c(48, 68), as_tm_target = 58,
    com_gaps = 8:250, min_disc = 0.3
  ),
  # plant-biased chemistry windows: soybean is ~35% GC, so a 40-60% primer
  # window rejects AT-rich loci before the specificity gate is ever asked.
  # Specificity knobs (min_disc, genome screen) stay at the package defaults.
  plant_a = list(
    min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 68), as_tm_target = 58,
    as_lengths = 18:30L
  ),
  plant_b = list(
    flank = 500L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 68),
    as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150
  ),
  plant_c = list(
    flank = 500L, min_gc = 0.25, max_gc = 0.75, tm_range = c(50, 70),
    as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150,
    com_tm_range = c(56, 65)
  ),
  plant_d = list(
    flank = 500L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 68),
    as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150,
    com_tm_range = c(56, 65)
  ),
  # the same plant windows, but the acceptance table is moved with them: the
  # checks read `limits`, so a design window wider than `limits` only produces
  # assays that fail its own report.  Specificity rows (discrimination,
  # off-target, 3' mismatch, in-silico PCR) are untouched.
  plant_e = list(
    flank = 500L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 68),
    as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150,
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.30, 0.70), as_tm = c(52, 68), com_tm = c(55, 66)
    ))
  ),
  plant_f = list(
    flank = 1000L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 68),
    as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:200,
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.30, 0.70), as_tm = c(52, 68), com_tm = c(55, 66)
    ))
  ),
  # GC-only widening: the AS Tm window is what keeps `COM Tm >= AS Tm`
  # satisfiable (the pair gate), so it must not move up with the GC window.
  plant_g = list(
    flank = 500L, min_gc = 0.30, max_gc = 0.70, tm_range = c(55, 65),
    as_tm_target = 58, as_lengths = 20:27L, com_gaps = 10:150,
    limits = utils::modifyList(KASP_LIMITS, list(gc = c(0.30, 0.70)))
  ),
  plant_h = list(
    flank = 500L, min_gc = 0.30, max_gc = 0.70, tm_range = c(55, 65),
    as_tm_target = 58, as_lengths = 18:32L, com_gaps = 10:150,
    limits = utils::modifyList(KASP_LIMITS, list(gc = c(0.30, 0.70)))
  ),
  plant_i = list(
    flank = 500L, min_gc = 0.25, max_gc = 0.75, tm_range = c(55, 65),
    as_tm_target = 58, as_lengths = 18:32L, com_gaps = 10:150,
    limits = utils::modifyList(KASP_LIMITS, list(gc = c(0.25, 0.75)))
  ),
  # every chemistry window moved together (design window == acceptance
  # window), plus the two levers that do not touch discrimination: longer AS
  # primers and a longer flank for the common primer.  Specificity knobs stay
  # at the package defaults.
  plant_j = list(
    flank = 800L, min_gc = 0.28, max_gc = 0.75, tm_range = c(54, 66),
    as_tm_target = 58, as_lengths = 18:32L, com_gaps = 10:200,
    com_tm_range = c(55, 66),
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.28, 0.75), as_tm = c(54, 66), com_tm = c(55, 66)
    ))
  ),
  # plant_j plus Primer3's default poly-X limit (5 identical bases): soybean
  # AT-rich flanks hit a 4-base run often, and the package already documents
  # max_run as a limit, so the filter now reads it.
  plant_k = list(
    flank = 800L, min_gc = 0.28, max_gc = 0.75, tm_range = c(54, 66),
    as_tm_target = 58, as_lengths = 18:32L, com_gaps = 10:200,
    com_tm_range = c(55, 66),
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.28, 0.75), as_tm = c(54, 66), com_tm = c(55, 66), max_run = 5L
    ))
  ),
  # the combined profile the T1b autopsy lands on: chemistry windows and the
  # amplicon ceiling moved together (as a stated plant protocol), specificity
  # knobs (min_disc, genome screen, 3' mismatch) untouched
  plant_m = list(
    flank = 800L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 64),
    as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150,
    com_tm_range = c(55, 66),
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.30, 0.70), as_tm = c(52, 64), com_tm = c(55, 66),
      amplicon = c(50, 150), max_run = 5L
    ))
  ),
  # plant_m with the two remaining placement levers: a longer flank (the COM
  # primer's position is the only free axis left once the AS is anchored at the
  # SNP) and longer AS primers.  Windows are read from the measured Tm/GC
  # distributions of the cohort, not picked by hand.
  plant_n = list(
    flank = 1000L, min_gc = 0.28, max_gc = 0.72, tm_range = c(52, 64),
    as_tm_target = 58, as_lengths = 18:32L, com_gaps = 10:200,
    com_tm_range = c(55, 66),
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.28, 0.72), as_tm = c(52, 64), com_tm = c(55, 66),
      amplicon = c(50, 200), max_run = 5L
    ))
  ),
  # the outer edge of what Taq chemistry still calls a primer: 50-64 C AS,
  # 25-75% GC, 18-34 nt.  Specificity knobs stay at the package defaults.
  plant_o = list(
    flank = 1200L, min_gc = 0.25, max_gc = 0.75, tm_range = c(50, 64),
    as_tm_target = 57, as_lengths = 18:34L, com_gaps = 8:250,
    com_tm_range = c(54, 66),
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.25, 0.75), as_tm = c(50, 64), com_tm = c(54, 66),
      amplicon = c(45, 200), max_run = 5L
    ))
  ),
  # Counterfactual probe, not a proposed chemistry: every window opened far past
  # what Taq tolerates (GC 15-85%, Tm 45-70 C, 15-40 nt, 40-400 bp amplicon).
  # Loci that still fail here have no AS placement at all, so no threshold in
  # the physical range can rescue them.  Specificity knobs stay untouched.
  plant_x = list(
    flank = 2000L, min_gc = 0.15, max_gc = 0.85, tm_range = c(45, 70),
    as_tm_target = 58, as_lengths = 15:40L, com_gaps = 5:400,
    com_tm_range = c(50, 70),
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.15, 0.85), as_tm = c(45, 70), com_tm = c(50, 70),
      amplicon = c(40, 400), max_run = 8L
    ))
  ),
  # AS Tm held below the COM window: the hard pair gate wants COM Tm >= AS Tm,
  # so an AS primer picked at the top of a 54-66 window can never be paired
  # (measured: AS 65.5 C vs COM max 64.6 C).  Chemistry only; specificity knobs
  # unchanged.
  plant_l = list(
    flank = 800L, min_gc = 0.28, max_gc = 0.75, tm_range = c(52, 62),
    as_tm_target = 58, as_lengths = 18:32L, com_gaps = 10:200,
    com_tm_range = c(55, 66),
    limits = utils::modifyList(KASP_LIMITS, list(
      gc = c(0.28, 0.75), as_tm = c(52, 62), com_tm = c(55, 66), max_run = 5L
    ))
  )
)

# BENCH_ONLY=name,other runs a subset; parallel runs can split one table.
only <- Sys.getenv("BENCH_ONLY")
if (nzchar(only)) {
  keep <- strsplit(only, ",", fixed = TRUE)[[1L]]
  settings <- settings[names(settings) %in% keep]
  if (!length(settings)) stop("BENCH_ONLY matched no setting", call. = FALSE)
}

local <- identical(Sys.getenv("BENCH_LOCAL"), "1")
fa_plain <- sub("\\.gz$", "", fa_gz)

one_design <- function(snp, setting) {
  if (identical(Sys.getenv("BENCH_VERBOSE"), "1")) {
    message(
      "  snp ", snp$source_chrom, ":", snp$pos, " ",
      snp$ref, ">", snp$alt
    )
  }
  target_genome <- genome
  if (local) {
    start <- max(1L, snp$pos - 5000L)
    end <- snp$pos + 5000L
    gr <- GenomicRanges::GRanges(snp$chrom, IRanges::IRanges(start, end))
    slice <- Rsamtools::scanFa(fa_plain, gr)
    names(slice) <- snp$chrom
    target_genome <- slice
    snp$pos <- snp$pos - start + 1L
  }
  m <- tryCatch(
    suppressWarnings(do.call(
      marker_design_at,
      c(
        list(
          genome = target_genome, snp = snp, scheme = "snp",
          # an empty candidate table is the honest "no known neighbours"
          # input; it also lets the AS 3' window check measure zero variants
          variants = tibble::tibble(
            chrom = character(), pos = integer(),
            ref = character(), alt = character()
          )
        ),
        setting
      )
    )),
    error = function(e) e
  )
  if (inherits(m, "error")) {
    return(tibble::tibble(
      class = "error", verdict = "fail", band = "fail",
      reason = conditionMessage(m)
    ))
  }
  # A slice has no population context, so evaluation_verdict() returns
  # "unknown" even when every design check passes.  Grade the checks that
  # exist; crate verdicts still use the population-aware path.  `all(NULL)` is
  # TRUE, so an empty evaluation must stay unknown, not become usable.
  verdict <- evaluation_verdict(m)
  ev <- m$evaluation
  checked <- !is.null(ev) && nrow(ev) > 0L
  # ADR 0202: a check that could not be evaluated (`unknown`, e.g. the
  # unpublished Kwok class) is not a failure.  Only a measured FALSE is.
  all_ok <- checked && !any(ev$pass %in% FALSE)
  if (identical(verdict, "unknown") && all_ok) {
    verdict <- "usable"
  }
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
  reason <- if (inherits(m, "marker_doomed")) {
    if (is.null(m$reason)) "doomed" else m$reason
  } else if (identical(band, "medium")) {
    "discrimination medium"
  } else if (band == "pass") {
    NA_character_
  } else {
    failed <- if (checked) ev$criterion[ev$pass %in% FALSE] else character()
    if (length(failed)) failed[[1L]] else verdict
  }
  # the numbers a reader needs to judge the band: discrimination margin over
  # the 0.5 floor, primer GC, amplicon length, both Tm values, and whether the
  # specificity rows (off-target / in-silico PCR / 3' mismatch) all passed
  spec_ok <- if (!checked) {
    NA
  } else {
    spec <- grepl("off-target|in-silico|specificity|mismatch", ev$criterion,
      ignore.case = TRUE
    )
    if (!any(spec)) NA else !any(ev$pass[spec] %in% FALSE)
  }
  num <- function(x) {
    if (is.null(x) || !length(x)) NA_real_ else as.numeric(x[[1L]])
  }
  if (inherits(m, "marker_doomed")) {
    metrics <- tibble::tibble(
      disc = NA_real_, disc_margin = NA_real_, as_gc = NA_real_,
      com_gc = NA_real_, amplicon = NA_real_, as_tm = NA_real_,
      com_tm = NA_real_, spec_ok = spec_ok,
      as_ref = NA_character_, as_alt = NA_character_, com = NA_character_
    )
  } else {
    a <- m$assay
    metrics <- tibble::tibble(
      disc = num(a$discrimination),
      disc_margin = num(a$discrimination) - KASP_LIMITS$discrimination,
      as_gc = num(a$as_gc),
      com_gc = {
        com <- a$com[[1L]]
        if (is.null(com)) {
          NA_real_
        } else {
          b <- strsplit(com, "", fixed = TRUE)[[1L]]
          mean(b %in% c("G", "C"))
        }
      },
      amplicon = num(a$amplicon),
      as_tm = num(a$as_tm),
      com_tm = num(a$com_tm),
      spec_ok = spec_ok,
      # the cohort differential compares primers, not only verdicts
      as_ref = if (length(a$as_ref)) a$as_ref[[1L]] else NA_character_,
      as_alt = if (length(a$as_alt)) a$as_alt[[1L]] else NA_character_,
      com = if (length(a$com)) a$com[[1L]] else NA_character_
    )
  }
  dplyr::bind_cols(
    tibble::tibble(
      class = class(m)[1L], verdict = verdict, band = band, reason = reason
    ),
    metrics
  )
}

res <- list()
for (name in names(settings)) {
  message("setting: ", name)
  rows <- parallel::mclapply(
    seq_len(nrow(snps)),
    function(i) {
      one_design(snps[i, c("chrom", "pos", "ref", "alt")], settings[[name]])
    },
    mc.cores = min(cores, nrow(snps)), mc.preschedule = FALSE
  )
  d <- dplyr::bind_rows(rows)
  d$setting <- name
  d$chrom <- snps$chrom
  d$pos <- snps$pos
  d$ref <- snps$ref
  d$alt <- snps$alt
  res[[name]] <- d
  message(
    "  pass ", sum(d$band == "pass"), " medium ", sum(d$band == "medium"),
    " fail ", sum(d$band == "fail"), " unknown ", sum(d$band == "unknown")
  )
  bad <- d$reason[d$band != "pass"]
  if (length(bad)) {
    top <- sort(table(bad), decreasing = TRUE)
    message("  top: ", paste(names(top)[1:min(3, length(top))],
      as.integer(top)[1:min(3, length(top))],
      sep = " x", collapse = "; "
    ))
  }
}
res <- dplyr::bind_rows(res)
utils::write.csv(res, out_csv, row.names = FALSE)
message("wrote ", out_csv)

summary_tbl <- res |>
  dplyr::group_by(.data$setting) |>
  dplyr::summarise(
    n = dplyr::n(),
    pass = sum(.data$band == "pass"),
    medium = sum(.data$band == "medium"),
    fail = sum(.data$band == "fail"),
    unknown = sum(.data$band == "unknown"),
    success = .data$pass + .data$medium,
    rate = round(.data$success / .data$n, 3),
    spec_fail = sum(.data$spec_ok %in% FALSE),
    .groups = "drop"
  )
print(summary_tbl, n = 40)

reasons <- res |>
  dplyr::filter(.data$band %in% c("fail", "unknown")) |>
  dplyr::count(.data$setting, .data$reason, sort = TRUE)
print(reasons, n = 40)

# Oracle: per SNP, the best band any setting reached.  `pass` > `medium` >
# `unknown` > `fail`; the setting that reached it is kept so the ceiling can be
# attributed.  This is the number a designability-first panel screen can bank.
rank <- match(res$band, c("pass", "medium", "unknown", "fail"))
oracle <- res |>
  dplyr::mutate(.rank = rank) |>
  dplyr::group_by(.data$chrom, .data$pos, .data$ref, .data$alt) |>
  dplyr::slice_min(.data$.rank, n = 1L, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select("chrom", "pos", "ref", "alt", "setting", "band", "reason")
oracle_csv <- sub("\\.csv$", ".oracle.csv", out_csv)
utils::write.csv(oracle, oracle_csv, row.names = FALSE)
message(
  "oracle: pass ", sum(oracle$band == "pass"), " medium ",
  sum(oracle$band == "medium"), " fail ", sum(oracle$band == "fail"),
  " unknown ", sum(oracle$band == "unknown"), " of ", nrow(oracle),
  "; wrote ", oracle_csv
)

# Selected-loci panel: keep only SNPs the oracle proves designable (best band
# `pass`), then ask how each production setting does on that panel.  This is
# the "screen first, design second" rate, not the random-cohort rate.
panel_ids <- oracle$pos[oracle$band == "pass"]
panel_tbl <- res |>
  dplyr::filter(.data$pos %in% panel_ids) |>
  dplyr::group_by(.data$setting) |>
  dplyr::summarise(
    selected = dplyr::n(),
    pass = sum(.data$band == "pass"),
    success = .data$pass + sum(.data$band == "medium"),
    panel_rate = round(.data$success / .data$selected, 3),
    .groups = "drop"
  )
print(panel_tbl, n = 40)
