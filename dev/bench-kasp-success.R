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
message("sampled ", nrow(snps), " SNPs")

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
    com_gaps = 8:250, min_disc = 0.3,
    specificity_candidates = 5L, pair_screen = 5L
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
  all_ok <- checked && isTRUE(all(ev$pass %in% TRUE))
  if (identical(verdict, "unknown") && all_ok) {
    verdict <- "usable"
  }
  risk <- marker_risk(m)
  band <- if (inherits(m, "marker_doomed")) {
    "fail"
  } else if (identical(verdict, "usable")) {
    if (identical(as.character(risk$disc_risk), "medium")) "medium" else "pass"
  } else if (checked && any(!ev$pass %in% TRUE)) {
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
    failed <- if (checked) ev$criterion[!ev$pass %in% TRUE] else character()
    if (length(failed)) failed[[1L]] else verdict
  }
  tibble::tibble(
    class = class(m)[1L], verdict = verdict, band = band, reason = reason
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
    .groups = "drop"
  )
print(summary_tbl)

reasons <- res |>
  dplyr::filter(.data$band %in% c("fail", "unknown")) |>
  dplyr::count(.data$setting, .data$reason, sort = TRUE)
print(reasons, n = 40)
