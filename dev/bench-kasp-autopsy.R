#!/usr/bin/env Rscript
# Autopsy of KASP design failures on the fixed 60-SNP cohort.
#
# For every SNP the default design runs first.  A failure is attributed to one
# criterion: either the doom stage's own message, or the first measured FALSE in
# the acceptance table (with its observed value and limit).  The SNP is then
# re-designed with exactly one rule lifted, chosen from a small ladder per
# killer; the first lift that yields a usable design is recorded, so the table
# answers "what would happen if only this rule were relaxed", not "what would
# happen if the whole design were widened".
#
#   Rscript dev/bench-kasp-autopsy.R [out.csv] [cores]
#
# With BENCH_LOCAL=0 the design runs on the whole genome (slow, real off-target
# screen); the default is the 10 kb slice, which measures primer yield.
#
# Physical gates (3' mismatch class, off-target hits, in-silico PCR products,
# inverted repeats, hairpin/duplex dG) are never lifted: the script records
# them as "physical" and leaves the design failing.

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
out_csv <- if (length(args) >= 1L) args[[1L]] else "/tmp/opencode/kasp-autopsy.csv"
cores <- if (length(args) >= 2L) as.integer(args[[2L]]) else 2L
local <- !identical(Sys.getenv("BENCH_LOCAL"), "0")

cohort_csv <- Sys.getenv(
  "BENCH_SNPS",
  file.path("dev", "bench-kasp-success-2026-11-30-cohort.csv")
)
if (!file.exists(cohort_csv)) stop("cohort not found: ", cohort_csv, call. = FALSE)
snps <- utils::read.csv(cohort_csv)
snps$chrom <- as.character(snps$chrom)

fa_gz <- marker_genome_fetch("soybean", "Wm82.a2.v1")
fa_plain <- sub("\\.gz$", "", fa_gz)
index <- marker_genome_index("soybean", "Wm82.a2.v1", strategy = "bowtie", threads = 8L)
built <- index_build(index)
genome <- index$genome
genome$bowtie_index <- built

empty_variants <- tibble::tibble(
  chrom = character(), pos = integer(), ref = character(), alt = character()
)

run_design <- function(snp, setting) {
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
          variants = empty_variants
        ),
        setting
      )
    )),
    error = function(e) e
  )
  if (inherits(m, "error")) {
    return(list(
      band = "fail", verdict = "fail", reason = conditionMessage(m),
      stage = "error", criterion = NA_character_, observed = NA_character_,
      limit = NA_character_, spec_ok = NA, doomed = TRUE
    ))
  }
  verdict <- evaluation_verdict(m)
  ev <- m$evaluation
  checked <- !is.null(ev) && nrow(ev) > 0L
  all_ok <- checked && !any(ev$pass %in% FALSE)
  if (identical(verdict, "unknown") && all_ok) verdict <- "usable"
  risk <- marker_risk(m)
  doomed <- inherits(m, "marker_doomed")
  band <- if (doomed) {
    "fail"
  } else if (identical(verdict, "usable")) {
    if (identical(as.character(risk$disc_risk), "medium")) "medium" else "pass"
  } else if (checked && any(ev$pass %in% FALSE)) {
    "fail"
  } else {
    "unknown"
  }
  spec_ok <- if (!checked) {
    NA
  } else {
    spec <- grepl("off-target|in-silico|specificity|mismatch", ev$criterion,
      ignore.case = TRUE
    )
    if (!any(spec)) NA else !any(ev$pass[spec] %in% FALSE)
  }
  failed <- if (checked) which(ev$pass %in% FALSE) else integer()
  first <- if (length(failed)) failed[[1L]] else NA_integer_
  list(
    band = band, verdict = verdict,
    reason = if (doomed) {
      if (is.null(m$reason)) "doomed" else m$reason
    } else {
      if (band == "pass") {
        NA_character_
      } else if (length(failed)) {
        ev$criterion[[first]]
      } else {
        verdict
      }
    },
    stage = if (doomed) {
      (m$stage %||% NA_character_)
    } else if (length(failed)) {
      ev$stage[[first]]
    } else {
      NA_character_
    },
    criterion = if (length(failed)) ev$criterion[[first]] else NA_character_,
    observed = if (length(failed)) as.character(ev$observed[[first]]) else NA_character_,
    limit = if (length(failed)) as.character(ev$limit[[first]]) else NA_character_,
    spec_ok = spec_ok, doomed = doomed
  )
}

# one rule per lift; `limits` moves with the design window because the
# acceptance table reads it (a wider window than the limits only produces
# assays that fail their own report)
lift <- list(
  gc = function() {
    list(
      min_gc = 0.25, max_gc = 0.80,
      limits = utils::modifyList(KASP_LIMITS, list(gc = c(0.25, 0.80)))
    )
  },
  tm = function() {
    list(
      tm_range = c(50, 70),
      limits = utils::modifyList(KASP_LIMITS, list(as_tm = c(50, 70)))
    )
  },
  com_tm = function() {
    list(
      com_tm_range = c(50, 70),
      limits = utils::modifyList(KASP_LIMITS, list(com_tm = c(50, 70)))
    )
  },
  as_length = function() list(as_lengths = 18:32L),
  max_run = function() {
    list(
      limits = utils::modifyList(KASP_LIMITS, list(max_run = 5L))
    )
  },
  com_gaps = function() list(com_gaps = 18:80),
  amplicon = function() {
    list(
      limits = utils::modifyList(KASP_LIMITS, list(amplicon = c(50, 150)))
    )
  },
  disc = function() {
    list(
      min_disc = 0.4,
      limits = utils::modifyList(KASP_LIMITS, list(discrimination = 0.4))
    )
  }
)

# the ladder is ordered from the cheapest, most local lift to the one that
# touches a specificity knob last
ladder <- function(res) {
  txt <- paste(res$reason, res$criterion)
  if (grepl("No AS primer passed the GC/Tm", txt, fixed = TRUE) ||
    grepl("^AS GC$", res$criterion)) {
    return(c("gc", "tm", "as_length"))
  }
  if (grepl("No AS primer survived", txt, fixed = TRUE) ||
    grepl("^AS Tm", res$criterion) || grepl("AS Tm \\(", txt)) {
    return(c("tm", "gc", "disc"))
  }
  if (grepl("No common primer passed", txt, fixed = TRUE)) {
    return(c("com_gaps", "gc", "tm"))
  }
  if (grepl("^COM Tm", res$criterion)) {
    return(c("com_tm", "tm", "amplicon"))
  }
  if (grepl("No candidate assay survived", txt, fixed = TRUE)) {
    return(c("amplicon", "tm", "com_gaps"))
  }
  if (grepl("homopolymer|run of", tolower(txt))) {
    return("max_run")
  }
  if (grepl("amplicon", tolower(txt))) {
    return("amplicon")
  }
  character()
}

physical <- function(res) {
  txt <- paste(res$reason, res$criterion)
  grepl(
    "3' mismatch|off-target|in-silico|inverted repeat|hairpin|duplex|homodimer",
    txt,
    ignore.case = TRUE
  )
}

autopsy <- function(snp) {
  base <- run_design(snp, list())
  row <- tibble::tibble(
    chrom = snp$chrom, pos = snp$pos, ref = snp$ref, alt = snp$alt,
    band = base$band, stage = base$stage, killer = base$reason,
    criterion = base$criterion, observed = base$observed, limit = base$limit
  )
  if (identical(base$band, "pass") || identical(base$band, "medium")) {
    return(dplyr::bind_cols(row, tibble::tibble(
      lift = NA_character_, lifts_tried = NA_character_,
      band_after = base$band, spec_after = base$spec_ok,
      physical = FALSE
    )))
  }
  if (physical(base)) {
    return(dplyr::bind_cols(row, tibble::tibble(
      lift = "not lifted: physical gate", lifts_tried = NA_character_,
      band_after = base$band,
      spec_after = base$spec_ok, physical = TRUE
    )))
  }
  names <- ladder(base)
  if (!length(names)) {
    return(dplyr::bind_cols(row, tibble::tibble(
      lift = "no lift defined", lifts_tried = NA_character_,
      band_after = base$band,
      spec_after = base$spec_ok, physical = FALSE
    )))
  }
  after <- NULL
  tried <- character()
  for (nm in names) {
    after <- run_design(snp, lift[[nm]]())
    tried <- c(tried, nm)
    if (after$band %in% c("pass", "medium")) break
  }
  dplyr::bind_cols(row, tibble::tibble(
    lift = nm, lifts_tried = paste(tried, collapse = ">"),
    band_after = after$band, spec_after = after$spec_ok,
    physical = FALSE
  ))
}

rows <- parallel::mclapply(
  seq_len(nrow(snps)),
  function(i) autopsy(snps[i, c("chrom", "pos", "ref", "alt")]),
  mc.cores = min(cores, nrow(snps)), mc.preschedule = FALSE
)
res <- dplyr::bind_rows(rows)
res$rescued <- res$band == "fail" & res$band_after %in% c("pass", "medium")
utils::write.csv(res, out_csv, row.names = FALSE)
message("wrote ", out_csv)

message("\nband at defaults:")
print(table(res$band))
message("\nunique killers (first failed row or doom stage):")
killers <- ifelse(is.na(res$criterion), res$killer, res$criterion)
print(sort(table(killers), decreasing = TRUE))
message("\nrescued by one lift:")
print(table(res$lift[res$band == "fail"], res$rescued[res$band == "fail"]))
message("\nphysical gates untouched: ", sum(res$physical), " of ", nrow(res))
