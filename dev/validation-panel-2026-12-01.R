#!/usr/bin/env Rscript
# =============================================================================
#  validation-panel-2026-12-01.R
#  Digital validation panel for the 101 programme GWAS loci (sprint T3, F-T2).
#
#  One row per locus: selection, KASP primer design, in-silico PCR both alleles,
#  whole-genome off-target scan, per-locus power, and the T2 claim provenance
#  row.  Nothing here is wet-lab evidence.
#
#  Design uses the exported `assemble_kasp_assay()` on a 4 kb a4 window per
#  locus, in parallel; the claim table is written by `marker_crate()` over the
#  designed subset, so the T2 fields come from the public API.
#
#  Usage:
#    Rscript dev/validation-panel-2026-12-01.R [--loci PATH] [--out DIR]
# =============================================================================

suppressPackageStartupMessages({
  library(tidymarkers)
  library(Biostrings)
})
KASP_LIMITS <- getFromNamespace("KASP_LIMITS", "tidymarkers")
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) default else args[[i + 1L]]
}
loci_path <- arg(
  "--loci",
  "/root/development/GWASILIY/results/tables/digital-genotype/digital-loci.tsv"
)
out_dir <- arg("--out", "docs/metrics/validation-panel-2026-12-01")
cache_dir <- arg("--cache", "/root/development/.tmp-epic/validation-panel-windows")
cores <- as.integer(arg("--cores", "12"))
claims_n <- as.integer(arg("--claims-n", "0"))  # 0 = every designed locus
flank <- 2000L
alpha <- 0.05 / 101
created <- "2026-12-01T00:00:00Z"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. loci and index variants -------------------------------------------
loci <- utils::read.delim(loci_path, check.names = FALSE, colClasses = "character")
num <- function(x) suppressWarnings(as.numeric(x))
loci$bp <- as.integer(loci$bp)
loci$chr <- as.character(loci$chr)
loci$maf <- num(loci$maf)
loci$p <- num(loci$p)
loci$effect <- num(loci$effect)
loci$se <- num(loci$se)

parse_snp <- function(index_snp) {
  parts <- strsplit(index_snp, "_", fixed = TRUE)[[1L]]
  n <- length(parts)
  if (n < 4L) stop("bad index_snp: ", index_snp)
  list(
    accession = paste(parts[seq_len(n - 3L)], collapse = "_"),
    bp = as.integer(parts[[n - 2L]]),
    ref = toupper(parts[[n - 1L]]),
    alt = toupper(parts[[n]])
  )
}
snp <- lapply(loci$index_snp, parse_snp)
loci$ref <- vapply(snp, `[[`, character(1), "ref")
loci$alt <- vapply(snp, `[[`, character(1), "alt")
loci$variation <- paste0(loci$ref, ">", loci$alt)

fetch_window <- function(s) {
  key <- paste(s$accession, s$bp, flank, sep = "_")
  path <- file.path(cache_dir, paste0(key, ".fa"))
  if (!file.exists(path)) {
    start <- max(1L, s$bp - flank)
    end <- s$bp + flank
    url <- sprintf(
      paste0(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?",
        "db=nuccore&id=%s&seq_start=%d&seq_stop=%d&rettype=fasta&retmode=text"
      ),
      s$accession, start, end
    )
    txt <- readLines(url, warn = FALSE)
    if (length(txt) < 2L) stop("NCBI returned no sequence for ", key)
    writeLines(paste(txt[-1L], collapse = ""), path)
  }
  seq <- paste(readLines(path, warn = FALSE), collapse = "")
  obs <- substr(seq, s$bp - max(1L, s$bp - flank) + 1L, s$bp - max(1L, s$bp - flank) + 1L)
  if (!identical(obs, s$ref)) {
    stop("genome base at ", key, " is ", obs, ", not REF ", s$ref)
  }
  seq
}

unique_keys <- !duplicated(loci$index_snp)
unique_seq <- lapply(snp[unique_keys], fetch_window)
names(unique_seq) <- loci$index_snp[unique_keys]
loci$window <- unname(unlist(unique_seq[loci$index_snp], use.names = FALSE))
loci$window_start <- vapply(
  snp, function(s) max(1L, s$bp - flank), integer(1)
)
loci$local_bp <- loci$bp - loci$window_start + 1L

# ---- 2. design profiles ----------------------------------------------------
plant_m <- list(
  flank = 800L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 64),
  as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150,
  com_tm_range = c(55, 66),
  limits = utils::modifyList(KASP_LIMITS, list(
    gc = c(0.30, 0.70), as_tm = c(52, 64), com_tm = c(55, 66),
    amplicon = c(50, 150), max_run = 5L
  ))
)
profiles <- list(default = list(), plant_m = plant_m)

extract_assay <- function(m, locus, profile, variation) {
  out <- list(
    locus = locus, profile = profile, designed = FALSE,
    doom_stage = NA_character_, doom_reason = NA_character_
  )
  if (!inherits(m, "marker_assay")) {
    out$doom_stage <- if (inherits(m, "marker_doomed")) m$stage %||% NA_character_ else NA_character_
    out$doom_reason <- if (inherits(m, "marker_doomed")) m$reason %||% paste(class(m), collapse = "/") else paste(class(m), collapse = "/")
    return(out)
  }
  p <- marker_primers(m)
  amp <- m$amplicons
  ev <- m$evaluation
  failed <- ev[ev$status == "fail", , drop = FALSE]
  assay <- m$assay
  first_num <- function(x) {
    if (is.null(x) || !length(x)) NA_real_ else suppressWarnings(as.numeric(x[[1L]]))
  }
  out$designed <- TRUE
  out$scheme <- m$scheme %||% "snp"
  out$AS_ref <- unname(p[["AS_ref"]])
  out$AS_alt <- unname(p[["AS_alt"]])
  out$COM <- unname(p[["COM"]])
  out$AS_ref_tailed <- unname(m$tails[["AS_ref"]])
  out$AS_alt_tailed <- unname(m$tails[["AS_alt"]])
  out$amplicon_ref_bp <- if (nrow(amp)) as.integer(amp$width[amp$primer == "AS_ref"][1L]) else NA_integer_
  out$discrimination <- first_num(assay$discrimination)
  out$as_gc <- first_num(assay$as_gc)
  out$as_tm <- first_num(assay$as_tm)
  out$com_tm <- first_num(assay$com_tm)
  out$failed_checks <- if (nrow(failed)) {
    paste0(failed$criterion, " (", failed$observed, ")", collapse = "; ")
  } else {
    NA_character_
  }
  out$template_seq <- as.character(m$template$seq)
  out$template_snp_i <- m$template$snp_i
  out$variation <- variation
  out
}

design_one <- function(i, profile) {
  m <- tryCatch(
    suppressWarnings(do.call(assemble_kasp_assay, c(
      list(
        genome = DNAStringSet(stats::setNames(loci$window[[i]], loci$locus_id[[i]])),
        snp = data.frame(
          chrom = loci$locus_id[[i]], pos = loci$local_bp[[i]],
          ref = loci$ref[[i]], alt = loci$alt[[i]]
        )
      ),
      profiles[[profile]]
    ))),
    error = function(e) e
  )
  if (inherits(m, "error")) {
    return(list(
      locus = loci$locus_id[[i]], profile = profile, designed = FALSE,
      doom_stage = "error", doom_reason = conditionMessage(m)
    ))
  }
  extract_assay(m, loci$locus_id[[i]], profile, loci$variation[[i]])
}

# A forked child can block inside a C call where setTimeLimit() never fires.
# Run one batch per core and have the parent kill a child that misses the
# wall-clock budget, so a pathological locus cannot stall the whole panel.
run_batch <- function(ids, profile, timeout = 60) {
  jobs <- lapply(ids, function(i) parallel::mcparallel(design_one(i, profile), silent = TRUE))
  res <- parallel::mccollect(jobs, wait = TRUE, timeout = timeout)
  out <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    pid <- as.character(jobs[[k]]$pid)
    got <- if (is.list(res)) res[[pid]] else NULL
    if (is.null(got)) {
      tools::pskill(jobs[[k]]$pid, tools::SIGKILL)
      out[[k]] <- list(
        locus = loci$locus_id[[ids[[k]]]], profile = profile, designed = FALSE,
        doom_stage = "timeout", doom_reason = "exceeded 60 s design budget"
      )
    } else if (inherits(got, "try-error")) {
      out[[k]] <- list(
        locus = loci$locus_id[[ids[[k]]]], profile = profile, designed = FALSE,
        doom_stage = "error", doom_reason = as.character(got)
      )
    } else {
      out[[k]] <- got
    }
  }
  out
}

cli::cli_h2("Designing {nrow(loci)} loci x {length(profiles)} profiles on {cores} cores")
partial <- file.path(cache_dir, "designs-partial.rds")
designs <- if (file.exists(partial) && !"--fresh" %in% args) {
  cli::cli_alert_info("reusing {partial}")
  readRDS(partial)
} else {
  list()
}
for (profile in names(profiles)) {
  if (!is.null(designs[[profile]])) next
  cli::cli_alert_info("profile {profile}")
  idx <- seq_len(nrow(loci))
  out <- vector("list", length(idx))
  starts <- seq(1L, length(idx), by = cores)
  for (s in starts) {
    ids <- idx[s:min(s + cores - 1L, length(idx))]
    out[ids] <- run_batch(ids, profile)
    designs[[profile]] <- out
    saveRDS(designs, partial)
  }
  ok <- sum(vapply(designs[[profile]], `[[`, logical(1), "designed"))
  cli::cli_alert_success("{profile}: {ok}/{nrow(loci)} designed")
}

# ---- 3. one design per locus ----------------------------------------------
as_row <- function(x) {
  x$template_seq <- NULL
  x$template_snp_i <- NULL
  tibble::as_tibble(x)
}
default_design <- dplyr::bind_rows(lapply(designs$default, as_row))
wide_design <- dplyr::bind_rows(lapply(designs$plant_m, as_row))
best <- dplyr::bind_rows(
  default_design[default_design$designed, , drop = FALSE],
  wide_design[wide_design$designed & !wide_design$locus %in% default_design$locus[default_design$designed], , drop = FALSE]
)
best$design_tier <- ifelse(best$profile == "default", "A", "B")

# keep the full assay objects for the designed subset (PCR/claims)
designed_any <- unique(best$locus)
assay_objects <- list()
for (profile in names(designs)) {
  keep <- vapply(designs[[profile]], function(x) {
    isTRUE(x$designed) && x$locus %in% designed_any
  }, logical(1))
  assay_objects[[profile]] <- designs[[profile]][keep]
}

# ---- 4. in-silico PCR both alleles ----------------------------------------
# The AS primer can be the forward or the reverse primer in plus-strand
# coordinates, depending on the strand the assay was written on.  Try both
# roles; in_silico_pcr() reverse-complements the reverse primer itself.
pcr_one <- function(tmpl, snp_i, f_primer, r_primer, alt = NULL) {
  seq <- tmpl
  if (!is.null(alt)) substr(seq, snp_i, snp_i) <- alt
  g <- DNAStringSet(c(window = seq))
  hit <- tryCatch(
    suppressWarnings(in_silico_pcr(f_primer, r_primer, g, scheme = "snp")),
    error = function(e) NULL
  )
  if (is.null(hit) || !nrow(hit)) {
    return(c(n = 0L, width = NA_integer_, unblocked = 0L))
  }
  c(
    n = nrow(hit), width = hit$width[[1L]],
    unblocked = sum(!hit$three_prime_terminal, na.rm = TRUE)
  )
}

# orientation: AS as forward + COM reverse, or COM forward + AS reverse
pcr_pair <- function(tmpl, snp_i, as_primer, com, alt = NULL, as_forward = TRUE) {
  if (as_forward) {
    pcr_one(tmpl, snp_i, as_primer, com, alt = alt)
  } else {
    pcr_one(tmpl, snp_i, com, as_primer, alt = alt)
  }
}

pcr_both <- function(x, alt) {
  for (as_forward in c(TRUE, FALSE)) {
    ref <- pcr_pair(x$template_seq, x$template_snp_i, x$AS_ref, x$COM, as_forward = as_forward)
    if (ref[["n"]] > 0L) {
      alt_self <- pcr_pair(x$template_seq, x$template_snp_i, x$AS_alt, x$COM,
                           alt = alt, as_forward = as_forward)
      ref_cross <- pcr_pair(x$template_seq, x$template_snp_i, x$AS_alt, x$COM,
                            alt = alt, as_forward = as_forward)
      alt_cross <- pcr_pair(x$template_seq, x$template_snp_i, x$AS_ref, x$COM,
                            as_forward = as_forward)
      return(list(ref = ref, alt = alt_self, ref_cross = ref_cross, alt_cross = alt_cross))
    }
  }
  zero <- c(n = 0L, width = NA_integer_, unblocked = 0L)
  list(ref = zero, alt = zero, ref_cross = zero, alt_cross = zero)
}

pcr_row <- function(x, alt) {
  hit <- pcr_both(x, alt)
  ref <- sub(">.*$", "", x$variation)
  cmap <- c(A = "T", C = "G", G = "C", T = "A")
  terminal <- function(p) substr(p, nchar(p), nchar(p))
  as_ref_end <- terminal(x$AS_ref)
  as_alt_end <- terminal(x$AS_alt)
  allele_specific <- (as_ref_end == ref && as_alt_end == alt) ||
    (as_ref_end == unname(cmap[ref]) && as_alt_end == unname(cmap[alt]))
  tibble::tibble(
    locus = x$locus,
    pcr_ref_products = hit$ref[["n"]], pcr_ref_bp = hit$ref[["width"]],
    pcr_alt_products = hit$alt[["n"]], pcr_alt_bp = hit$alt[["width"]],
    pcr_ref_cross_products = hit$ref_cross[["unblocked"]],
    pcr_alt_cross_products = hit$alt_cross[["unblocked"]],
    pcr_allele_specific = allele_specific
  )
}

pcr_rows <- lapply(seq_along(assay_objects$default), function(i) {
  x <- assay_objects$default[[i]]
  pcr_row(x, sub("^.*>", "", x$variation))
})
pcr_rows <- c(pcr_rows, lapply(seq_along(assay_objects$plant_m), function(i) {
  x <- assay_objects$plant_m[[i]]
  if (x$locus %in% best$locus[best$profile == "default"]) return(NULL)
  pcr_row(x, sub("^.*>", "", x$variation))
}))
pcr <- dplyr::bind_rows(pcr_rows)

# ---- 5. whole-genome off-target scan (a2, per ADR decision 4) -------------
genome_scan <- tibble::tibble(
  locus = character(), primer = character(), hits = integer(),
  genome_build = character()
)
if (nrow(best)) {
  primers <- unlist(lapply(seq_len(nrow(best)), function(i) {
    stats::setNames(
      c(best$AS_ref[[i]], best$AS_alt[[i]], best$COM[[i]]),
      paste0(best$locus[[i]], "|", c("AS_ref", "AS_alt", "COM"))
    )
  }))
  idx_a2 <- tryCatch(
    marker_genome_index("soybean", "Wm82.a2.v1", strategy = "bowtie", threads = 8L),
    error = function(e) NULL
  )
  if (!is.null(idx_a2)) {
    scan <- specificity_of(primers, idx_a2)
    genome_scan <- tibble::tibble(
      locus = sub("\\|.*$", "", scan$primer),
      primer = sub("^.*\\|", "", scan$primer),
      hits = as.integer(scan$hits),
      genome_build = scan$build
    )
  }
}
genome_summary <- genome_scan |>
  dplyr::group_by(locus) |>
  dplyr::summarise(
    genome_hits_max = max(hits, na.rm = TRUE),
    genome_primers_multihit = sum(hits > 1L, na.rm = TRUE),
    .groups = "drop"
  )

# ---- 6. per-locus power ----------------------------------------------------
power_at <- function(maf, delta, n) {
  p1 <- max(1e-6, min(1 - 1e-6, maf))
  p2 <- p1 + delta
  if (p2 >= 1) p2 <- p1 - delta
  stats::power.prop.test(
    n = n, p1 = p1, p2 = p2, sig.level = alpha,
    alternative = "two.sided"
  )$power
}

power <- lapply(seq_len(nrow(loci)), function(i) {
  maf <- loci$maf[[i]]
  tibble::tibble(
    locus = loci$locus_id[[i]],
    maf = maf,
    power_alpha_bonf = alpha,
    power_n96_d015 = power_at(maf, 0.15, 96),
    power_n96_d020 = power_at(maf, 0.20, 96),
    power_n288_d015 = power_at(maf, 0.15, 288),
    power_n288_d020 = power_at(maf, 0.20, 288)
  )
}) |> dplyr::bind_rows()

# ---- 7. selection and tier ------------------------------------------------
# 3 Mb spacing and one lead per LD-independent variant.  r2 is not measured
# here (no genotypes shipped with the table), so duplicate index SNPs are the
# only known r2 = 1 pairs and are treated as one variant.
sel <- loci[, c("locus_id", "trait", "index_snp", "chr", "bp", "maf", "p", "effect")]
names(sel)[names(sel) == "locus_id"] <- "locus"
sel <- sel[order(sel$p, sel$maf, decreasing = c(FALSE, TRUE)), ]
sel$duplicate_of <- NA_character_
sel$distance_to_accepted_bp <- NA_integer_
sel$accepted <- FALSE
sel$selection_tier <- "C"
seen <- list()
for (i in seq_len(nrow(sel))) {
  key <- sel$index_snp[[i]]
  if (key %in% names(seen)) {
    sel$duplicate_of[[i]] <- seen[[key]]
    sel$selection_tier[[i]] <- "dup"
    next
  }
  same_chr <- which(sel$accepted & sel$chr == sel$chr[[i]])
  dist <- if (length(same_chr)) min(abs(sel$bp[same_chr] - sel$bp[[i]])) else Inf
  sel$distance_to_accepted_bp[[i]] <- if (is.finite(dist)) as.integer(dist) else NA_integer_
  if (dist < 3e6) {
    sel$selection_tier[[i]] <- "spacing"
    next
  }
  seen[[key]] <- sel$locus[[i]]
  sel$accepted[[i]] <- TRUE
  sel$selection_tier[[i]] <- if (sel$maf[[i]] >= 0.10) "A" else "C-maf"
}
sel <- sel[match(loci$locus_id, sel$locus), ]

panel <- loci[, c("locus_id", "trait", "index_snp", "chr", "bp", "maf", "p", "effect", "nearest_gene")]
names(panel)[names(panel) == "locus_id"] <- "locus"
panel <- dplyr::left_join(panel, sel[, c("locus", "selection_tier", "duplicate_of", "distance_to_accepted_bp")], by = "locus")
panel <- dplyr::left_join(panel, best[, c(
  "locus", "design_tier", "profile", "AS_ref", "AS_alt", "COM",
  "AS_ref_tailed", "AS_alt_tailed", "amplicon_ref_bp", "discrimination",
  "as_gc", "as_tm", "com_tm", "failed_checks", "doom_stage"
)], by = "locus")
panel <- dplyr::left_join(panel, pcr, by = "locus")
panel <- dplyr::left_join(panel, power[, c(
  "locus", "power_alpha_bonf", "power_n96_d015", "power_n96_d020",
  "power_n288_d015", "power_n288_d020"
)], by = "locus")
panel <- dplyr::left_join(panel, genome_summary, by = "locus")
panel$design_verdict <- ifelse(
  panel$design_tier %in% c("A", "B"), "designed",
  ifelse(panel$locus %in% wide_design$locus[!wide_design$designed] &
           panel$locus %in% default_design$locus[!default_design$designed],
         "not designable", "not designed")
)
doom <- dplyr::bind_rows(default_design, wide_design)
doom <- doom[!doom$designed, ]
doom <- doom[!duplicated(doom$locus), ]
panel$doom_reason <- NA_character_
panel$doom_stage <- NA_character_
miss <- is.na(panel$design_tier)
panel$doom_reason[miss] <- doom$doom_reason[match(panel$locus[miss], doom$locus)]
panel$doom_stage[miss] <- doom$doom_stage[match(panel$locus[miss], doom$locus)]
# a locus must also satisfy selection (independent, >=3 Mb, MAF >= .10) for A
panel$tier <- ifelse(
  !is.na(panel$design_tier) & panel$design_tier == "A" & panel$selection_tier == "A", "A",
  ifelse(!is.na(panel$design_tier) & panel$design_tier == "B", "B", "C")
)

# ---- 8. claims provenance (T2 fields, through the public crate output) ----
# marker_crate() only emits a claim row for a target it can design itself, and
# its solver runs the package-default profile.  A whole-panel crate spent
# >40 min before its first artefact, so run one single-locus crate per locus,
# in parallel.  Loci whose assay needed the plant_m profile have no crate row;
# they keep the valid lead-row shape and are marked as such.
claims_one <- function(i) {
  row <- loci[i, ]
  g2 <- DNAStringSet(stats::setNames(row$window, row$locus_id))
  gwas2 <- tibble::tibble(
    locus = row$locus_id, chrom = row$locus_id, pos = row$bp,
    ref = row$ref, alt = row$alt,
    population = "GWASILIY digital genotypes (all sets)",
    genome_build = "Wm82.a4.v1",
    gwas_run = "GWASILIY digital-genotype 2026-12-01",
    p = row$p, beta = row$effect, se = row$se, maf = row$maf
  )
  doss2 <- tibble::tibble(
    locus = row$locus_id,
    gene = if (is.na(row$nearest_gene) | !nzchar(row$nearest_gene)) "unannotated" else row$nearest_gene,
    source = "GWASILIY digital-loci.tsv", source_version = "2026-12-01",
    retrieved_at = "2026-12-01", confidence = 0.9
  )
  var2 <- gwas2[, c("locus", "chrom", "pos", "ref", "alt", "maf")]
  coord2 <- data.frame(chrom = row$locus_id, offset = row$window_start, source_chrom = row$chr)
  idx2 <- genome_index(g2, strategy = "memory", build = "Wm82.a4.v1")
  dir2 <- file.path(cache_dir, "crate-claims", gsub("[^A-Za-z0-9]+", "_", row$locus_id))
  unlink(dir2, recursive = TRUE)
  out <- marker_crate(
    gwas = gwas2, dossier = doss2, genome = g2, variants = var2,
    coordinates = coord2, chemistries = "snp", index = idx2,
    dir = dir2, created = created, specificity_scope = "locus_windows"
  )
  pm <- utils::read.csv(file.path(out, "artefact", "patent-markers.csv"),
                        check.names = FALSE, stringsAsFactors = FALSE)
  pm$panel_locus <- row$locus_id
  pm
}

claims_api <- tibble::tibble()
if (nrow(best)) {
  api_idx <- match(best$locus, loci$locus_id)
  if (claims_n > 0L) api_idx <- utils::head(api_idx, claims_n)
  rows <- vector("list", length(api_idx))
  for (s in seq(1L, length(api_idx), by = cores)) {
    ids <- api_idx[s:min(s + cores - 1L, length(api_idx))]
    jobs <- lapply(ids, function(i) parallel::mcparallel(claims_one(i), silent = TRUE))
    res <- parallel::mccollect(jobs, wait = TRUE, timeout = 180)
    for (k in seq_along(jobs)) {
      pid <- as.character(jobs[[k]]$pid)
      got <- if (is.list(res)) res[[pid]] else NULL
      if (is.null(got)) {
        tools::pskill(jobs[[k]]$pid, tools::SIGKILL)
        cli::cli_alert_danger("crate timeout: {loci$locus_id[[ids[[k]]]]}")
      } else if (inherits(got, "try-error")) {
        cli::cli_alert_danger("crate failed: {loci$locus_id[[ids[[k]]]]}")
      } else {
        rows[[s + k - 1L]] <- got
      }
    }
  }
  claims_api <- dplyr::bind_rows(rows)
}

claims <- tibble::tibble(
  locus = loci$locus_id,
  requested_target = loci$locus_id,
  target = loci$locus_id,
  target_source = "lead",
  linked_to = NA_character_,
  linked_from = NA_character_,
  linkage_r2 = NA_real_,
  linkage_source = NA_character_,
  distance_bp = NA_integer_,
  search_ring_bp = NA_integer_,
  linked_reason = NA_character_,
  status = ifelse(loci$locus_id %in% best$locus, "designed", "not designed"),
  provenance_source = ifelse(loci$locus_id %in% claims_api$panel_locus, "marker_crate", "lead-row default")
)
if (nrow(claims_api)) {
  take <- match(claims$locus, claims_api$panel_locus)
  has <- !is.na(take)
  for (nm in c("target_source", "linked_from", "linkage_r2", "distance_bp",
               "search_ring_bp", "linked_reason", "claim")) {
    if (nm %in% names(claims_api)) claims[[nm]][has] <- claims_api[[nm]][take[has]]
  }
}

# ---- 9. write tables -------------------------------------------------------
write.csv(panel, file.path(out_dir, "loci.csv"), row.names = FALSE)
write.csv(claims, file.path(out_dir, "claims.csv"), row.names = FALSE)
write.csv(genome_scan, file.path(out_dir, "specificity-a2.csv"), row.names = FALSE)
write.csv(power, file.path(out_dir, "power.csv"), row.names = FALSE)
summary_json <- list(
  created = created,
  loci = nrow(loci),
  unique_index_snps = length(unique(loci$index_snp)),
  designed_default = sum(default_design$designed, na.rm = TRUE),
  designed_plant_m = sum(wide_design$designed, na.rm = TRUE),
  designed_any = nrow(best),
  pcr_both_alleles_ok = sum(panel$pcr_ref_products == 1L & panel$pcr_alt_products == 1L, na.rm = TRUE),
  pcr_specific = sum(
    panel$pcr_ref_products == 1L & panel$pcr_alt_products == 1L &
      panel$pcr_allele_specific,
    na.rm = TRUE
  ),
  pcr_cross_product_flagged = sum(
    panel$pcr_ref_cross_products > 0L | panel$pcr_alt_cross_products > 0L,
    na.rm = TRUE
  ),
  genome_scan_loci = length(unique(genome_scan$locus)),
  genome_scan_max_hits = if (nrow(genome_scan)) max(genome_scan$hits, na.rm = TRUE) else NA_integer_,
  genome_multihit_primers = if (nrow(genome_scan)) sum(genome_scan$hits > 1L, na.rm = TRUE) else NA_integer_,
  claims_api_rows = nrow(claims_api),
  tier_counts = as.list(table(panel$tier)),
  tier_missing = sum(is.na(panel$tier)),
  selection_counts = as.list(table(panel$selection_tier)),
  selection_missing = sum(is.na(panel$selection_tier))
)
writeLines(
  jsonlite::toJSON(summary_json, auto_unbox = TRUE, pretty = TRUE, na = "null"),
  file.path(out_dir, "summary.json")
)
cat("\npanel written to", out_dir, "\n")
print(summary_json)
