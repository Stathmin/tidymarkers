#!/usr/bin/env Rscript
# =============================================================================
#  ath-examples.R  --  Arabidopsis worked examples over 20 genes (cache-only)
# =============================================================================
#  Loads the 20 cached TAIR10 gene records and their +/- 2000 bp 1001 Genomes
#  variation windows, derives clean per-gene variant tables and design target
#  candidates, and writes compact result tables under the ignored dev/out path.
#  The server is offline: every loader checks its cache file before calling an
#  Ensembl getter and fails clearly if a file is missing; nothing downloads.
#
#  Run:  Rscript dev/ath-examples.R
#        ATH_EXAMPLES_LIBRARY_ONLY=1 Rscript -e 'source("dev/ath-examples.R")'
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) {
    dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
  } else {
    normalizePath(getwd())
  }
})
setwd(root)
if (!"tidymarkers" %in% loadedNamespaces()) {
  suppressMessages(pkgload::load_all(root, quiet = TRUE))
}

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
}

ATH_OUT <- file.path("dev", "out", "ath-examples")
ATH_GENOME_FILE <- "Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz"
ATH_GENES <- c(
  AT1G13440 = "GAPC2", AT1G50010 = "TUA2", AT3G10390 = "FLD",
  AT3G18780 = "ACT2", AT4G00650 = "FRI", AT4G05320 = "UBQ10",
  AT5G10140 = "FLC", AT5G60390 = "EF-Tu", AT1G69120 = "AP1",
  AT4G18960 = "AG", AT2G17950 = "WUS", AT1G65480 = "FT",
  AT4G20370 = "TSF", AT2G45660 = "SOC1", AT2G18790 = "PHYB",
  AT1G04400 = "CRY2", AT1G22770 = "GI", AT4G08150 = "KNAT1",
  AT1G01040 = "DCL1", AT5G15800 = "SEP1"
)
ATH_GENE_IDS <- names(ATH_GENES)
ATH_REGIONS <- tibble::tribble(
  ~label, ~chrom, ~start, ~end,
  "chr4_230k_300k", "Chr4", 230000L, 300000L,
  "chr5_3150k_3220k", "Chr5", 3150000L, 3220000L,
  "chr4_1500k_1560k", "Chr4", 1500000L, 1560000L,
  "chr4_1250k_1290k", "Chr4", 1250000L, 1290000L
)

ath_require_cache <- function(path, what) {
  if (!file.exists(path)) {
    stop(
      "missing cached ", what, ": ", path,
      " (no network download in cache-only examples)",
      call. = FALSE
    )
  }
  invisible(path)
}

ath_gene_file <- function(gene_id, cache = marker_cache_dir()) {
  file.path(cache, paste0("arabidopsis_thaliana_", gene_id, ".json"))
}

ath_var_file <- function(chrom, start, end, cache = marker_cache_dir()) {
  region <- paste0(sub("^Chr", "", chrom), ":", as.integer(start), "-", as.integer(end))
  file.path(cache, paste0("arabidopsis_thaliana_var_", region, ".json"))
}

ath_load_gene <- function(gene_id, cache = marker_cache_dir()) {
  if (!gene_id %in% ATH_GENE_IDS) {
    stop("unknown example gene id: ", gene_id, call. = FALSE)
  }
  path <- ath_gene_file(gene_id, cache)
  ath_require_cache(path, paste0("gene record ", gene_id))
  g <- ensembl_gene(gene_id, cache = cache)
  g$name <- unname(ATH_GENES[[gene_id]])
  g$window_start <- as.integer(g$start - 2000L)
  g$window_end <- as.integer(g$end + 2000L)
  g$variant_file <- ath_var_file(g$chrom, g$window_start, g$window_end, cache)
  g
}

ath_load_genes <- function(ids = ATH_GENE_IDS, cache = marker_cache_dir()) {
  dplyr::bind_rows(lapply(ids, ath_load_gene, cache = cache))
}

ath_variant_class <- function(ref, alt) {
  r <- gsub("-", "", toupper(as.character(ref)), fixed = TRUE)
  a <- gsub("-", "", toupper(as.character(alt)), fixed = TRUE)
  if (nchar(r) == 1L && nchar(a) == 1L) {
    return("snp")
  }
  if (nchar(r) == nchar(a)) {
    return(if (nchar(r) > 1L) "mnp" else "complex")
  }
  if (nchar(a) > nchar(r)) "insertion" else "deletion"
}

ath_clean_variants <- function(raw) {
  if (is.null(raw) || !nrow(raw)) {
    return(tibble::tibble(
      id = character(), chrom = character(), pos = integer(),
      ref = character(), alt = character(), alt2 = character(),
      n_alt = integer(), variant_class = character(), consequence = character()
    ))
  }
  alleles <- raw$ref_genome
  pick <- function(i) {
    vapply(alleles, function(x) {
      if (length(x) >= i && !is.na(x[[i]])) as.character(x[[i]]) else NA_character_
    }, character(1))
  }
  ref <- pick(1L)
  alt <- pick(2L)
  alt2 <- pick(3L)
  tibble::tibble(
    id = as.character(raw$id),
    chrom = as.character(raw$chrom),
    pos = as.integer(raw$pos),
    ref = ref,
    alt = alt,
    alt2 = alt2,
    n_alt = lengths(alleles),
    variant_class = mapply(ath_variant_class, ref, alt, USE.NAMES = FALSE),
    consequence = as.character(raw$consequence)
  )
}

ath_gene_variants <- function(gene_id, cache = marker_cache_dir()) {
  g <- ath_load_gene(gene_id, cache)
  ath_require_cache(g$variant_file, paste0("variant window for ", gene_id))
  raw <- ensembl_variants(g$chrom, g$window_start, g$window_end, cache = cache)
  v <- ath_clean_variants(raw)
  v$gene_id <- gene_id
  v$gene_name <- g$name
  v
}

ath_region_variants <- function(region, cache = marker_cache_dir()) {
  path <- ath_var_file(region$chrom, region$start, region$end, cache)
  ath_require_cache(path, paste0("region window ", region$label))
  ath_clean_variants(ensembl_variants(region$chrom, region$start, region$end, cache = cache))
}

ath_design_targets <- function(v, max_snps = 3L) {
  if (is.null(v) || !nrow(v)) {
    return(tibble::tibble(
      gene_id = character(), variant_id = character(), chrom = character(),
      pos = integer(), ref = character(), alt = character(), alt2 = character(),
      target_kind = character(), label = character(), consequence = character()
    ))
  }
  v <- v[!is.na(v$ref) & !is.na(v$alt) &
    grepl("^[ACGT]+$", v$ref) & grepl("^[ACGT]+$", v$alt), , drop = FALSE]
  snps <- v[v$variant_class == "snp", , drop = FALSE]
  multiallelic <- snps[!is.na(snps$alt2) & grepl("^[ACGT]$", snps$alt2), , drop = FALSE]
  indel <- v[v$variant_class %in% c("insertion", "deletion"), , drop = FALSE]
  pick <- function(d, n) d[utils::head(order(d$consequence != "missense_variant", d$pos), n), , drop = FALSE]
  out <- list(
    pick(multiallelic, 1L),
    pick(indel, 1L),
    pick(snps, max_snps)
  ) |> purrr::list_rbind()
  out <- out[!duplicated(out$id), , drop = FALSE]
  if (!nrow(out)) {
    return(out)
  }
  tibble::tibble(
    gene_id = out$gene_id,
    variant_id = out$id,
    chrom = out$chrom,
    pos = out$pos,
    ref = out$ref,
    alt = out$alt,
    alt2 = out$alt2,
    target_kind = ifelse(
      out$variant_class %in% c("snp", "mnp"), "substitution", "indel"
    ),
    label = paste0(out$gene_id, ":", out$pos, " ", out$ref, ">", out$alt),
    consequence = out$consequence
  )
}

ath_collect_targets <- function(ids = ATH_GENE_IDS, cache = marker_cache_dir()) {
  purrr::map(ids, function(id) {
    ath_design_targets(ath_gene_variants(id, cache))
  }) |> purrr::list_rbind()
}

ath_targets_syntax <- function(target, schemes = "kasp") {
  marker_plan(ath_genome()) +
    marker_targets(
      chrom = target$chrom, pos = as.integer(target$pos),
      ref = target$ref, alt = target$alt,
      alt2 = target$alt2, kind = target$target_kind
    ) +
    marker_tech(schemes = schemes)
}

ath_alleles_for <- function(target) {
  alt <- target$alt
  tibble::tibble(
    allele = c("ref", "alt"),
    chrom = target$chrom,
    pos = as.integer(target$pos),
    ref = c(target$ref, target$ref),
    alt = c(target$ref, alt)
  )
}

ath_system_call <- function(target, schemes = "kasp", traps = NULL,
                            policy = "reject", flank = 150L) {
  design_system(
    ath_alleles_for(target),
    chemistries = schemes,
    context = marker_plan(ath_genome()),
    traps = traps,
    policy = policy,
    task = "codominant",
    flank = flank,
    progress = FALSE
  )
}

ath_c1_haplotypes <- function(gene_id, target, cache = marker_cache_dir()) {
  v <- ath_gene_variants(gene_id, cache)
  nearby <- v[v$variant_class == "snp" & v$pos != target$pos &
    abs(v$pos - target$pos) <= 250L & grepl("^[ACGT]$", v$alt), , drop = FALSE]
  nearby <- nearby[order(abs(nearby$pos - target$pos), nearby$pos), , drop = FALSE]
  nearby <- nearby[!duplicated(nearby$pos), , drop = FALSE]
  nearby <- utils::head(nearby, 4L)
  alts <- unique(stats::na.omit(c(target$alt, target$alt2)))
  alts <- alts[grepl("^[ACGT]$", alts)]
  if (length(alts) < 2L) {
    stop("target ", target$label, " has fewer than two single-base ALTs", call. = FALSE)
  }
  hap <- function(name, target_alt, extra) {
    rows <- list(tibble::tibble(
      haplotype = name, freq = NA_real_, chrom = target$chrom,
      pos = as.integer(target$pos), ref = target$ref, alt = target_alt
    ))
    if (!is.null(extra) && nrow(extra)) {
      rows[[2L]] <- tibble::tibble(
        haplotype = name, freq = NA_real_, chrom = target$chrom,
        pos = as.integer(extra$pos), ref = extra$ref, alt = extra$alt
      )
    }
    dplyr::bind_rows(rows)
  }
  take <- function(i) if (nrow(nearby) >= i) nearby[i, , drop = FALSE] else NULL
  haps <- list(
    hap("H_REF", target$ref, NULL),
    hap("H_ALT1", alts[[1L]], take(1L)),
    hap("H_ALT2", alts[[2L]], take(2L)),
    hap("H_ALT3", alts[[1L]], dplyr::bind_rows(take(3L), take(4L)))
  )
  out <- dplyr::bind_rows(haps)
  attr(out, "note") <- "constructed phasing from real cached alleles; frequencies unmeasured (NA)"
  out
}

ath_c1_run <- function(gene_id = "AT1G13440", cache = marker_cache_dir(),
                       out = ATH_OUT) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  targets <- ath_collect_targets(gene_id, cache = cache)
  target <- targets[!is.na(targets$alt2) & targets$target_kind == "substitution", , drop = FALSE]
  if (!nrow(target)) stop("no cached multiallelic target for ", gene_id, call. = FALSE)
  target <- target[1L, , drop = FALSE]
  haps <- ath_c1_haplotypes(gene_id, target, cache)
  snp <- tibble::tibble(
    chrom = target$chrom, pos = as.integer(target$pos),
    ref = target$ref, alt = target$alt
  )
  hv <- haplotype_variants(haps, snp)
  groups <- haplotype_groups(haps, snp, window = 50L)
  t0 <- proc.time()[["elapsed"]]
  plan <- marker_plan(ath_genome()) +
    marker_targets(
      chrom = target$chrom, pos = as.integer(target$pos),
      ref = target$ref, alt = target$alt, alt2 = target$alt2, kind = "substitution"
    ) +
    marker_context(haplotypes = haps) +
    marker_tech(schemes = "kasp")
  solved <- tryCatch(marker_solve(plan, flank = 150L, progress = FALSE), error = function(e) e)
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  failed <- inherits(solved, "error")
  mk <- if (failed) NULL else solved$report$marker[[1L]]
  ok <- !failed && isTRUE(solved$report$ok[[1L]])
  verdict <- if (failed) {
    "error"
  } else if (!is.null(mk) && !is.null(mk$verdict)) {
    as.character(mk$verdict)
  } else if (ok) "pass" else "fail"
  cause <- if (failed) {
    conditionMessage(solved)
  } else {
    att <- solved$attempts
    hit <- which(!att$ok)
    if (length(hit)) as.character(att$cause[hit[[1L]]]) else NA_character_
  }
  row <- tibble::tibble(
    scenario = "C1", gene_id = gene_id, target = target$label,
    call = "marker_solve(plan with marker_context(haplotypes), alt2)",
    chemistry = "kasp",
    verdict = verdict, ok = ok, cause = cause,
    haplotypes = length(unique(haps$haplotype)), haplotype_rows = nrow(haps),
    groups = nrow(groups), alt_haplotypes = length(hv$alt),
    linked_positions = if (is.null(hv$linked)) 0L else length(unique(hv$linked$linked)),
    frequency = "unmeasured (NA; constructed phasing from real cached alleles)",
    runtime_s = dt
  )
  utils::write.csv(row, file.path(out, "c1_multiallelic.csv"), row.names = FALSE)
  utils::write.csv(haps, file.path(out, "c1_haplotypes.csv"), row.names = FALSE)
  cat("C1:", row$gene_id, row$target, "verdict", row$verdict, "cause", row$cause,
    "haps", row$haplotypes, "groups", row$groups, "linked", row$linked_positions,
    "runtime", dt, "s\n",
    sep = ""
  )
  invisible(list(row = row, haps = haps, hv = hv, groups = groups, solved = solved))
}

ath_raw_variants <- function(chrom, start, end, cache = marker_cache_dir()) {
  path <- ath_var_file(chrom, start, end, cache)
  ath_require_cache(path, paste0("variant window for ", chrom, ":", start, "-", end))
  raw <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  if (!length(raw)) {
    return(tibble::tibble(
      id = character(), chrom = character(), start = integer(),
      end = integer(), alleles = list(), consequence = character()
    ))
  }
  dplyr::bind_rows(lapply(raw, function(x) {
    ch <- if (is.null(x$seq_region_name)) sub("^Chr", "", chrom) else as.character(x$seq_region_name)
    if (!startsWith(ch, "Chr")) ch <- paste0("Chr", ch)
    tibble::tibble(
      id = as.character(x$id),
      chrom = ch,
      start = as.integer(x$start),
      end = as.integer(x$end),
      alleles = list(unname(unlist(x$alleles))),
      consequence = if (is.null(x$consequence_type)) NA_character_ else as.character(x$consequence_type)
    )
  }))
}

ath_anchor_indel_one <- function(chrom, start, end, alleles, genome = ath_genome()) {
  al <- toupper(as.character(unlist(alleles)))
  if (length(al) < 2L) stop("gap variant needs two alleles", call. = FALSE)
  ref_a <- al[[1L]]
  alt_a <- al[[2L]]
  if (identical(ref_a, "-")) {
    pos <- as.integer(start) - 1L
    anchor <- as.character(genome_seq(genome, chrom, pos, pos))
    ref <- anchor
    alt <- paste0(anchor, alt_a)
    cls <- "insertion"
  } else if (identical(alt_a, "-")) {
    pos <- as.integer(start) - 1L
    anchor <- as.character(genome_seq(genome, chrom, pos, pos))
    deleted <- as.character(genome_seq(genome, chrom, as.integer(start), as.integer(end)))
    ref <- paste0(anchor, deleted)
    alt <- anchor
    cls <- "deletion"
  } else {
    stop("record is not a gap allele indel", call. = FALSE)
  }
  obs <- as.character(genome_seq(genome, chrom, pos, pos + nchar(ref) - 1L))
  if (!identical(toupper(obs), toupper(ref))) {
    stop("anchored REF does not match TAIR10 at ", chrom, ":", pos, call. = FALSE)
  }
  list(pos = pos, ref = ref, alt = alt, variant_class = cls)
}

ath_c3_candidates <- function(ids = ATH_GENE_IDS, cache = marker_cache_dir(),
                              genome = ath_genome()) {
  rows <- list()
  for (id in ids) {
    g <- ath_load_gene(id, cache)
    raw <- ath_raw_variants(g$chrom, g$window_start, g$window_end, cache)
    if (!nrow(raw)) next
    gap <- vapply(raw$alleles, function(a) any(c("-") %in% toupper(a)), logical(1))
    raw <- raw[gap, , drop = FALSE]
    if (!nrow(raw)) next
    raw$short <- vapply(raw$alleles, function(a) {
      x <- toupper(setdiff(as.character(a), "-"))
      length(x) == 1L && nchar(x) <= 6L
    }, logical(1))
    raw$coding <- grepl("frameshift|inframe|missense|stop|coding|splice", raw$consequence)
    raw <- raw[raw$short & raw$coding, , drop = FALSE]
    if (!nrow(raw)) next
    for (i in seq_len(nrow(raw))) {
      converted <- tryCatch(
        ath_anchor_indel_one(g$chrom, raw$start[[i]], raw$end[[i]], raw$alleles[[i]], genome),
        error = function(e) NULL
      )
      if (is.null(converted)) next
      rows[[length(rows) + 1L]] <- tibble::tibble(
        gene_id = id, gene_name = g$name, variant_id = raw$id[[i]],
        chrom = g$chrom, pos = converted$pos, ref = converted$ref,
        alt = converted$alt, variant_class = converted$variant_class,
        source_start = raw$start[[i]], source_end = raw$end[[i]],
        consequence = raw$consequence[[i]]
      )
    }
  }
  out <- if (length(rows)) {
    dplyr::bind_rows(rows)
  } else {
    tibble::tibble(
      gene_id = character(), gene_name = character(), variant_id = character(),
      chrom = character(), pos = integer(), ref = character(), alt = character(),
      variant_class = character(), source_start = integer(),
      source_end = integer(), consequence = character()
    )
  }
  out
}

ath_c3_run <- function(cache = marker_cache_dir(), out = ATH_OUT) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  genome <- ath_genome()
  cand <- ath_c3_candidates(cache = cache, genome = genome)
  picks <- dplyr::bind_rows(
    cand[cand$variant_class == "insertion", , drop = FALSE][1L, , drop = FALSE],
    cand[cand$variant_class == "deletion", , drop = FALSE][1L, , drop = FALSE]
  )
  picks <- picks[!is.na(picks$gene_id), , drop = FALSE]
  rows <- lapply(seq_len(nrow(picks)), function(i) {
    t <- picks[i, , drop = FALSE]
    target <- tibble::tibble(
      gene_id = t$gene_id, variant_id = t$variant_id, chrom = t$chrom,
      pos = t$pos, ref = t$ref, alt = t$alt, alt2 = NA_character_,
      target_kind = "indel", label = paste0(t$gene_id, ":", t$pos, " ", t$ref, ">", t$alt),
      consequence = t$consequence
    )
    plan <- ath_targets_syntax(target, schemes = c("kasp", "indel_size"))
    t0 <- proc.time()[["elapsed"]]
    solved <- tryCatch(marker_solve(plan, flank = 150L, progress = FALSE),
      error = function(e) e
    )
    dt <- round(proc.time()[["elapsed"]] - t0, 1)
    failed <- inherits(solved, "error")
    ok <- !failed && isTRUE(solved$report$ok[[1L]])
    verdict <- if (failed) "error" else if (ok) "pass" else "fail"
    cause <- if (failed) {
      conditionMessage(solved)
    } else if (ok) {
      NA_character_
    } else {
      att <- solved$attempts
      hit <- which(!att$ok)
      if (length(hit)) as.character(att$cause[hit[[1L]]]) else NA_character_
    }
    scheme <- if (failed) NA_character_ else as.character(solved$report$scheme[[1L]])
    tibble::tibble(
      scenario = "C3", gene_id = t$gene_id, variant_id = t$variant_id,
      target = target$label, chrom = t$chrom, pos = t$pos, ref = t$ref,
      alt = t$alt, variant_class = t$variant_class,
      consequence = t$consequence,
      call = "marker_solve(plan + marker_targets(...kind=indel) + marker_tech(c('kasp','indel_size')))",
      chemistry = scheme, verdict = verdict, ok = ok, cause = cause,
      runtime_s = dt
    )
  })
  res <- if (length(rows)) dplyr::bind_rows(rows) else tibble::tibble()
  utils::write.csv(res, file.path(out, "c3_indels.csv"), row.names = FALSE)
  utils::write.csv(cand, file.path(out, "c3_candidate_indels.csv"), row.names = FALSE)
  for (i in seq_len(nrow(res))) {
    cat("C3:", res$gene_id[[i]], res$target[[i]], res$chemistry[[i]],
      "verdict", res$verdict[[i]], "cause", res$cause[[i]],
      "runtime", res$runtime_s[[i]], "s\n",
      sep = ""
    )
  }
  invisible(res)
}

ath_c4_dense_gene <- function(cache = marker_cache_dir()) {
  ids <- ATH_GENE_IDS
  counts <- vapply(ids, function(id) {
    v <- ath_gene_variants(id, cache)
    sum(v$variant_class == "snp", na.rm = TRUE)
  }, integer(1))
  ids[[which.max(counts)]]
}

ath_c4_context <- function(gene_id, target, cache = marker_cache_dir()) {
  v <- ath_gene_variants(gene_id, cache)
  snps <- v[v$variant_class == "snp" & grepl("^[ACGT]$", v$ref) &
    grepl("^[ACGT]$", v$alt), , drop = FALSE]
  full <- tibble::tibble(
    chrom = snps$chrom, pos = snps$pos, ref = snps$ref, alt = snps$alt,
    pop_freq = NA_real_, consequence = snps$consequence
  )
  near <- snps[snps$pos != target$pos & abs(snps$pos - target$pos) <= 120L, , drop = FALSE]
  near <- near[order(abs(near$pos - target$pos), near$pos), , drop = FALSE]
  near <- near[!duplicated(near$pos), , drop = FALSE]
  near <- utils::head(near, 2L)
  far <- snps[abs(snps$pos - target$pos) > 200L & abs(snps$pos - target$pos) <= 400L, , drop = FALSE]
  far <- far[order(abs(far$pos - target$pos), far$pos), , drop = FALSE]
  far <- far[!duplicated(far$pos), , drop = FALSE]
  far <- utils::head(far, 1L)
  linked <- dplyr::bind_rows(near, far)
  hap <- function(name, target_alt, extra) {
    out <- tibble::tibble(
      haplotype = name, freq = NA_real_, chrom = target$chrom,
      pos = as.integer(target$pos), ref = target$ref, alt = target_alt
    )
    if (nrow(extra)) {
      out <- dplyr::bind_rows(out, tibble::tibble(
        haplotype = name, freq = NA_real_, chrom = extra$chrom,
        pos = as.integer(extra$pos), ref = extra$ref, alt = extra$alt
      ))
    }
    out
  }
  haps <- dplyr::bind_rows(
    hap("H_REF", target$ref, linked[0L, , drop = FALSE]),
    hap("H_ALT1", target$alt, linked),
    hap("H_ALT2", target$alt, linked)
  )
  attr(haps, "note") <- "constructed phasing from real cached alleles; frequencies unmeasured (NA)"
  depth <- NULL
  depth_note <- "unavailable (NA; cache has no depth track)"
  avoid_src <- near[1L, , drop = FALSE]
  avoid <- tibble::tibble(
    template = paste0("cached_variant_", avoid_src$pos),
    chrom = avoid_src$chrom, pos = avoid_src$pos,
    ref = avoid_src$ref, alt = avoid_src$alt
  )
  list(
    variants = full, haplotypes = haps, depth = depth,
    depth_note = depth_note, avoid = avoid,
    snps = snps, linked_picked = linked
  )
}

ath_c4_run <- function(cache = marker_cache_dir(), out = ATH_OUT) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  gene_id <- ath_c4_dense_gene(cache)
  v <- ath_gene_variants(gene_id, cache)
  cand <- v[v$variant_class == "snp" & v$consequence %in% c("missense_variant", "synonymous_variant") &
    grepl("^[ACGT]$", v$ref) & grepl("^[ACGT]$", v$alt), , drop = FALSE]
  if (!nrow(cand)) {
    cand <- v[v$variant_class == "snp" & grepl("^[ACGT]$", v$ref) &
      grepl("^[ACGT]$", v$alt), , drop = FALSE]
  }
  target <- cand[1L, , drop = FALSE]
  ctx <- ath_c4_context(gene_id, target, cache)
  target_row <- tibble::tibble(
    gene_id = gene_id, variant_id = target$id, chrom = target$chrom,
    pos = as.integer(target$pos), ref = target$ref, alt = target$alt,
    alt2 = NA_character_, target_kind = "substitution",
    label = paste0(gene_id, ":", target$pos, " ", target$ref, ">", target$alt),
    consequence = target$consequence
  )
  plan <- marker_plan(ath_genome()) +
    marker_targets(
      chrom = target_row$chrom, pos = as.integer(target_row$pos),
      ref = target_row$ref, alt = target_row$alt, kind = "substitution"
    ) +
    marker_context(
      haplotypes = ctx$haplotypes, avoid = ctx$avoid
    ) +
    marker_tech(schemes = "kasp")
  t0 <- proc.time()[["elapsed"]]
  solved <- tryCatch(marker_solve(plan, flank = 150L, progress = FALSE), error = function(e) e)
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  failed <- inherits(solved, "error")
  ok <- !failed && isTRUE(solved$report$ok[[1L]])
  mk <- if (failed) NULL else solved$report$marker[[1L]]
  verdict <- if (failed) "error" else if (ok) "pass" else "fail"
  cause <- if (failed) {
    conditionMessage(solved)
  } else if (ok) {
    NA_character_
  } else {
    att <- solved$attempts
    hit <- which(!att$ok)
    if (length(hit)) as.character(att$cause[hit[[1L]]]) else NA_character_
  }
  linked_skipped <- if (!is.null(mk) && !is.null(mk$selection)) {
    as.integer(mk$selection$linked_skipped %||% 0L)
  } else if (!is.null(mk) && !is.null(mk$marker)) {
    NA_integer_
  } else {
    NA_integer_
  }
  if (!is.null(mk) && !is.null(mk$selection$linked)) {
    baked <- nrow(mk$selection$linked)
  } else {
    baked <- NA_integer_
  }
  full <- ctx$variants
  linked_positions <- sort(unique(ctx$linked_picked$pos))
  utils::write.csv(full, file.path(out, "c4_variants.csv"), row.names = FALSE)
  row <- tibble::tibble(
    scenario = "C4", gene_id = gene_id, target = target_row$label,
    call = "marker_solve(plan + marker_context(haplotypes, avoid) + marker_tech('kasp')); full real variant table built (c4_variants.csv)",
    chemistry = "kasp", verdict = verdict, ok = ok, cause = cause,
    window_snps = nrow(full), pop_freq = "unmeasured (NA; cache has no frequencies)",
    haplotypes = length(unique(ctx$haplotypes$haplotype)),
    linked_positions = paste(linked_positions, collapse = ";"),
    linked_baked = baked, linked_skipped = linked_skipped,
    depth_rows = 0L,
    depth_note = ctx$depth_note,
    runtime_s = dt
  )
  utils::write.csv(row, file.path(out, "c4_dense_linked.csv"), row.names = FALSE)
  utils::write.csv(ctx$haplotypes, file.path(out, "c4_haplotypes.csv"), row.names = FALSE)
  cat("C4:", row$gene_id, row$target, "verdict", row$verdict, "cause", row$cause,
    "snps", row$window_snps, "linked", row$linked_positions,
    "baked", row$linked_baked, "skipped", row$linked_skipped,
    "runtime", dt, "s
",
    sep = ""
  )
  invisible(list(row = row, solved = solved, context = ctx))
}

ATH_C2_SEED_POS <- c(act2_6476210 = 6476210L, act2_6476510 = 6476510L)

ath_c2_seeds <- function(genome) {
  vapply(ATH_C2_SEED_POS, function(p) {
    as.character(genome_seq(genome, "Chr3", as.integer(p), as.integer(p) + 17L))
  }, character(1))
}

ath_c2_variant_target <- function(gene_id, pos, ref, alt, cache = marker_cache_dir(),
                                  genome = NULL) {
  v <- ath_gene_variants(gene_id, cache)
  hit <- v[v$chrom == "Chr3" & v$pos == as.integer(pos) &
    v$ref == ref & v$alt == alt, , drop = FALSE]
  if (nrow(hit) < 1L) {
    stop(
      "missing cached target ", gene_id, ":", pos, " ", ref, ">", alt,
      call. = FALSE
    )
  }
  if (!is.null(genome)) {
    obs <- toupper(as.character(genome_seq(genome, "Chr3", as.integer(pos), as.integer(pos))))
    if (!identical(obs, toupper(ref))) {
      stop(
        "cached REF does not match TAIR10 at ", gene_id, ":", pos,
        " (genome ", obs, ", cached ", ref, ")",
        call. = FALSE
      )
    }
  }
  tibble::tibble(
    gene_id = gene_id,
    variant_id = hit$id[[1L]],
    chrom = "Chr3",
    pos = as.integer(pos),
    ref = ref,
    alt = alt,
    alt2 = NA_character_,
    target_kind = "substitution",
    label = paste0(gene_id, ":", pos, " ", ref, ">", alt),
    consequence = hit$consequence[[1L]]
  )
}

ath_c2_target <- function(cache = marker_cache_dir(), genome = NULL) {
  ath_c2_variant_target("AT3G18780", 6476218L, "C", "T", cache = cache, genome = genome)
}

ath_c2_sibling <- function(cache = marker_cache_dir(), genome = NULL) {
  ath_c2_variant_target("AT3G18780", 6476691L, "A", "G", cache = cache, genome = genome)
}

ath_c2_target_table <- function(targets) {
  if (is.data.frame(targets)) {
    targets <- list(targets)
  }
  dplyr::bind_rows(lapply(targets, function(t) {
    tibble::tibble(
      label = as.character(t$label[[1L]]),
      chrom = as.character(t$chrom[[1L]]),
      pos = as.integer(t$pos[[1L]]),
      ref = as.character(t$ref[[1L]]),
      alt = as.character(t$alt[[1L]])
    )
  }))
}

ath_c2_seed_hits <- function(genome, seeds = NULL,
                             self = tibble::tibble(
                               chrom = "Chr3", start = 6472710L, end = 6479204L
                             )) {
  if (is.null(seeds)) seeds <- ath_c2_seeds(genome)
  rows <- list()
  for (nm in names(seeds)) {
    seed <- toupper(as.character(seeds[[nm]]))
    rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(seed)))
    for (chrom in genome_chroms(genome)) {
      len <- genome_length(genome, chrom)
      subject <- Biostrings::DNAString(as.character(genome_seq(genome, chrom, 1L, len)))
      for (st in c("+", "-")) {
        pat <- if (identical(st, "+")) seed else rc
        m <- Biostrings::matchPattern(Biostrings::DNAString(pat), subject, fixed = TRUE)
        pos <- as.integer(IRanges::start(m))
        if (!length(pos)) next
        keep <- !(chrom == self$chrom & pos <= self$end & (pos + nchar(seed) - 1L) >= self$start)
        pos <- pos[keep]
        if (!length(pos)) next
        rows[[length(rows) + 1L]] <- tibble::tibble(
          seed_id = nm, seed = seed, chrom = chrom, pos = pos, strand = st
        )
      }
    }
  }
  if (!length(rows)) {
    return(tibble::tibble(
      seed_id = character(), seed = character(), chrom = character(),
      pos = integer(), strand = character()
    ))
  }
  out <- dplyr::bind_rows(rows)
  out[order(out$chrom, out$pos, out$seed_id, out$strand), , drop = FALSE]
}

ath_c2_traps <- function(genome, hits, flank = 100L) {
  if (!nrow(hits)) {
    stop("C2 found no cross-locus seed hit in TAIR10", call. = FALSE)
  }
  raw <- tibble::tibble(
    seed_id = hits$seed_id,
    seed = hits$seed,
    chrom = hits$chrom,
    seed_pos = as.integer(hits$pos),
    seed_strand = hits$strand
  )
  lens <- vapply(raw$chrom, function(ch) genome_length(genome, ch), integer(1))
  raw$start <- pmax(1L, raw$seed_pos - as.integer(flank))
  raw$end <- pmin(lens, raw$start + 2L * as.integer(flank))
  raw$key <- paste(raw$chrom, raw$start, raw$end, sep = ":")
  keys <- unique(raw$key)
  out <- lapply(seq_along(keys), function(i) {
    r <- raw[raw$key == keys[[i]], , drop = FALSE]
    tibble::tibble(
      homolog_id = paste0("H", i),
      chrom = r$chrom[[1L]],
      start = r$start[[1L]],
      end = r$end[[1L]],
      strand = "+",
      source = "TAIR10 exact 18-mer seed",
      build = "TAIR10",
      seed_id = paste(unique(r$seed_id), collapse = ";"),
      seed = paste(unique(r$seed), collapse = ";"),
      seed_pos = r$seed_pos[[1L]],
      seed_strand = r$seed_strand[[1L]],
      sequence = as.character(genome_seq(genome, r$chrom[[1L]], r$start[[1L]], r$end[[1L]]))
    )
  })
  out <- dplyr::bind_rows(out)
  method <- paste0(
    "TAIR10 exact 18-mer seed scan (Biostrings::matchPattern fixed=TRUE); ",
    "windows [seed_pos-100, seed_pos+100] (201 bp)"
  )
  attr(out, "method") <- method
  attr(out, "target") <- list(chrom = "Chr3", start = 6472710L, end = 6479204L)
  out
}

ath_c2_policy_plan <- function(genome, target, traps, policy,
                               max_mismatch = 1L) {
  marker_plan(genome) +
    marker_targets(data = ath_c2_target_table(target)) +
    marker_tech(schemes = "kasp") +
    marker_traps(traps, max_mismatch = max_mismatch) +
    marker_trap_policy(policy)
}

ath_c2_scoped_plan <- function(genome, targets, trap_sets, policy,
                               max_mismatch = 1L) {
  marker_plan(genome) +
    marker_targets(data = ath_c2_target_table(targets)) +
    marker_tech(schemes = "kasp") +
    marker_traps(trap_sets, max_mismatch = max_mismatch) +
    marker_trap_policy(policy)
}

ath_c2_report_row <- function(solved, i, target_label, policy, call, runtime_s) {
  ok <- isTRUE(solved$report$ok[[i]])
  m <- solved$report$marker[[i]]
  verdict <- if (!is.null(m) && !is.null(m$verdict)) {
    as.character(m$verdict)
  } else if (ok) {
    "pass"
  } else {
    "fail"
  }
  cause <- if (ok && !identical(verdict, "unknown")) {
    NA_character_
  } else {
    att <- solved$attempts[solved$attempts$label == solved$report$label[[i]], , drop = FALSE]
    hit <- which(!att$ok)
    if (length(hit)) {
      as.character(att$cause[hit[[1L]]])
    } else if (!is.null(m$trap_note)) {
      as.character(m$trap_note)
    } else {
      NA_character_
    }
  }
  tibble::tibble(
    scenario = "C2",
    target = target_label,
    policy = policy,
    call = call,
    ok = ok,
    verdict = verdict,
    cause = cause,
    trap_scope = as.character(solved$report$trap_scope[[i]]),
    trap_n = as.integer(solved$report$trap_n[[i]]),
    trap_hits_n = as.integer(solved$report$trap_hits_n[[i]]),
    trap_note = if (!is.null(m$trap_note)) as.character(m$trap_note) else NA_character_,
    runtime_s = runtime_s
  )
}

ath_c2_design_system_rows <- function(target, traps, policy, genome, flank = 150L) {
  t0 <- proc.time()[["elapsed"]]
  sys <- design_system(
    ath_alleles_for(target),
    chemistries = "kasp",
    context = marker_plan(genome),
    traps = traps,
    policy = policy,
    task = "codominant",
    flank = flank,
    cores = 1L,
    progress = FALSE
  )
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  s <- sys$system
  dplyr::bind_rows(lapply(seq_len(nrow(s)), function(i) {
    key <- paste(s$allele[[i]], s$scheme[[i]], sep = "|")
    m <- sys$markers[[key]]
    m_verdict <- if (is.null(m)) {
      NA_character_
    } else if (!is.null(m$verdict)) {
      as.character(m$verdict)
    } else {
      "pass"
    }
    hits <- if (is.null(m)) {
      NA_integer_
    } else if (!is.null(m$trap_hits)) {
      as.integer(nrow(m$trap_hits))
    } else {
      0L
    }
    tibble::tibble(
      scenario = "C2",
      target = target$label,
      policy = policy,
      allele = as.character(s$allele[[i]]),
      role = as.character(s$role[[i]]),
      scheme = as.character(s$scheme[[i]]),
      ok = isTRUE(s$ok[[i]]),
      verdict = as.character(s$verdict[[i]]),
      marker_verdict = m_verdict,
      cause = as.character(s$cause[[i]]),
      discrimination = suppressWarnings(as.numeric(s$discrimination[[i]])),
      trap_scope = if (!is.null(m$trap_scope)) as.character(m$trap_scope) else NA_character_,
      trap_n = if (!is.null(m$trap_n)) as.integer(m$trap_n) else NA_integer_,
      trap_hits_n = hits,
      trap_note = if (!is.null(m$trap_note)) as.character(m$trap_note) else NA_character_,
      runtime_s = dt
    )
  }))
}

ath_c2_scoped_rows <- function(genome, targets, trap_sets, policy, cache,
                               plan_case, flank = 150L) {
  plan <- ath_c2_scoped_plan(genome, targets, trap_sets, policy)
  t0 <- proc.time()[["elapsed"]]
  solved <- marker_solve(plan, flank = flank, progress = FALSE, cache = cache)
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  dplyr::bind_rows(lapply(seq_len(nrow(solved$report)), function(i) {
    row <- ath_c2_report_row(
      solved, i, solved$report$label[[i]], policy,
      "marker_solve(marker_traps(target-scoped) + marker_trap_policy)", dt
    )
    row$plan_case <- plan_case
    row
  }))
}

ath_c2_run <- function(cache = marker_cache_dir(), out = ATH_OUT,
                       genome = ath_genome(),
                       design_system_policies = c("reject", "penalise", "report"),
                       run_scoped = TRUE) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ath_require_cache(file.path(cache, ATH_GENOME_FILE), "TAIR10 genome")
  target <- ath_c2_target(cache = cache, genome = genome)
  hits <- ath_c2_seed_hits(genome)
  traps <- ath_c2_traps(genome, hits)
  target_tbl <- ath_c2_target_table(target)
  cache_env <- new.env(parent = emptyenv())

  base_plan <- marker_plan(genome) +
    marker_targets(data = target_tbl) +
    marker_tech(schemes = "kasp")
  t0 <- proc.time()[["elapsed"]]
  base <- marker_solve(base_plan, flank = 150L, progress = FALSE, cache = cache_env)
  dt_base <- round(proc.time()[["elapsed"]] - t0, 1)
  base_marker <- base$report$marker[[1L]]
  if (is.null(base_marker)) {
    stop("C2 baseline design of ", target$label, " returned no marker", call. = FALSE)
  }
  policy_rows <- lapply(c("reject", "penalise", "report"), function(policy) {
    plan <- ath_c2_policy_plan(genome, target, traps, policy)
    t0 <- proc.time()[["elapsed"]]
    solved <- marker_solve(plan, flank = 150L, progress = FALSE, cache = cache_env)
    dt <- round(proc.time()[["elapsed"]] - t0, 1)
    row <- ath_c2_report_row(
      solved, 1L, target$label, policy,
      "marker_solve(marker_traps + marker_trap_policy)", dt
    )
    row$baseline_marker_verdict <- if (is.null(base_marker$verdict)) {
      "pass"
    } else {
      as.character(base_marker$verdict)
    }
    row$baseline_runtime_s <- dt_base
    row
  })
  policies <- dplyr::bind_rows(policy_rows)
  report_solved <- marker_solve(
    ath_c2_policy_plan(genome, target, traps, "report"),
    flank = 150L, progress = FALSE, cache = cache_env
  )
  report_marker <- report_solved$report$marker[[1L]]
  trap_hits <- report_marker$trap_hits
  if (is.null(trap_hits)) {
    trap_hits <- tibble::tibble(
      primer = character(), homolog_id = character(), chrom = character(),
      start = integer(), end = integer(), strand = character(),
      mismatches = integer(), class = character(), cause = character(),
      bind = logical(), gap_position = integer(), n_ins = integer(),
      n_del = integer(), amplicon_delta_bp = integer()
    )
  }

  system_rows <- if (length(design_system_policies)) {
    dplyr::bind_rows(lapply(design_system_policies, function(policy) {
      ath_c2_design_system_rows(target, traps, policy, genome)
    }))
  } else {
    tibble::tibble(
      scenario = character(), target = character(), policy = character(),
      allele = character(), role = character(), scheme = character(),
      ok = logical(), verdict = character(), marker_verdict = character(),
      cause = character(), discrimination = numeric(), trap_scope = character(),
      trap_n = integer(), trap_hits_n = integer(), trap_note = character(),
      runtime_s = numeric()
    )
  }

  scoped <- if (isTRUE(run_scoped)) {
    sibling <- ath_c2_sibling(cache = cache, genome = genome)
    targets <- list(target, sibling)
    own_sets <- list(traps, traps[0L, , drop = FALSE])
    names(own_sets) <- c(target$label, sibling$label)
    only_lead <- list(traps)
    names(only_lead) <- target$label
    dplyr::bind_rows(
      ath_c2_scoped_rows(
        genome, targets, own_sets, "reject", cache_env,
        "own_set_vs_empty_set"
      ),
      ath_c2_scoped_rows(
        genome, targets, only_lead, "reject", cache_env,
        "own_set_vs_no_set"
      )
    )
  } else {
    tibble::tibble()
  }

  utils::write.csv(hits, file.path(out, "c2_seed_hits.csv"), row.names = FALSE)
  utils::write.csv(traps, file.path(out, "c2_traps.csv"), row.names = FALSE)
  utils::write.csv(trap_hits, file.path(out, "c2_trap_hits.csv"), row.names = FALSE)
  utils::write.csv(policies, file.path(out, "c2_policies.csv"), row.names = FALSE)
  utils::write.csv(system_rows, file.path(out, "c2_design_system.csv"), row.names = FALSE)
  utils::write.csv(scoped, file.path(out, "c2_target_scoped.csv"), row.names = FALSE)
  cat(
    "C2:", target$label, "trap loci", nrow(traps),
    "hits@1mm", nrow(trap_hits), "policies",
    paste(policies$policy, policies$verdict, policies$cause, sep = "=", collapse = " | "),
    "system rows", nrow(system_rows), "scoped rows", nrow(scoped),
    "base", dt_base, "s\n",
    sep = ""
  )
  invisible(list(
    target = target, hits = hits, traps = traps, trap_hits = trap_hits,
    policies = policies, design_system = system_rows, scoped = scoped,
    baseline = base
  ))
}

ath_c5_region <- function(label = "chr4_230k_300k") {
  hit <- ATH_REGIONS[ATH_REGIONS$label == label, , drop = FALSE]
  if (nrow(hit) != 1L) {
    stop("unknown C5 region label: ", label, call. = FALSE)
  }
  hit
}

ath_c5_eligible <- function(v) {
  v[!is.na(v$ref) & !is.na(v$alt) &
    grepl("^[ACGT]+$", v$ref) & grepl("^[ACGT]+$", v$alt) &
    v$ref != v$alt, , drop = FALSE]
}

ath_c5_context <- function(v) {
  tibble::tibble(
    chrom = as.character(v$chrom),
    pos = as.integer(v$pos),
    ref = as.character(v$ref),
    alt = as.character(v$alt)
  )
}

ath_c5_pick <- function(v, n = 2L) {
  e <- ath_c5_eligible(v)
  cand <- e[e$variant_class == "snp" & grepl("missense_variant", e$consequence), , drop = FALSE]
  if (!nrow(cand)) {
    cand <- e[e$variant_class == "snp", , drop = FALSE]
  }
  if (!nrow(cand)) {
    cand <- e
  }
  if (!nrow(cand)) {
    stop("no eligible cached variant in the region window", call. = FALSE)
  }
  cand <- cand[order(cand$pos, cand$ref, cand$alt), , drop = FALSE]
  cand <- cand[!duplicated(cand$pos), , drop = FALSE]
  idx <- unique(round(seq(1L, nrow(cand), length.out = min(as.integer(n), nrow(cand)))))
  cand[idx, , drop = FALSE]
}

ath_c5_haplotypes <- function(v, target) {
  e <- ath_c5_eligible(v)
  snps <- e[e$variant_class == "snp" & e$pos != target$pos &
    grepl("^[ACGT]$", e$ref) & grepl("^[ACGT]$", e$alt), , drop = FALSE]
  if (!nrow(snps)) {
    return(NULL)
  }
  near <- snps[abs(snps$pos - target$pos) <= 120L, , drop = FALSE]
  near <- near[order(abs(near$pos - target$pos), near$pos), , drop = FALSE]
  near <- near[!duplicated(near$pos), , drop = FALSE]
  near <- utils::head(near, 2L)
  far <- snps[abs(snps$pos - target$pos) > 200L &
    abs(snps$pos - target$pos) <= 400L, , drop = FALSE]
  far <- far[order(abs(far$pos - target$pos), far$pos), , drop = FALSE]
  far <- far[!duplicated(far$pos), , drop = FALSE]
  far <- utils::head(far, 1L)
  linked <- dplyr::bind_rows(near, far)
  if (!nrow(linked)) {
    return(NULL)
  }
  hap <- function(name, target_alt, extra) {
    out <- tibble::tibble(
      haplotype = name, freq = NA_real_, chrom = target$chrom,
      pos = as.integer(target$pos), ref = target$ref, alt = target_alt
    )
    if (nrow(extra)) {
      out <- dplyr::bind_rows(out, tibble::tibble(
        haplotype = name, freq = NA_real_, chrom = extra$chrom,
        pos = as.integer(extra$pos), ref = extra$ref, alt = extra$alt
      ))
    }
    out
  }
  out <- dplyr::bind_rows(
    hap("H_REF", target$ref, linked[0L, , drop = FALSE]),
    hap("H_ALT1", target$alt, linked),
    hap("H_ALT2", target$alt, linked)
  )
  attr(out, "note") <- "constructed phasing from real cached alleles; frequencies unmeasured (NA)"
  attr(out, "linked_positions") <- as.integer(linked$pos)
  out
}

ath_c5_run <- function(cache = marker_cache_dir(), out = ATH_OUT,
                       genome = ath_genome()) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ath_require_cache(file.path(cache, ATH_GENOME_FILE), "TAIR10 genome")
  reg4 <- ath_c5_region("chr4_230k_300k")
  reg5 <- ath_c5_region("chr5_3150k_3220k")
  v4 <- ath_region_variants(reg4, cache)
  v5 <- ath_region_variants(reg5, cache)
  ctx4 <- ath_c5_context(ath_c5_eligible(v4))
  ctx5 <- ath_c5_context(ath_c5_eligible(v5))

  enum_plan <- function(region, ctx) {
    marker_plan(genome, region = as.data.frame(region[, c("chrom", "start", "end")])) +
      marker_context(variants = ctx)
  }
  tg4 <- region_targets(enum_plan(reg4, ctx4))
  tg5 <- region_targets(enum_plan(reg5, ctx5))

  pick4 <- ath_c5_pick(v4, n = 2L)
  pick5 <- ath_c5_pick(v5, n = 2L)
  pick4$region_label <- reg4$label
  pick5$region_label <- reg5$label
  selected <- dplyr::bind_rows(pick4, pick5)
  v_all <- dplyr::bind_rows(v4, v5)
  ctx_all <- dplyr::bind_rows(ctx4, ctx5)
  depth_note <- "unavailable (NA; cache has no depth track; no synthetic depth fixture)"

  haps <- ath_c5_haplotypes(v5, pick5[1L, , drop = FALSE])
  target_tbl <- tibble::tibble(
    label = paste0(selected$chrom, ":", selected$pos, " ", selected$ref, ">", selected$alt),
    chrom = as.character(selected$chrom),
    pos = as.integer(selected$pos),
    ref = as.character(selected$ref),
    alt = as.character(selected$alt)
  )
  plan <- marker_plan(genome) +
    marker_targets(data = target_tbl) +
    marker_context(variants = ctx_all, haplotypes = haps) +
    marker_tech(schemes = "kasp")
  t0 <- proc.time()[["elapsed"]]
  solved <- marker_solve(plan, flank = 150L, progress = FALSE)
  dt_solve <- round(proc.time()[["elapsed"]] - t0, 1)

  designs <- dplyr::bind_rows(lapply(seq_len(nrow(solved$report)), function(i) {
    ok <- isTRUE(solved$report$ok[[i]])
    m <- solved$report$marker[[i]]
    verdict <- if (!is.null(m) && !is.null(m$verdict)) {
      as.character(m$verdict)
    } else if (ok) {
      "pass"
    } else {
      "fail"
    }
    cause <- if (ok) {
      NA_character_
    } else {
      att <- solved$attempts[solved$attempts$label == solved$report$label[[i]], , drop = FALSE]
      hit <- which(!att$ok)
      if (length(hit)) as.character(att$cause[hit[[1L]]]) else NA_character_
    }
    linked <- if (!is.null(m) && !is.null(m$selection$linked)) m$selection$linked else NULL
    phase_target <- as.integer(pick5$pos[[1L]])
    is_phase_target <- identical(as.integer(solved$report$pos[[i]]), phase_target)
    linked_positions <- if (is_phase_target && !is.null(haps)) {
      attr(haps, "linked_positions") %||% integer()
    } else {
      integer()
    }
    tibble::tibble(
      scenario = "C5",
      region = selected$region_label[match(solved$report$chrom[[i]], selected$chrom)][1L],
      target = as.character(solved$report$label[[i]]),
      chrom = as.character(solved$report$chrom[[i]]),
      pos = as.integer(solved$report$pos[[i]]),
      ref = as.character(solved$report$ref[[i]]),
      alt = as.character(solved$report$alt[[i]]),
      scheme = as.character(solved$report$scheme[[i]]),
      ok = ok,
      verdict = verdict,
      cause = cause,
      tried = as.character(solved$report$tried[[i]]),
      linked_positions = if (!length(linked_positions)) {
        NA_character_
      } else {
        paste(linked_positions, collapse = ";")
      },
      linked_offsets = if (is.null(linked) || !nrow(linked)) {
        NA_character_
      } else {
        paste(as.integer(linked$offset), collapse = ";")
      },
      linked_baked = if (is.null(linked)) NA_integer_ else as.integer(nrow(linked)),
      linked_skipped = if (!is.null(m) && !is.null(m$selection$linked_skipped)) {
        as.integer(m$selection$linked_skipped)
      } else {
        NA_integer_
      },
      runtime_s = dt_solve
    )
  }))

  signals <- if (is.null(solved$signals)) {
    tibble::tibble()
  } else {
    solved$signals
  }

  target_sys <- pick5[1L, , drop = FALSE]
  allele_target <- tibble::tibble(
    label = paste0(reg5$label, ":", target_sys$pos, " ", target_sys$ref, ">", target_sys$alt),
    chrom = as.character(target_sys$chrom), pos = as.integer(target_sys$pos),
    ref = as.character(target_sys$ref), alt = as.character(target_sys$alt)
  )
  ctx_sys <- marker_plan(genome) + marker_context(variants = ctx5)
  t0 <- proc.time()[["elapsed"]]
  sys <- design_system(
    ath_alleles_for(allele_target),
    chemistries = "kasp",
    context = ctx_sys,
    task = "codominant",
    flank = 150L,
    cores = 1L,
    progress = FALSE
  )
  dt_sys <- round(proc.time()[["elapsed"]] - t0, 1)
  sys_rows <- dplyr::bind_rows(lapply(seq_len(nrow(sys$system)), function(i) {
    key <- paste(sys$system$allele[[i]], sys$system$scheme[[i]], sep = "|")
    m <- sys$markers[[key]]
    m_verdict <- if (is.null(m)) {
      NA_character_
    } else if (!is.null(m$verdict)) {
      as.character(m$verdict)
    } else {
      "pass"
    }
    tibble::tibble(
      scenario = "C5",
      region = reg5$label,
      allele = as.character(sys$system$allele[[i]]),
      role = as.character(sys$system$role[[i]]),
      scheme = as.character(sys$system$scheme[[i]]),
      ok = isTRUE(sys$system$ok[[i]]),
      verdict = as.character(sys$system$verdict[[i]]),
      marker_verdict = m_verdict,
      cause = as.character(sys$system$cause[[i]]),
      discrimination = suppressWarnings(as.numeric(sys$system$discrimination[[i]])),
      runtime_s = dt_sys
    )
  }))
  region_results <- if (is.null(sys$region_results) || !nrow(sys$region_results)) {
    tibble::tibble(
      label = character(), chrom = character(), pos = integer(),
      ref = character(), alt = character(), scheme = character(),
      ok = logical(), tried = character(), cause = character()
    )
  } else {
    rr <- sys$region_results
    dplyr::bind_rows(lapply(seq_len(nrow(rr)), function(i) {
      at <- sys$attempts[
        sys$attempts$label == rr$label[[i]] & sys$attempts$scheme == rr$scheme[[i]], ,
        drop = FALSE
      ]
      tibble::tibble(
        label = as.character(rr$label[[i]]),
        chrom = as.character(rr$chrom[[i]]),
        pos = as.integer(rr$pos[[i]]),
        ref = as.character(rr$ref[[i]]),
        alt = as.character(rr$alt[[i]]),
        scheme = as.character(rr$scheme[[i]]),
        ok = isTRUE(rr$ok[[i]]),
        tried = as.character(rr$tried[[i]]),
        cause = if (nrow(at) && !is.na(at$cause[[1L]])) {
          as.character(at$cause[[1L]])
        } else {
          NA_character_
        }
      )
    }))
  }

  summary <- tibble::tibble(
    region = c(reg4$label, reg5$label),
    chrom = c(reg4$chrom, reg5$chrom),
    start = c(reg4$start, reg5$start),
    end = c(reg4$end, reg5$end),
    cached_rows = c(nrow(v4), nrow(v5)),
    eligible_acgt_rows = c(nrow(ctx4), nrow(ctx5)),
    targets_found = c(nrow(tg4), nrow(tg5)),
    selected_design_targets = c(nrow(pick4), nrow(pick5)),
    selected_positions = c(
      paste(pick4$pos, collapse = ";"),
      paste(pick5$pos, collapse = ";")
    ),
    selected_labels = c(
      paste(paste0(pick4$chrom, ":", pick4$pos, " ", pick4$ref, ">", pick4$alt), collapse = " | "),
      paste(paste0(pick5$chrom, ":", pick5$pos, " ", pick5$ref, ">", pick5$alt), collapse = " | ")
    ),
    depth_note = depth_note,
    marker_solve_runtime_s = dt_solve,
    design_system_runtime_s = c(NA_real_, dt_sys)
  )

  utils::write.csv(designs, file.path(out, "c5_region_designs.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(out, "c5_region_summary.csv"), row.names = FALSE)
  if (nrow(signals)) {
    utils::write.csv(signals, file.path(out, "c5_signals.csv"), row.names = FALSE)
  }
  utils::write.csv(sys_rows, file.path(out, "c5_design_system.csv"), row.names = FALSE)
  utils::write.csv(region_results, file.path(out, "c5_region_results.csv"), row.names = FALSE)
  cat(
    "C5: chr4 targets", nrow(tg4), "chr5 targets", nrow(tg5),
    "selected", nrow(designs), "solved", sum(designs$ok),
    "solve", dt_solve, "s design_system", dt_sys, "s",
    "region_results", nrow(region_results), "signals", nrow(signals), "\n",
    sep = ""
  )
  invisible(list(
    summary = summary, designs = designs, signals = signals,
    system = sys_rows, region_results = region_results, solved = solved,
    design_system = sys
  ))
}

ATH_C6_GENES <- c(AT5G10140 = "FLC", AT1G01040 = "DCL1", AT4G00650 = "FRI")

ath_c6_target <- function(gene_id, cache = marker_cache_dir(), genome = NULL) {
  if (!gene_id %in% names(ATH_C6_GENES)) {
    stop("unknown C6 gene id: ", gene_id, call. = FALSE)
  }
  v <- ath_gene_variants(gene_id, cache)
  cand <- v[v$variant_class == "snp" & grepl("^[ACGT]$", v$ref) &
    grepl("^[ACGT]$", v$alt) & grepl("missense_variant", v$consequence), , drop = FALSE]
  if (!nrow(cand)) {
    cand <- v[
      v$variant_class == "snp" & grepl("^[ACGT]$", v$ref) &
        grepl("^[ACGT]$", v$alt) & grepl("coding|missense|synonymous", v$consequence), ,
      drop = FALSE
    ]
  }
  if (!nrow(cand)) {
    stop("no cached coding SNP target for ", gene_id, call. = FALSE)
  }
  cand <- cand[order(cand$pos, cand$ref, cand$alt), , drop = FALSE]
  cand <- cand[!duplicated(cand$pos), , drop = FALSE]
  hit <- cand[1L, , drop = FALSE]
  if (!is.null(genome)) {
    obs <- toupper(as.character(genome_seq(genome, hit$chrom, hit$pos, hit$pos)))
    if (!identical(obs, toupper(hit$ref))) {
      stop(
        "cached coding REF does not match TAIR10 at ", gene_id, ":", hit$pos,
        " (genome ", obs, ", cached ", hit$ref, ")",
        call. = FALSE
      )
    }
  }
  tibble::tibble(
    gene_id = gene_id,
    gene_name = unname(ATH_C6_GENES[[gene_id]]),
    variant_id = hit$id[[1L]],
    chrom = as.character(hit$chrom[[1L]]),
    pos = as.integer(hit$pos[[1L]]),
    ref = as.character(hit$ref[[1L]]),
    alt = as.character(hit$alt[[1L]]),
    alt2 = NA_character_,
    target_kind = "substitution",
    variant_class = as.character(hit$variant_class[[1L]]),
    label = paste0(gene_id, ":", hit$pos[[1L]], " ", hit$ref[[1L]], ">", hit$alt[[1L]]),
    consequence = as.character(hit$consequence[[1L]])
  )
}

ath_eval_fail_cause <- function(marker) {
  ev <- marker$evaluation
  if (is.null(ev) || !is.data.frame(ev) || !nrow(ev)) {
    return(NA_character_)
  }
  fail <- if ("status" %in% names(ev)) {
    which(as.character(ev$status) == "fail")
  } else {
    which(!is.na(ev$pass) & !as.logical(ev$pass))
  }
  if (!length(fail)) {
    return(NA_character_)
  }
  paste(vapply(fail, function(i) {
    obs <- ev$observed[[i]]
    obs_txt <- if (is.null(obs) || is.na(obs)) {
      "NA"
    } else {
      format(signif(as.numeric(obs), 4), trim = TRUE, scientific = FALSE)
    }
    paste0(
      as.character(ev$criterion[[i]]), " = ", obs_txt, " vs ",
      as.character(ev$limit[[i]])
    )
  }, character(1)), collapse = "; ")
}

ath_c6_system_rows <- function(target, sys, runtime_s) {
  s <- sys$system
  dplyr::bind_rows(lapply(seq_len(nrow(s)), function(i) {
    key <- paste(s$allele[[i]], s$scheme[[i]], sep = "|")
    m <- sys$markers[[key]]
    m_verdict <- if (is.null(m)) {
      NA_character_
    } else if (!is.null(m$verdict)) {
      as.character(m$verdict)
    } else {
      "pass"
    }
    verdict <- as.character(s$verdict[[i]])
    cause <- as.character(s$cause[[i]])
    if (is.na(cause) && identical(verdict, "fail") && !is.null(m)) {
      eval_cause <- ath_eval_fail_cause(m)
      if (!is.na(eval_cause)) cause <- paste0("evaluation fail: ", eval_cause)
    }
    tibble::tibble(
      scenario = "C6",
      gene_id = target$gene_id,
      gene_name = target$gene_name,
      target = target$label,
      allele = as.character(s$allele[[i]]),
      role = as.character(s$role[[i]]),
      chrom = as.character(s$chrom[[i]]),
      pos = as.integer(s$pos[[i]]),
      ref = as.character(s$ref[[i]]),
      alt = as.character(s$alt[[i]]),
      scheme = as.character(s$scheme[[i]]),
      ok = isTRUE(s$ok[[i]]),
      verdict = verdict,
      marker_verdict = m_verdict,
      discrimination = suppressWarnings(as.numeric(s$discrimination[[i]])),
      cause = cause,
      runtime_s = runtime_s
    )
  }))
}

ath_c6_matrix_rows <- function(target, sys, runtime_s) {
  rows <- list()
  for (sc in names(sys$allele_matrix)) {
    blocks <- sys$allele_matrix[[sc]]
    for (mk in names(blocks)) {
      b <- blocks[[mk]]
      if (is.null(b) || !length(b) || !is.matrix(b)) next
      rn <- rownames(b) %||% as.character(seq_len(nrow(b)))
      cn <- colnames(b) %||% as.character(seq_len(ncol(b)))
      for (i in seq_len(nrow(b))) {
        for (j in seq_len(ncol(b))) {
          rows[[length(rows) + 1L]] <- tibble::tibble(
            scenario = "C6",
            gene_id = target$gene_id,
            gene_name = target$gene_name,
            target = target$label,
            scheme = as.character(sc),
            marker = as.character(mk),
            allele = as.character(rn[[i]]),
            arm = as.character(cn[[j]]),
            value = as.character(b[i, j]),
            runtime_s = runtime_s
          )
        }
      }
    }
  }
  if (!length(rows)) {
    return(tibble::tibble(
      scenario = character(), gene_id = character(), gene_name = character(),
      target = character(), scheme = character(), marker = character(),
      allele = character(), arm = character(), value = character(),
      runtime_s = numeric()
    ))
  }
  dplyr::bind_rows(rows)
}

ath_c6_arm_rows <- function(target, sys, runtime_s) {
  arms <- sys$arms
  if (is.null(arms) || !nrow(arms)) {
    return(tibble::tibble(
      scenario = character(), gene_id = character(), gene_name = character(),
      target = character(), primer = character(), role = character(),
      allele = character(), scheme = character(), tm = numeric(), gc = numeric(),
      strand = character(), runtime_s = numeric()
    ))
  }
  tibble::tibble(
    scenario = "C6",
    gene_id = target$gene_id,
    gene_name = target$gene_name,
    target = target$label,
    primer = as.character(arms$primer),
    role = as.character(arms$role),
    allele = as.character(arms$allele),
    scheme = as.character(arms$scheme),
    tm = as.numeric(arms$tm),
    gc = as.numeric(arms$gc),
    strand = as.character(arms$strand),
    runtime_s = runtime_s
  )
}

ath_c6_note_rows <- function(target, sys, runtime_s) {
  schemes <- names(sys$matrix_notes)
  if (!length(schemes)) {
    return(tibble::tibble(
      scenario = character(), gene_id = character(), gene_name = character(),
      target = character(), scheme = character(), note = character(),
      ref_arm = character(), com = character(), shared_com = logical(),
      runtime_s = numeric()
    ))
  }
  tibble::tibble(
    scenario = "C6",
    gene_id = target$gene_id,
    gene_name = target$gene_name,
    target = target$label,
    scheme = as.character(schemes),
    note = as.character(unname(sys$matrix_notes[schemes])),
    ref_arm = as.character(unname(sys$ref_arm[schemes])),
    com = as.character(unname(sys$com[schemes])),
    shared_com = as.logical(unname(sys$shared_com[schemes])),
    runtime_s = runtime_s
  )
}

ath_c6_gene <- function(target, genome, chemistries, flank = 150L) {
  t0 <- proc.time()[["elapsed"]]
  sys <- design_system(
    ath_alleles_for(target),
    chemistries = chemistries,
    context = marker_plan(genome),
    task = "any",
    flank = flank,
    progress = FALSE
  )
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  list(system = sys, runtime_s = dt)
}

ath_c6_run <- function(cache = marker_cache_dir(), out = ATH_OUT,
                       genome = ath_genome(),
                       chemistries = marker_schemes()$scheme,
                       flank = 150L, cores = 3L) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ath_require_cache(file.path(cache, ATH_GENOME_FILE), "TAIR10 genome")
  targets <- dplyr::bind_rows(lapply(names(ATH_C6_GENES), function(id) {
    ath_c6_target(id, cache = cache, genome = genome)
  }))
  det <- parallel::detectCores()
  if (is.na(det)) det <- 1L
  cores <- max(1L, min(as.integer(cores), det))
  if (.Platform$OS.type != "unix") cores <- 1L
  run_one <- function(i) {
    ath_c6_gene(targets[i, , drop = FALSE], genome, chemistries, flank)
  }
  results <- if (cores > 1L) {
    parallel::mclapply(seq_len(nrow(targets)), run_one, mc.cores = cores)
  } else {
    lapply(seq_len(nrow(targets)), run_one)
  }
  failed <- vapply(results, function(x) inherits(x, "try-error") || inherits(x, "error"), logical(1))
  if (any(failed)) {
    stop(results[[which(failed)[[1L]]]], call. = FALSE)
  }

  system_rows <- list()
  matrix_rows <- list()
  arm_rows <- list()
  note_rows <- list()
  summary_rows <- list()
  for (i in seq_len(nrow(targets))) {
    target <- targets[i, , drop = FALSE]
    sys <- results[[i]]$system
    dt <- results[[i]]$runtime_s
    system_rows[[i]] <- ath_c6_system_rows(target, sys, dt)
    matrix_rows[[i]] <- ath_c6_matrix_rows(target, sys, dt)
    arm_rows[[i]] <- ath_c6_arm_rows(target, sys, dt)
    note_rows[[i]] <- ath_c6_note_rows(target, sys, dt)
    s <- sys$system
    alt <- s[s$role == "alt", , drop = FALSE]
    ok <- alt[alt$ok, , drop = FALSE]
    bad <- alt[!alt$ok, , drop = FALSE]
    tg <- target
    summary_rows[[i]] <- tibble::tibble(
      scenario = "C6",
      gene_id = tg$gene_id,
      gene_name = tg$gene_name,
      target = tg$label,
      variant_id = tg$variant_id,
      consequence = tg$consequence,
      n_chemistries = length(chemistries),
      n_system_rows = nrow(s),
      n_ok_alt = nrow(ok),
      n_fail_alt = nrow(bad),
      schemes_ok = paste(ok$scheme, collapse = ";"),
      schemes_fail = paste(paste0(bad$scheme, ": ", bad$cause), collapse = " | "),
      uncovered = paste(sys$uncovered, collapse = ";"),
      n_markers = length(sys$markers),
      runtime_s = dt
    )
  }
  system_tbl <- dplyr::bind_rows(system_rows)
  matrix_tbl <- dplyr::bind_rows(matrix_rows)
  arm_tbl <- dplyr::bind_rows(arm_rows)
  note_tbl <- dplyr::bind_rows(note_rows)
  summary <- dplyr::bind_rows(summary_rows)
  utils::write.csv(system_tbl, file.path(out, "c6_system.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(out, "c6_summary.csv"), row.names = FALSE)
  utils::write.csv(matrix_tbl, file.path(out, "c6_matrices.csv"), row.names = FALSE)
  utils::write.csv(arm_tbl, file.path(out, "c6_arms.csv"), row.names = FALSE)
  utils::write.csv(note_tbl, file.path(out, "c6_matrix_notes.csv"), row.names = FALSE)
  for (i in seq_len(nrow(summary))) {
    cat(
      "C6:", summary$gene_id[[i]], summary$gene_name[[i]],
      summary$target[[i]], "chemistries", summary$n_chemistries[[i]],
      "ok", summary$n_ok_alt[[i]], "fail", summary$n_fail_alt[[i]],
      "runtime", summary$runtime_s[[i]], "s\n",
      sep = ""
    )
  }
  invisible(list(
    targets = targets, summary = summary, system = system_tbl,
    matrices = matrix_tbl, arms = arm_tbl, notes = note_tbl,
    results = results
  ))
}

ath_c7_variant_target <- function(gene_id, chrom, pos, ref, alt,
                                  alt2 = NA_character_,
                                  cache = marker_cache_dir(), genome = NULL) {
  v <- ath_gene_variants(gene_id, cache)
  hit <- v[v$chrom == chrom & v$pos == as.integer(pos) &
    v$ref == ref & v$alt == alt, , drop = FALSE]
  if (nrow(hit) < 1L) {
    stop(
      "missing cached C7 target ", gene_id, ":", pos, " ", ref, ">", alt,
      call. = FALSE
    )
  }
  if (!is.null(genome)) {
    obs <- toupper(as.character(genome_seq(
      genome, chrom, as.integer(pos), as.integer(pos) + nchar(ref) - 1L
    )))
    if (!identical(obs, toupper(ref))) {
      stop(
        "cached C7 REF does not match TAIR10 at ", gene_id, ":", pos,
        " (genome ", obs, ", cached ", ref, ")",
        call. = FALSE
      )
    }
  }
  tibble::tibble(
    gene_id = gene_id,
    gene_name = unname(ATH_GENES[[gene_id]]),
    variant_id = hit$id[[1L]],
    label = paste0(gene_id, ":", pos, " ", ref, ">", alt),
    chrom = chrom,
    pos = as.integer(pos),
    ref = ref,
    alt = alt,
    alt2 = alt2,
    variant_class = as.character(hit$variant_class[[1L]]),
    consequence = as.character(hit$consequence[[1L]]),
    target_kind = "substitution"
  )
}

ath_c7_targets <- function(cache = marker_cache_dir(), genome = NULL) {
  dplyr::bind_rows(
    ath_c7_variant_target(
      "AT4G00650", "Chr4", 269187L, "AT", "GT",
      cache = cache, genome = genome
    ),
    ath_c7_variant_target(
      "AT3G18780", "Chr3", 6476691L, "A", "G",
      cache = cache, genome = genome
    ),
    ath_c7_variant_target(
      "AT5G10140", "Chr5", 3171565L, "T", "G",
      cache = cache, genome = genome
    ),
    ath_c7_variant_target(
      "AT1G13440", "Chr1", 4606832L, "A", "G",
      alt2 = "T",
      cache = cache, genome = genome
    )
  )
}

ath_c7_result_row <- function(solved, i, target, runtime_s) {
  ok <- isTRUE(solved$report$ok[[i]])
  m <- solved$report$marker[[i]]
  verdict <- if (!is.null(m) && !is.null(m$verdict)) {
    as.character(m$verdict)
  } else if (ok) {
    "pass"
  } else {
    "fail"
  }
  cause <- if (ok) {
    NA_character_
  } else {
    att <- solved$attempts[
      solved$attempts$label == solved$report$label[[i]], ,
      drop = FALSE
    ]
    hit <- which(!att$ok)
    if (length(hit)) as.character(att$cause[hit[[1L]]]) else NA_character_
  }
  transition <- if (identical(target$variant_class, "snp")) {
    (target$ref %in% c("A", "G")) == (target$alt %in% c("A", "G"))
  } else {
    NA
  }
  if (identical(target$variant_class, "snp")) {
    alts <- c(target$alt, if (!is.na(target$alt2)) target$alt2 else NULL)
    site <- marker_site_class(target$ref, alts)
    site_class <- site$class[[1L]]
    site_code <- site$code[[1L]]
  } else {
    site_class <- as.character(target$variant_class)
    site_code <- NA_character_
  }
  alt_degen <- if (!is.null(m) && "as_alt_degen" %in% names(m$assay)) {
    as.character(m$assay$as_alt_degen[[1L]])
  } else {
    NA_character_
  }
  discrim <- if (!is.null(m) && !is.null(m$efficiency$discrimination)) {
    as.numeric(m$efficiency$discrimination[[1L]])
  } else {
    NA_real_
  }
  tg <- target
  tibble::tibble(
    scenario = "C7",
    gene_id = tg$gene_id,
    gene_name = tg$gene_name,
    target = tg$label,
    chrom = tg$chrom,
    pos = as.integer(tg$pos),
    ref = tg$ref,
    alt = tg$alt,
    alt2 = tg$alt2,
    variant_class = tg$variant_class,
    variant_type = variant_type(tg$ref, tg$alt),
    consequence = tg$consequence,
    transition = transition,
    site_class = site_class,
    site_code = site_code,
    ok = ok,
    scheme = as.character(solved$report$scheme[[i]]),
    verdict = verdict,
    cause = cause,
    discrimination = discrim,
    alt_degen = alt_degen,
    runtime_s = runtime_s
  )
}

ath_c7_run <- function(cache = marker_cache_dir(), out = ATH_OUT,
                       genome = ath_genome(), flank = 150L) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ath_require_cache(file.path(cache, ATH_GENOME_FILE), "TAIR10 genome")
  targets <- ath_c7_targets(cache = cache, genome = genome)
  plan_tbl <- tibble::tibble(
    label = targets$label, chrom = targets$chrom, pos = targets$pos,
    ref = targets$ref, alt = targets$alt, alt2 = targets$alt2
  )
  cache_env <- new.env(parent = emptyenv())
  plan <- marker_plan(genome) +
    marker_targets(data = plan_tbl) +
    marker_tech(schemes = "kasp")
  t0 <- proc.time()[["elapsed"]]
  solved <- marker_solve(plan, flank = flank, progress = FALSE, cache = cache_env)
  dt_solve <- round(proc.time()[["elapsed"]] - t0, 1)
  rows <- dplyr::bind_rows(lapply(seq_len(nrow(targets)), function(i) {
    ath_c7_result_row(
      solved, i, targets[i, , drop = FALSE], dt_solve
    )
  }))
  primer_rows <- dplyr::bind_rows(lapply(seq_len(nrow(targets)), function(i) {
    m <- solved$report$marker[[i]]
    if (is.null(m)) {
      return(NULL)
    }
    p <- tryCatch(marker_primers(m), error = function(e) character())
    if (!length(p)) {
      return(NULL)
    }
    tibble::tibble(
      scenario = "C7", target = targets$label[[i]],
      primer = names(p), sequence = as.character(p)
    )
  }))

  tubes <- marker_tubes(solved)
  if (nrow(tubes)) {
    tubes <- tibble::tibble(scenario = "C7", tubes)
  }
  ok_idx <- which(solved$report$ok)
  dimer <- if (length(ok_idx) >= 2L) {
    labels <- solved$report$label[ok_idx[1:2]]
    p1 <- marker_primers(solved$report$marker[[ok_idx[[1L]]]])
    p2 <- marker_primers(solved$report$marker[[ok_idx[[2L]]]])
    pooled <- c(
      stats::setNames(p1, paste0(labels[[1L]], ":", names(p1))),
      stats::setNames(p2, paste0(labels[[2L]], ":", names(p2)))
    )
    cc <- primer_set_compatibility(pooled, conditions = scheme_conditions("kasp"))
    tibble::tibble(
      scenario = "C7", a = cc$a, b = cc$b, kind = cc$kind,
      run = cc$run, dg = cc$dg, pass = cc$pass
    )
  } else {
    tibble::tibble(
      scenario = character(), a = character(), b = character(),
      kind = character(), run = integer(), dg = numeric(), pass = logical()
    )
  }

  panel_labels <- c(targets$label[[2L]], targets$label[[3L]])
  panel_tbl <- tibble::tibble(
    label = panel_labels,
    chrom = targets$chrom[2:3],
    pos = targets$pos[2:3],
    ref = targets$ref[2:3],
    alt = targets$alt[2:3]
  )
  panel_plan <- marker_plan(genome) +
    marker_targets(data = panel_tbl) +
    marker_tech(schemes = "kasp")
  t0 <- proc.time()[["elapsed"]]
  panel_solved <- marker_solve(
    panel_plan, cache = cache_env, flank = flank, progress = FALSE
  )
  dt_panel <- round(proc.time()[["elapsed"]] - t0, 1)
  pr <- panel_solved$report
  field_of <- function(m, field) {
    a <- m$assay
    if (is.data.frame(a) && nrow(a) && field %in% names(a)) {
      as.numeric(a[[field]][[1L]])
    } else {
      NA_real_
    }
  }
  dropout_of <- function(m) {
    h <- m$haplotype_hits
    if (is.null(h) || !nrow(h) || !"binds" %in% names(h)) {
      return(NA_real_)
    }
    total <- sum(h$freq)
    if (!is.finite(total) || total <= 0) return(NA_real_)
    1 - sum(h$freq[!is.na(h$binds) & h$binds]) / total
  }
  panel_cause <- vapply(seq_len(nrow(pr)), function(i) {
    if (isTRUE(pr$ok[[i]])) return("")
    at <- panel_solved$attempts[
      panel_solved$attempts$label == pr$label[[i]], , drop = FALSE
    ]
    paste(paste0(at$scheme, ": ", at$cause), collapse = " | ")
  }, character(1))
  assays <- tibble::tibble(
    label = as.character(pr$label[pr$ok]),
    scheme = as.character(pr$scheme[pr$ok]),
    tm = vapply(pr$marker[pr$ok], field_of, numeric(1), field = "com_tm"),
    amplicon = vapply(pr$marker[pr$ok], field_of, numeric(1), field = "amplicon"),
    channel = NA_character_
  )
  one_pot <- if (nrow(assays)) {
    marker_one_pot(assays)
  } else {
    list(
      groups = tibble::tibble(
        group = integer(), label = character(), scheme = character(),
        tm = numeric(), amplicon = numeric(), channel = character()
      ),
      unassigned = tibble::tibble(label = character(), reason = character()),
      n_groups = 0L
    )
  }
  panel_rows <- tibble::tibble(
    scenario = "C7",
    target = as.character(pr$label),
    ok = as.logical(pr$ok),
    scheme = as.character(pr$scheme),
    footprint_dropout = vapply(pr$marker, dropout_of, numeric(1)),
    cause = panel_cause,
    one_pot_groups = as.integer(one_pot$n_groups),
    one_pot_assays = as.integer(nrow(one_pot$groups)),
    one_pot_unassigned = as.integer(nrow(one_pot$unassigned)),
    runtime_s = dt_panel
  )
  pot_rows <- if (nrow(one_pot$groups)) {
    tibble::tibble(
      scenario = "C7", group = one_pot$groups$group,
      label = one_pot$groups$label,
      scheme = one_pot$groups$scheme,
      tm = one_pot$groups$tm,
      amplicon = one_pot$groups$amplicon
    )
  } else {
    tibble::tibble(
      scenario = character(), group = integer(), label = character(),
      scheme = character(), tm = numeric(), amplicon = numeric()
    )
  }

  figure_rows <- dplyr::bind_rows(lapply(seq_len(nrow(targets)), function(i) {
    if (!identical(targets$label[[i]], targets$label[[2L]]) &&
      !identical(targets$label[[i]], targets$label[[4L]])) {
      return(NULL)
    }
    m <- solved$report$marker[[i]]
    if (is.null(m)) {
      return(NULL)
    }
    name <- if (i == 2L) "c7_transition_plot.png" else "c7_degenerate_plot.png"
    path <- file.path(out, name)
    p <- plot(m, genome = genome)
    ggplot2::ggsave(path, p, width = 10, height = 8, dpi = 100, bg = "white")
    tibble::tibble(
      scenario = "C7", target = targets$label[[i]],
      figure = name, path = path,
      bytes = as.numeric(file.info(path)$size),
      ok = file.exists(path)
    )
  }))

  utils::write.csv(rows, file.path(out, "c7_targets.csv"), row.names = FALSE)
  utils::write.csv(primer_rows, file.path(out, "c7_primers.csv"), row.names = FALSE)
  utils::write.csv(tubes, file.path(out, "c7_tubes.csv"), row.names = FALSE)
  utils::write.csv(dimer, file.path(out, "c7_dimer.csv"), row.names = FALSE)
  utils::write.csv(panel_rows, file.path(out, "c7_panel.csv"), row.names = FALSE)
  utils::write.csv(pot_rows, file.path(out, "c7_panel_pots.csv"), row.names = FALSE)
  utils::write.csv(figure_rows, file.path(out, "c7_figures.csv"), row.names = FALSE)
  for (i in seq_len(nrow(rows))) {
    cat(
      "C7:", rows$gene_name[[i]], rows$target[[i]],
      rows$variant_type[[i]], rows$verdict[[i]],
      rows$cause[[i]], rows$runtime_s[[i]], "s\n",
      sep = ""
    )
  }
  cat(
    "C7: panel", nrow(panel_rows), "targets",
    sum(panel_rows$ok), "designed; dimer pairs", nrow(dimer),
    "tubes", nrow(tubes), "figures", nrow(figure_rows),
    "panel runtime", dt_panel, "s\n",
    sep = ""
  )
  invisible(list(
    targets = targets, rows = rows, primers = primer_rows,
    tubes = tubes, dimer = dimer, panel = panel_solved,
    panel_rows = panel_rows, figures = figure_rows, solved = solved
  ))
}

ath_all20_target <- function(gene_id, cache = marker_cache_dir(), genome = NULL) {
  v <- ath_gene_variants(gene_id, cache)
  cand <- v[v$variant_class == "snp" & is.na(v$alt2) &
    grepl("^[ACGT]$", v$ref) & grepl("^[ACGT]$", v$alt) &
    grepl("missense_variant|synonymous_variant", v$consequence), , drop = FALSE]
  if (!nrow(cand)) {
    cand <- v[v$variant_class == "snp" & is.na(v$alt2) &
      grepl("^[ACGT]$", v$ref) & grepl("^[ACGT]$", v$alt), , drop = FALSE]
  }
  if (!nrow(cand)) {
    stop("no cached biallelic SNP target for ", gene_id, call. = FALSE)
  }
  cand <- cand[order(cand$pos, cand$ref, cand$alt), , drop = FALSE]
  hit <- cand[1L, , drop = FALSE]
  if (!is.null(genome)) {
    obs <- toupper(as.character(genome_seq(genome, hit$chrom, hit$pos, hit$pos)))
    if (!identical(obs, toupper(hit$ref))) {
      stop(
        "cached REF does not match TAIR10 at ", gene_id, ":", hit$pos,
        " (genome ", obs, ", cached ", hit$ref, ")",
        call. = FALSE
      )
    }
  }
  tibble::tibble(
    gene_id = gene_id,
    gene_name = unname(ATH_GENES[[gene_id]]),
    variant_id = hit$id[[1L]],
    label = paste0(gene_id, ":", hit$pos[[1L]], " ", hit$ref[[1L]], ">", hit$alt[[1L]]),
    chrom = as.character(hit$chrom[[1L]]),
    pos = as.integer(hit$pos[[1L]]),
    ref = as.character(hit$ref[[1L]]),
    alt = as.character(hit$alt[[1L]]),
    alt2 = NA_character_,
    variant_class = as.character(hit$variant_class[[1L]]),
    consequence = as.character(hit$consequence[[1L]])
  )
}

ath_all20_one <- function(target, genome, flank = 150L) {
  plan_tbl <- tibble::tibble(
    label = target$label, chrom = target$chrom, pos = target$pos,
    ref = target$ref, alt = target$alt
  )
  plan <- marker_plan(genome) +
    marker_targets(data = plan_tbl) +
    marker_tech(schemes = "kasp")
  t0 <- proc.time()[["elapsed"]]
  solved <- marker_solve(plan, flank = flank, progress = FALSE)
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  ok <- isTRUE(solved$report$ok[[1L]])
  m <- solved$report$marker[[1L]]
  verdict <- if (!is.null(m) && !is.null(m$verdict)) {
    as.character(m$verdict)
  } else if (ok) {
    "pass"
  } else {
    "fail"
  }
  cause <- if (ok) {
    NA_character_
  } else {
    att <- solved$attempts[solved$attempts$label == solved$report$label[[1L]], , drop = FALSE]
    hit <- which(!att$ok)
    if (length(hit)) as.character(att$cause[hit[[1L]]]) else NA_character_
  }
  tg <- target
  tibble::tibble(
    scenario = "all20",
    gene_id = tg$gene_id,
    gene_name = tg$gene_name,
    target = tg$label,
    variant_id = tg$variant_id,
    chrom = tg$chrom,
    pos = tg$pos,
    ref = tg$ref,
    alt = tg$alt,
    consequence = tg$consequence,
    scheme = as.character(solved$report$scheme[[1L]]),
    ok = ok,
    verdict = verdict,
    cause = cause,
    runtime_s = dt
  )
}

ath_all20_run <- function(cache = marker_cache_dir(), out = ATH_OUT,
                          genome = ath_genome(), flank = 150L,
                          cores = 5L) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ath_require_cache(file.path(cache, ATH_GENOME_FILE), "TAIR10 genome")
  targets <- dplyr::bind_rows(lapply(ATH_GENE_IDS, function(id) {
    ath_all20_target(id, cache = cache, genome = genome)
  }))
  det <- parallel::detectCores()
  if (is.na(det)) det <- 1L
  cores <- max(1L, min(as.integer(cores), det))
  if (.Platform$OS.type != "unix") cores <- 1L
  run_one <- function(i) {
    ath_all20_one(targets[i, , drop = FALSE], genome, flank)
  }
  t0 <- proc.time()[["elapsed"]]
  results <- if (cores > 1L) {
    parallel::mclapply(seq_len(nrow(targets)), run_one, mc.cores = cores)
  } else {
    lapply(seq_len(nrow(targets)), run_one)
  }
  failed <- vapply(results, function(x) inherits(x, "try-error") || inherits(x, "error"), logical(1))
  if (any(failed)) {
    stop(results[[which(failed)[[1L]]]], call. = FALSE)
  }
  rows <- dplyr::bind_rows(results)
  dt <- round(proc.time()[["elapsed"]] - t0, 1)
  rows$total_runtime_s <- dt
  utils::write.csv(rows, file.path(out, "all20_genes.csv"), row.names = FALSE)
  cat(
    "all20:", nrow(rows), "genes", sum(rows$ok), "ok",
    sum(!rows$ok), "fail; runtime", dt, "s\n",
    sep = ""
  )
  invisible(list(targets = targets, rows = rows, runtime_s = dt))
}

ath_main <- function() {
  dir.create(ATH_OUT, recursive = TRUE, showWarnings = FALSE)
  ath_require_cache(file.path(marker_cache_dir(), ATH_GENOME_FILE), "TAIR10 genome")
  genes <- ath_load_genes()
  targets <- ath_collect_targets()
  utils::write.csv(genes, file.path(ATH_OUT, "genes.csv"), row.names = FALSE)
  utils::write.csv(targets, file.path(ATH_OUT, "targets.csv"), row.names = FALSE)
  cat(
    "ath-examples: ", nrow(genes), " genes, ", nrow(targets),
    " candidate targets -> ", ATH_OUT, "\n",
    sep = ""
  )
  invisible(list(genes = genes, targets = targets))
}

ath_run_scenarios <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args)) {
    return(ath_main())
  }
  runners <- list(
    c1 = ath_c1_run, c2 = ath_c2_run, c3 = ath_c3_run, c4 = ath_c4_run,
    c5 = ath_c5_run, c6 = ath_c6_run, c7 = ath_c7_run, all20 = ath_all20_run
  )
  unknown <- setdiff(args, names(runners))
  if (length(unknown)) {
    stop("unknown scenario(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  for (sc in args) runners[[sc]]()
  invisible(NULL)
}

if (!identical(Sys.getenv("ATH_EXAMPLES_LIBRARY_ONLY"), "1")) {
  ath_run_scenarios()
}
