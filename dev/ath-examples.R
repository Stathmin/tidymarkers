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

if (!identical(Sys.getenv("ATH_EXAMPLES_LIBRARY_ONLY"), "1")) {
  ath_main()
}
