#!/usr/bin/env Rscript
# =============================================================================
#  build-gwas-locus-crates.R  --  one crate per Merovingen GWAS locus dossier
# =============================================================================
#  A Merovingen dossier names an assembly address, not a sequence window.  The
#  crate designs in the genome it is handed, so this runner fetches a window
#  around each locus from the assembly named by the dossier, records the window
#  in `provenance.window`, and lets `marker_locus_crate()` do the design,
#  specificity and packing.  It is a driver, not a second crate implementation.
#
#  The dossiers written on 2026-11-28 state the allele only inside `index_snp`
#  (`<accession>_<bp>_<REF>_<ALT>`).  The runner writes that allele explicitly
#  into the windowed copy, so the crate's own contract is unchanged.
#
#  Inputs stay outside this repository.  The GWAS dossiers are unpublished
#  breeder material (GWASILIY README): the generated crates, claims and summary
#  are written under the output directory, which must not be committed.
#
#  Usage:
#    Rscript dev/build-gwas-locus-crates.R <dossier-dir> [output-dir]
# =============================================================================

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  stop("usage: Rscript dev/build-gwas-locus-crates.R <dossier-dir> [output-dir]")
}
dossier_dir <- args[[1L]]
out <- if (length(args) >= 2L) args[[2L]] else file.path(tempdir(), "gwas-locus-crates")
flank <- as.integer(Sys.getenv("TIDYMARKERS_CRATE_WINDOW", "5000"))
created <- Sys.getenv("TIDYMARKERS_CRATE_CREATED", "2026-11-30T00:00:00Z")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
genome_dir <- file.path(out, "genomes")
window_dir <- file.path(out, "dossiers")
crate_root <- file.path(out, "crates")
for (d in c(genome_dir, window_dir, crate_root)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Tried in order; the first profile that designs a locus is the one recorded.
# The ladder widens the template and relaxes only design knobs, never the
# allele, the genome or the specificity scan.
design_profiles <- list(
  list(name = "default", opts = list()),
  list(name = "wide", opts = list(
    flank = 4000L, tm_range = c(50, 65), as_tm_target = 58, min_disc = 0.3
  )),
  list(name = "loose", opts = list(
    flank = 4000L, tm_range = c(45, 68), as_tm_target = 55, min_disc = 0,
    com_gaps = 5:500, min_gc = 0.25, max_gc = 0.75
  ))
)

paths <- sort(list.files(dossier_dir, pattern = "\\.json$", full.names = TRUE))
if (!length(paths)) {
  stop("no dossier JSON under ", dossier_dir)
}

index_parts <- function(index_snp) {
  if (is.null(index_snp) || length(index_snp) != 1L || is.na(index_snp)) {
    return(NULL)
  }
  parts <- strsplit(as.character(index_snp), "_", fixed = TRUE)[[1L]]
  if (length(parts) < 4L) {
    return(NULL)
  }
  n <- length(parts)
  list(
    accession = paste(parts[seq_len(n - 3L)], collapse = "_"),
    bp = suppressWarnings(as.integer(parts[[n - 2L]])),
    ref = toupper(parts[[n - 1L]]),
    alt = toupper(parts[[n]])
  )
}

fetch_window <- function(accession, start, end, path, chrom) {
  if (file.exists(path)) {
    return(list(url = NA_character_, cached = TRUE))
  }
  url <- sprintf(
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s&seq_start=%d&seq_stop=%d&rettype=fasta&retmode=text",
    accession, start, end
  )
  txt <- readLines(url, warn = FALSE)
  if (length(txt) < 2L) {
    stop("NCBI returned no sequence for ", accession, ":", start, "-", end)
  }
  # the crate looks the target up by the dossier's chromosome name, not by the
  # accession NCBI puts in the FASTA header
  writeLines(c(paste0(">", chrom), paste(txt[-1L], collapse = "")), path)
  list(url = url, cached = FALSE)
}

# `marker_locus_crate()` aborts a locus no chemistry designs.  A batch must keep
# that as a verdict, not lose the remaining loci.
failure_row <- function(path, error) {
  doc <- tryCatch(
    jsonlite::fromJSON(readr::read_file(path), simplifyVector = FALSE),
    error = function(e) NULL
  )
  locus <- if (is.list(doc) && is.list(doc$locus)) doc$locus else NULL
  if (is.null(locus)) {
    label <- sub("\\.json$", "", basename(path))
    return(tibble::tibble(
      locus = label, requested_target = label, target = label,
      target_source = "lead", status = "not designed",
      error = conditionMessage(error), design_profile = NA_character_
    ))
  }
  # `tibble()` evaluates in a data mask: a column named `locus` hides the
  # dossier list for every later column, so take its values first.
  loc_id <- as.character(locus$locus_id)
  loc_chrom <- as.character(locus$chrom)
  loc_bp <- as.integer(locus$bp)
  tibble::tibble(
    locus = loc_id,
    requested_target = loc_id,
    target = loc_id,
    target_source = "lead",
    linked_to = NA_character_,
    linkage_r2 = NA_real_,
    linkage_source = NA_character_,
    chrom = loc_chrom,
    pos_assembly = loc_bp,
    scheme = NA_character_,
    discrimination = NA_real_,
    discrimination_band = NA_character_,
    specificity_verdict = NA_character_,
    specificity_tier = NA_character_,
    n_tolerated = NA_integer_,
    status = "not designed",
    error = conditionMessage(error),
    design_profile = NA_character_
  )
}

one <- function(path) {
  doc <- jsonlite::fromJSON(readr::read_file(path), simplifyVector = FALSE)
  locus <- doc$locus
  assoc <- doc$associations[[1L]]
  parsed <- index_parts(assoc$index_snp %||% locus$index_snp)
  label <- as.character(locus$locus_id)
  if (is.null(parsed) || parsed$bp != as.integer(locus$bp)) {
    stop("the dossier does not name its allele in index_snp at the locus position")
  }
  if (!is.null(assoc$ref) && nzchar(as.character(assoc$ref)) &&
    toupper(as.character(assoc$ref)) != parsed$ref) {
    stop("the association REF disagrees with index_snp")
  }
  if (!is.null(assoc$alt) && nzchar(as.character(assoc$alt)) &&
    toupper(as.character(assoc$alt)) != parsed$alt) {
    stop("the association ALT disagrees with index_snp")
  }
  bp <- as.integer(locus$bp)
  start <- max(1L, bp - flank)
  end <- bp + flank
  fa <- file.path(genome_dir, paste0(label, ".fa"))
  fetch <- fetch_window(parsed$accession, start, end, fa, as.character(locus$chrom))
  genome <- read_genome_fasta(fa, build = locus$genome_build)
  seq <- as.character(genome[[1L]])
  observed <- substr(seq, bp - start + 1L, bp - start + 1L)
  if (!identical(observed, parsed$ref)) {
    stop("the fetched genome base is ", observed, ", not the dossier REF ", parsed$ref)
  }

  # A window-extracted dossier states the assembly span and the assembly
  # address; the crate converts both before it designs.
  assoc$ref <- parsed$ref
  assoc$alt <- parsed$alt
  doc$associations[[1L]] <- assoc
  doc$provenance$window <- list(
    chrom = as.character(locus$chrom),
    assembly_start = start,
    assembly_end = end
  )
  windowed <- file.path(window_dir, paste0(label, ".json"))
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE, null = "null"), windowed)

  crate_dir <- file.path(crate_root, label)
  attempts <- list()
  crate <- NULL
  used <- NA_character_
  for (profile in design_profiles) {
    unlink(crate_dir, recursive = TRUE)
    args <- c(
      list(
        windowed, genome,
        dir = crate_dir, created = created, strategy = "memory",
        chemistries = c("snp", "lax", "multi", "duplex")
      ),
      profile$opts
    )
    crate <- tryCatch(do.call(marker_locus_crate, args), error = identity)
    if (!inherits(crate, "error")) {
      used <- profile$name
      break
    }
    attempts[[profile$name]] <- conditionMessage(crate)
  }
  if (is.null(crate) || inherits(crate, "error")) {
    stop(paste(
      c(
        "no design profile produced a crate:",
        paste0(names(attempts), ": ", unlist(attempts))
      ),
      collapse = "\n"
    ))
  }
  claims <- tibble::as_tibble(crate$claims)
  claims$error <- NA_character_
  claims$design_profile <- used
  claims
}

rows <- vector("list", length(paths))
for (i in seq_along(paths)) {
  label <- sub("\\.json$", "", basename(paths[[i]]))
  message(sprintf("[%d/%d] %s", i, length(paths), label))
  rows[[i]] <- tryCatch(
    one(paths[[i]]),
    error = function(e) failure_row(paths[[i]], e)
  )
}

claims <- dplyr::bind_rows(rows)
claims$error <- gsub("[\r\n\t]+", "; ", claims$error)
meta <- do.call(rbind, lapply(paths, function(p) {
  doc <- jsonlite::fromJSON(readr::read_file(p), simplifyVector = FALSE)
  data.frame(
    locus = as.character(doc$locus$locus_id),
    trait = as.character(doc$locus$trait),
    stringsAsFactors = FALSE
  )
}))
claims$trait <- meta$trait[match(claims$locus, meta$locus)]

claims$verdict <- ifelse(
  claims$status != "designed" | claims$discrimination_band %in% "high" |
    claims$specificity_verdict %in% "fail",
  "fail",
  ifelse(
    claims$discrimination_band %in% "medium" | !claims$specificity_verdict %in% "pass",
    "medium", "pass"
  )
)

readr::write_tsv(claims, file.path(out, "claims.tsv"), na = "")
summary <- claims[, c(
  "locus", "trait", "verdict", "status", "target_source", "discrimination",
  "discrimination_band", "specificity_verdict", "scheme", "chrom",
  "pos_assembly", "error"
)]
readr::write_tsv(summary, file.path(out, "summary.tsv"), na = "")

by_trait <- claims |>
  dplyr::count(.data$trait, .data$verdict) |>
  tidyr::pivot_wider(names_from = "verdict", values_from = "n", values_fill = 0L)
for (v in c("pass", "medium", "fail")) {
  if (!v %in% names(by_trait)) by_trait[[v]] <- 0L
}
by_trait <- by_trait[, c("trait", "pass", "medium", "fail")]
by_trait <- by_trait[order(by_trait$trait), , drop = FALSE]
readr::write_tsv(by_trait, file.path(out, "by-trait.tsv"), na = "")

sources <- lapply(seq_along(paths), function(i) {
  doc <- jsonlite::fromJSON(readr::read_file(paths[[i]]), simplifyVector = FALSE)
  fa <- file.path(genome_dir, paste0(doc$locus$locus_id, ".fa"))
  list(
    locus = as.character(doc$locus$locus_id),
    dossier = basename(paths[[i]]),
    dossier_sha256 = tidymarkers:::hash_file(paths[[i]]),
    accession = index_parts(doc$associations[[1]]$index_snp %||% doc$locus$index_snp)$accession,
    window = c(doc$locus$bp - flank, doc$locus$bp + flank),
    genome = basename(fa),
    genome_sha256 = if (file.exists(fa)) tidymarkers:::hash_file(fa) else NA_character_
  )
})
jsonlite::write_json(
  list(
    schema = "tidymarkers/locus-crate-batch@1",
    created = created,
    package = as.character(utils::packageVersion("tidymarkers")),
    dossier_dir = normalizePath(dossier_dir, mustWork = FALSE),
    n_dossiers = length(paths),
    n_unique_positions = length(unique(paste(claims$chrom, claims$pos_assembly))),
    digital_loci = sum(grepl("digital", claims$locus, fixed = TRUE)),
    window_flank = flank,
    verdicts = as.list(table(claims$verdict)),
    sources = sources
  ),
  file.path(out, "run.json"),
  auto_unbox = TRUE, pretty = TRUE, null = "null"
)

print(by_trait)
cat("\nclaims:", file.path(out, "claims.tsv"), "\n")
cat("summary:", file.path(out, "summary.tsv"), "\n")
