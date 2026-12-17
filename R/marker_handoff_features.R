# =============================================================================
#  marker_handoff_features.R  --  real soybean gene/exon models for the handoff
# =============================================================================
#  The handoff plots used to show "no feature annotation" because the feature
#  row only saw an explicitly passed table.  The soybean sources already on the
#  server carry the real Phytozome/JSBBS Wm82.a4.v1 gene models, locus-level
#  annotation and Merovingen dossier links.  This file parses the GFF3 once into
#  a cache under `marker_cache_dir()`, maps its `glyma.Wm82.gnm4.Gm01`..`Gm20`
#  sequence names to the handoff numeric chromosomes 1..20, and builds a
#  reusable target-window annotation object with real gene/exon rows,
#  nearest-gene fallback and source provenance.

HANDOFF_FEATURE_SCHEMA <- "tidymarkers/soybean-annotation@1"
HANDOFF_FEATURE_CACHE_SCHEMA <- "tidymarkers/soybean-gff-cache@1"

.handoff_feature_mem <- new.env(parent = emptyenv())

soybean_scalar_int <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(as.character(x))) {
    return(NA_integer_)
  }
  suppressWarnings(as.integer(as.character(x)))
}

soybean_int_vector <- function(x) {
  if (!length(x)) {
    return(integer())
  }
  vapply(x, soybean_scalar_int, integer(1), USE.NAMES = FALSE)
}

soybean_annotation_paths <- function(gff = NULL) {
  root <- Sys.getenv(
    "TIDYMARKERS_SOY_ANNOTATION_ROOT",
    unset = "/root/development/GWASILIY"
  )
  list(
    gff = if (is.null(gff)) {
      Sys.getenv(
        "TIDYMARKERS_SOY_GFF",
        unset = file.path(
          root, "data/interim/annotation/wm82-a4.genes.gff3.gz"
        )
      )
    } else {
      gff
    },
    gene_functions = Sys.getenv(
      "TIDYMARKERS_SOY_GENE_FUNCTIONS",
      unset = file.path(
        root, "data/interim/annotation/wm82-a4.gene-functions.txt.gz"
      )
    ),
    locus_annotation = Sys.getenv(
      "TIDYMARKERS_SOY_LOCUS_ANNOTATION",
      unset = file.path(root, "results/tables/locus-annotation-v2.tsv")
    ),
    dossiers = Sys.getenv(
      "TIDYMARKERS_SOY_DOSSIERS",
      unset = file.path(
        root,
        "results/handoff/marker-crate/run/exports/tidymarkers/dossiers"
      )
    )
  )
}

soybean_gff_assembly <- function(gff, build) {
  con <- if (grepl("\\.gz$", gff)) gzfile(gff, "rt") else file(gff, "rt")
  on.exit(close(con))
  head_lines <- readLines(con, n = 100L, warn = FALSE)
  declared <- sub(
    "^##annot-version\\s+", "",
    grep("^##annot-version\\s+", head_lines, value = TRUE)
  )
  if (!length(declared)) {
    abort_msg(
      "The GFF {.path {gff}} declares no `##annot-version`; cannot validate assembly {.val {build}}."
    )
  }
  if (!identical(declared[[1L]], as.character(build))) {
    abort_msg(
      "The GFF {.path {gff}} declares assembly {.val {declared[[1L]]}}, not {.val {build}}."
    )
  }
  list(
    assembly = declared[[1L]],
    header = head_lines[startsWith(head_lines, "##")]
  )
}

soybean_chrom_map <- function(seqid) {
  x <- as.character(seqid)
  out <- rep(NA_character_, length(x))
  bare <- grepl("^[0-9]+$", x)
  if (any(bare)) {
    out[bare] <- as.character(as.integer(x[bare]))
  }
  gm <- grepl("(^|\\.)Gm[0-9]+$", x)
  if (any(gm)) {
    out[gm] <- as.character(
      as.integer(sub("^.*Gm0*([0-9]+)$", "\\1", x[gm]))
    )
  }
  chr <- grepl("^[Cc]hr[0-9]+$", x)
  if (any(chr)) {
    out[chr] <- as.character(
      as.integer(sub("^[Cc]hr0*([0-9]+)$", "\\1", x[chr]))
    )
  }
  out
}

soybean_gff_cache_file <- function(cache_dir, build) {
  tag <- gsub("[^A-Za-z0-9]+", "-", as.character(build))
  file.path(cache_dir, "annotation", paste0("soybean-", tag, "-gff.rds"))
}

soybean_gff_attr <- function(attrs, key) {
  pat <- paste0("(?:^|;)", key, "=([^;]*)")
  stringr::str_match(attrs, pat)[, 2L]
}

soybean_gff_parse <- function(gff, build) {
  assembly <- soybean_gff_assembly(gff, build)
  d <- vroom::vroom(
    gff,
    col_names = FALSE, col_types = vroom::cols(.default = "c"),
    comment = "#", progress = FALSE, show_col_types = FALSE
  )
  if (ncol(d) < 9L) {
    abort_msg("The GFF {.path {gff}} does not have nine columns.")
  }
  names(d) <- c(
    "seqid", "source", "type", "start_raw", "end_raw", "score",
    "strand", "phase", "attributes"
  )
  keep_types <- c(
    "gene", "mRNA", "CDS", "five_prime_UTR", "three_prime_UTR", "exon"
  )
  d <- d[d$type %in% keep_types, , drop = FALSE]
  if (!nrow(d)) {
    abort_msg("The GFF {.path {gff}} has no gene model rows.")
  }
  bad <- bad_position(d$start_raw) | bad_position(d$end_raw)
  if (any(bad)) {
    abort_msg(
      "The GFF {.path {gff}} has an invalid coordinate on data row {which(bad)[1L]}."
    )
  }
  s_int <- as.integer(d$start_raw)
  e_int <- as.integer(d$end_raw)
  if (any(s_int > e_int)) {
    abort_msg(
      "The GFF {.path {gff}} has start > end on data row {which(s_int > e_int)[1L]}."
    )
  }
  chrom <- soybean_chrom_map(d$seqid)
  mapped <- !is.na(chrom) & chrom %in% as.character(1:20)
  if (!any(mapped)) {
    abort_msg(
      "The GFF {.path {gff}} has no sequence name mapping to handoff chromosomes 1..20."
    )
  }
  dropped <- sum(!mapped)
  d <- d[mapped, , drop = FALSE]
  chrom <- chrom[mapped]
  s_int <- s_int[mapped]
  e_int <- e_int[mapped]

  gidx <- which(d$type == "gene")
  if (!length(gidx)) {
    abort_msg("The GFF {.path {gff}} has no `gene` rows on chromosomes 1..20.")
  }
  gattrs <- d$attributes[gidx]
  gene_id <- soybean_gff_attr(gattrs, "ID")
  if (anyNA(gene_id) || any(!nzchar(gene_id))) {
    abort_msg("The GFF {.path {gff}} has a gene row without an ID.")
  }
  if (anyDuplicated(gene_id) > 0L) {
    abort_msg("The GFF {.path {gff}} has duplicated gene IDs.")
  }
  gene_name <- soybean_gff_attr(gattrs, "Name")
  miss_name <- is.na(gene_name) | !nzchar(gene_name)
  gene_name[miss_name] <- sub("^.*\\.", "", gene_id[miss_name])
  note <- soybean_gff_attr(gattrs, "Note")
  note <- vapply(note, function(x) {
    if (is.na(x)) NA_character_ else utils::URLdecode(x)
  }, character(1))
  genes <- tibble::tibble(
    chrom = chrom[gidx],
    start = s_int[gidx],
    end = e_int[gidx],
    strand = as.character(d$strand[gidx]),
    gene_id = gene_id,
    name = gene_name,
    description = as.character(note)
  )

  midx <- which(d$type == "mRNA")
  transcripts <- if (length(midx)) {
    mattrs <- d$attributes[midx]
    tid <- soybean_gff_attr(mattrs, "ID")
    parent <- soybean_gff_attr(mattrs, "Parent")
    keep <- !is.na(parent) & parent %in% genes$gene_id
    if (!any(keep)) {
      tibble::tibble(
        transcript_id = character(), gene_id = character(),
        chrom = character(), start = integer(), end = integer(),
        strand = character(), longest = logical()
      )
    } else {
      longest_attr <- soybean_gff_attr(mattrs[keep], "longest")
      tibble::tibble(
        transcript_id = as.character(tid[keep]),
        gene_id = as.character(parent[keep]),
        chrom = chrom[midx][keep],
        start = s_int[midx][keep],
        end = e_int[midx][keep],
        strand = as.character(d$strand[midx][keep]),
        longest = !is.na(longest_attr) & longest_attr == "1"
      )
    }
  } else {
    tibble::tibble(
      transcript_id = character(), gene_id = character(),
      chrom = character(), start = integer(), end = integer(),
      strand = character(), longest = logical()
    )
  }
  if (nrow(transcripts) && anyDuplicated(transcripts$transcript_id) > 0L) {
    abort_msg("The GFF {.path {gff}} has duplicated mRNA IDs.")
  }
  if (nrow(transcripts)) {
    ord <- order(
      transcripts$gene_id,
      !transcripts$longest,
      -(transcripts$end - transcripts$start + 1L),
      transcripts$start
    )
    transcripts <- transcripts[ord, , drop = FALSE]
  }
  canonical <- transcripts[!duplicated(transcripts$gene_id), , drop = FALSE]
  if (nrow(canonical)) {
    canonical <- dplyr::left_join(
      canonical, genes[c("gene_id", "name")],
      by = "gene_id"
    )
  }

  pidx <- which(d$type %in% c("CDS", "five_prime_UTR", "three_prime_UTR", "exon"))
  parts <- if (length(pidx) && nrow(canonical)) {
    pattrs <- d$attributes[pidx]
    parent <- soybean_gff_attr(pattrs, "Parent")
    tmap <- stats::setNames(
      canonical$gene_id, canonical$transcript_id
    )
    keep <- !is.na(parent) & parent %in% canonical$transcript_id
    if (!any(keep)) {
      tibble::tibble(
        transcript_id = character(), gene_id = character(),
        chrom = character(), start = integer(), end = integer(),
        strand = character(), type = character()
      )
    } else {
      tibble::tibble(
        transcript_id = as.character(parent[keep]),
        gene_id = unname(tmap[parent[keep]]),
        chrom = chrom[pidx][keep],
        start = s_int[pidx][keep],
        end = e_int[pidx][keep],
        strand = as.character(d$strand[pidx][keep]),
        type = as.character(d$type[pidx][keep])
      )
    }
  } else {
    tibble::tibble(
      transcript_id = character(), gene_id = character(),
      chrom = character(), start = integer(), end = integer(),
      strand = character(), type = character()
    )
  }
  exon_rows <- list()
  if (nrow(parts)) {
    sp <- split(seq_len(nrow(parts)), parts$transcript_id)
    exon_rows <- lapply(names(sp), function(tid) {
      idx <- sp[[tid]]
      ord <- order(parts$start[idx], parts$end[idx])
      idx <- idx[ord]
      starts <- parts$start[idx]
      ends <- parts$end[idx]
      types <- parts$type[idx]
      merge_one <- function() {
        rows <- list()
        cur_s <- starts[[1L]]
        cur_e <- ends[[1L]]
        cur_t <- types[[1L]]
        for (k in seq_along(starts)[-1L]) {
          if (starts[[k]] <= cur_e + 1L) {
            cur_e <- max(cur_e, ends[[k]])
            cur_t <- c(cur_t, types[[k]])
          } else {
            rows[[length(rows) + 1L]] <- list(
              start = cur_s, end = cur_e,
              parts = paste(sort(unique(cur_t)), collapse = ";")
            )
            cur_s <- starts[[k]]
            cur_e <- ends[[k]]
            cur_t <- types[[k]]
          }
        }
        rows[[length(rows) + 1L]] <- list(
          start = cur_s, end = cur_e,
          parts = paste(sort(unique(cur_t)), collapse = ";")
        )
        rows
      }
      rows <- merge_one()
      n_ex <- length(rows)
      tibble::tibble(
        transcript_id = tid,
        gene_id = parts$gene_id[idx][[1L]],
        chrom = parts$chrom[idx][[1L]],
        start = vapply(rows, `[[`, integer(1), "start"),
        end = vapply(rows, `[[`, integer(1), "end"),
        strand = parts$strand[idx][[1L]],
        exon_number = seq_len(n_ex),
        exon_count = n_ex,
        parts = vapply(rows, `[[`, character(1), "parts")
      )
    })
  }
  exons <- if (length(exon_rows)) {
    dplyr::bind_rows(exon_rows)
  } else {
    tibble::tibble(
      transcript_id = character(), gene_id = character(),
      chrom = character(), start = integer(), end = integer(),
      strand = character(), exon_number = integer(),
      exon_count = integer(), parts = character()
    )
  }
  if (nrow(exons)) {
    exons$name <- genes$name[match(exons$gene_id, genes$gene_id)]
  } else {
    exons$name <- character()
  }
  tcount <- table(transcripts$gene_id)
  ecount <- table(exons$gene_id)
  genes$transcript_count <- as.integer(
    ifelse(is.na(tcount[genes$gene_id]), 0L, tcount[genes$gene_id])
  )
  genes$exon_count <- as.integer(
    ifelse(is.na(ecount[genes$gene_id]), 0L, ecount[genes$gene_id])
  )
  genes$canonical_transcript <- canonical$transcript_id[
    match(genes$gene_id, canonical$gene_id)
  ]
  genes$feature_class <- "gene"
  genes <- genes[
    order(genes$chrom, genes$start, genes$end, genes$gene_id), ,
    drop = FALSE
  ]
  list(
    schema = HANDOFF_FEATURE_CACHE_SCHEMA,
    build = assembly$assembly,
    gff_path = as.character(fs::path_abs(gff)),
    gff_sha256 = hash_file(gff),
    header = assembly$header,
    counts = list(
      genes = nrow(genes), exons = nrow(exons),
      transcripts = nrow(transcripts), dropped_scaffold_rows = dropped
    ),
    genes = genes,
    exons = exons
  )
}

soybean_gff_load <- function(gff, cache_dir, build) {
  if (!handoff_path_exists(gff)) {
    abort_msg("The soybean GFF {.path {gff}} is not present.")
  }
  sha <- hash_file(gff)
  key <- paste(fs::path_abs(gff), sha, build, sep = "|")
  mem <- .handoff_feature_mem
  if (exists(key, envir = mem, inherits = FALSE)) {
    return(get(key, envir = mem, inherits = FALSE))
  }
  cache_path <- soybean_gff_cache_file(cache_dir, build)
  cached <- NULL
  if (cache_present(cache_path)) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) NULL)
    if (!is.list(cached)) cached <- NULL
    if (!is.null(cached) && !identical(cached$schema, HANDOFF_FEATURE_CACHE_SCHEMA)) {
      cached <- NULL
    }
    if (!is.null(cached) && !identical(cached$build, as.character(build))) {
      cached <- NULL
    }
    if (!is.null(cached) && !identical(cached$gff_sha256, sha)) {
      cached <- NULL
    }
  }
  if (is.null(cached)) {
    cached <- soybean_gff_parse(gff, build)
    handoff_atomic_save_rds(cached, cache_path)
  }
  out <- list(
    data = cached,
    cache_path = as.character(fs::path_abs(cache_path)),
    gff_sha256 = sha,
    gff_bytes = as.numeric(file.size(gff))
  )
  assign(key, out, envir = mem)
  out
}

soybean_gene_functions_load <- function(path, cache_dir, build) {
  if (is.null(path) || is.na(path) || !handoff_path_exists(path)) {
    return(NULL)
  }
  sha <- hash_file(path)
  tag <- gsub("[^A-Za-z0-9]+", "-", as.character(build))
  cache_path <- file.path(
    cache_dir, "annotation", paste0("soybean-", tag, "-gene-functions.rds")
  )
  cached <- NULL
  if (cache_present(cache_path)) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) NULL)
    if (!is.list(cached) || !identical(cached$sha256, sha)) {
      cached <- NULL
    }
  }
  if (is.null(cached)) {
    d <- vroom::vroom(
      path,
      col_names = FALSE, col_types = vroom::cols(.default = "c"),
      progress = FALSE, show_col_types = FALSE
    )
    if (ncol(d) < 2L) {
      abort_msg("The gene-functions file {.path {path}} has fewer than two columns.")
    }
    cached <- list(
      schema = "tidymarkers/soybean-gene-functions@1",
      path = as.character(fs::path_abs(path)),
      sha256 = sha,
      functions = tibble::tibble(
        name = as.character(d[[1L]]),
        description = as.character(d[[2L]])
      )
    )
    handoff_atomic_save_rds(cached, cache_path)
  }
  list(
    map = cached$functions, path = cached$path, sha256 = cached$sha256,
    cache_path = as.character(fs::path_abs(cache_path))
  )
}

soybean_locus_annotation <- function(locus_id, chrom, start, end, path) {
  if (is.null(path) || is.na(path) || !handoff_path_exists(path)) {
    return(NULL)
  }
  sha <- hash_file(path)
  tab <- tryCatch(
    readr::read_tsv(
      path,
      show_col_types = FALSE, progress = FALSE,
      col_types = readr::cols(.default = readr::col_character())
    ),
    error = function(e) NULL
  )
  if (is.null(tab) || !nrow(tab)) {
    return(list(
      path = as.character(fs::path_abs(path)), sha256 = sha,
      matched = FALSE, row = NULL
    ))
  }
  idx <- integer()
  if (!is.null(locus_id) && !is.na(locus_id) && nzchar(locus_id)) {
    idx <- which(as.character(tab$locus_id) == as.character(locus_id))
  }
  if (!length(idx) && all(c("chr", "bp") %in% names(tab))) {
    bp <- soybean_int_vector(tab$bp)
    idx <- which(
      as.character(tab$chr) == as.character(chrom) &
        !is.na(bp) & bp >= start & bp <= end
    )
  }
  row <- if (length(idx)) {
    r <- tab[idx[[1L]], , drop = FALSE]
    as.list(r)
  } else {
    NULL
  }
  list(
    path = as.character(fs::path_abs(path)), sha256 = sha,
    matched = !is.null(row), row = row
  )
}

soybean_dossier_lookup <- function(locus_id, dossier_dir) {
  if (is.null(locus_id) || is.na(locus_id) || !nzchar(locus_id)) {
    return(NULL)
  }
  if (is.null(dossier_dir) || !handoff_dir_exists(dossier_dir)) {
    return(NULL)
  }
  path <- file.path(
    dossier_dir, paste0(gsub(":", "-", as.character(locus_id)), ".json")
  )
  if (!handoff_path_exists(path)) {
    return(list(
      path = as.character(fs::path_abs(path)), present = FALSE
    ))
  }
  d <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) NULL
  )
  if (!is.list(d)) {
    return(list(
      path = as.character(fs::path_abs(path)),
      sha256 = hash_file(path), present = TRUE, parsed = FALSE
    ))
  }
  anns <- d$annotations %||% list()
  ann <- if (length(anns)) anns[[1L]] else list()
  lg <- d$linked_genes %||% list()
  gt <- d$gene_tests %||% list()
  gt_ann <- gt$annotation %||% list()
  interval_genes <- as.character(unlist(lg$interval_genes %||% character()))
  list(
    path = as.character(fs::path_abs(path)),
    sha256 = hash_file(path),
    present = TRUE,
    parsed = TRUE,
    annotations = list(
      chrom = as.character(ann$chrom %||% NA_character_),
      bp = soybean_scalar_int(ann$bp %||% NA_integer_),
      overlapping_genes = as.character(unlist(ann$overlapping_genes %||% character())),
      nearest_gene = as.character(ann$nearest_gene %||% NA_character_),
      nearest_gene_distance_bp = soybean_scalar_int(
        ann$nearest_gene_distance_bp %||% NA_integer_
      ),
      feature_class = as.character(ann$feature_class %||% NA_character_),
      assembly = as.character(ann$assembly %||% NA_character_),
      source = as.character(ann$source %||% NA_character_),
      source_version = as.character(ann$source_version %||% NA_character_),
      source_sha256 = as.character(ann$source_sha256 %||% NA_character_)
    ),
    linked_genes = list(
      interval_genes = interval_genes,
      interval_genes_n = length(interval_genes),
      nearest_gene = as.character(lg$nearest_gene %||% NA_character_),
      nearest_gene_distance_bp = soybean_scalar_int(
        lg$nearest_gene_distance_bp %||% NA_integer_
      ),
      annotation_status = as.character(lg$annotation_status %||% NA_character_),
      assembly = as.character(lg$assembly %||% NA_character_),
      gene_source = as.character(lg$gene_source %||% NA_character_)
    ),
    gene_tests = list(
      locus_id = as.character(gt$match$locus_id %||% NA_character_),
      status = as.character(gt_ann$status %||% NA_character_),
      top_gene = as.character(gt_ann$top_gene %||% NA_character_),
      top_p = suppressWarnings(as.numeric(gt_ann$top_p %||% NA_real_)),
      n_genes_tested = soybean_scalar_int(
        gt_ann$n_genes_tested %||% NA_integer_
      )
    )
  )
}

soybean_empty_genes <- function() {
  tibble::tibble(
    chrom = character(), start = integer(), end = integer(),
    strand = character(), gene_id = character(), name = character(),
    description = character(), transcript_count = integer(),
    exon_count = integer(), canonical_transcript = character(),
    feature_class = character()
  )
}

soybean_empty_exons <- function() {
  tibble::tibble(
    transcript_id = character(), gene_id = character(),
    chrom = character(), start = integer(), end = integer(),
    strand = character(), exon_number = integer(), exon_count = integer(),
    parts = character(), name = character()
  )
}

soybean_annotation_features <- function(genes, exons) {
  gene_rows <- tibble::tibble(
    chrom = genes$chrom, start = genes$start, end = genes$end,
    strand = genes$strand, name = genes$name, gene_id = genes$gene_id,
    type = "gene", exon_number = NA_integer_,
    exon_count = genes$exon_count, parts = "gene",
    description = genes$description
  )
  exon_rows <- if (nrow(exons)) {
    tibble::tibble(
      chrom = exons$chrom, start = exons$start, end = exons$end,
      strand = exons$strand, name = exons$name, gene_id = exons$gene_id,
      type = "exon", exon_number = exons$exon_number,
      exon_count = exons$exon_count, parts = exons$parts,
      description = genes$description[match(exons$gene_id, genes$gene_id)]
    )
  } else {
    tibble::tibble(
      chrom = character(), start = integer(), end = integer(),
      strand = character(), name = character(), gene_id = character(),
      type = character(), exon_number = integer(), exon_count = integer(),
      parts = character(), description = character()
    )
  }
  dplyr::bind_rows(gene_rows, exon_rows)
}

#' Real gene/exon annotation for a soybean handoff locus window
#'
#' Reads the Phytozome/JSBBS Wm82.a4.v1 GFF3 already on the server, caches the
#' parsed model under `marker_cache_dir()` (never parses the 18 MB gzip per
#' plot), maps `glyma.Wm82.gnm4.Gm01`..`Gm20` to the handoff numeric
#' chromosomes `1`..`20`, validates the declared assembly and coordinates, and
#' returns the real gene/exon model rows overlapping `[start, end]` with the
#' nearest non-overlapping gene when the window has no overlap.  When the
#' optional locus-annotation table, gene-function descriptions or Merovingen
#' dossier are present, they are cross-checked and their provenance is kept.
#'
#' @param chrom handoff chromosome (`"1"`..`"20"`).
#' @param start,end positive whole window bounds (`start <= end`).
#' @param gff path to the Wm82.a4.v1 GFF3; `NULL` uses the server source or
#'   `TIDYMARKERS_SOY_GFF`.
#' @param cache_dir cache directory; defaults to [marker_cache_dir()].
#' @param build declared assembly expected in the GFF `##annot-version` line.
#' @param locus_id optional field locus id, e.g. `"all:protein_pct:L03"`, used to
#'   match the locus-annotation table and Merovingen dossier.
#' @param extras read/cross-check the locus annotation, gene-functions and
#'   dossier sources when they exist (default `TRUE`).
#' @return a `soybean_annotation` list with `build`, `chrom`, `start`, `end`,
#'   `status`, `reason`, `genes`, `exons`, `features` (plot-ready gene and exon
#'   rows), `nearest_gene`, `locus_annotation`, `dossier`, `crosscheck` and
#'   `sources` provenance.
#' @family annotation
#' @export
soybean_annotation <- function(chrom, start, end, gff = NULL,
                               cache_dir = marker_cache_dir(),
                               build = "Wm82.a4.v1", locus_id = NULL,
                               extras = TRUE) {
  chrom <- check_chrom_name(as.character(chrom))
  start_i <- check_coord(start, "start")
  end_i <- check_coord(end, "end")
  if (start_i > end_i) {
    abort_msg("`start` must not exceed `end`.")
  }
  paths <- soybean_annotation_paths(gff)
  loaded <- soybean_gff_load(paths$gff, cache_dir, build)
  data <- loaded$data
  g <- data$genes[data$genes$chrom == chrom, , drop = FALSE]
  ov <- g[g$start <= end_i & g$end >= start_i, , drop = FALSE]
  exons_all <- data$exons[data$exons$gene_id %in% ov$gene_id, , drop = FALSE]
  nonov <- g[!(g$gene_id %in% ov$gene_id), , drop = FALSE]
  nearest <- NULL
  if (nrow(nonov)) {
    dist <- ifelse(
      nonov$end < start_i, start_i - nonov$end,
      ifelse(nonov$start > end_i, nonov$start - end_i, 0L)
    )
    j <- which.min(dist)
    nearest <- list(
      gene_id = nonov$gene_id[[j]],
      name = nonov$name[[j]],
      chrom = nonov$chrom[[j]],
      start = nonov$start[[j]],
      end = nonov$end[[j]],
      strand = nonov$strand[[j]],
      distance_bp = as.integer(dist[[j]]),
      side = if (nonov$end[[j]] < start_i) {
        "left"
      } else if (nonov$start[[j]] > end_i) {
        "right"
      } else {
        "overlap"
      },
      description = nonov$description[[j]],
      feature_class = nonov$feature_class[[j]]
    )
  }
  status <- if (nrow(ov)) "ok" else "no_gene_in_interval"
  reason <- if (nrow(ov)) {
    "gene models overlap the locus window"
  } else if (!is.null(nearest)) {
    sprintf(
      "no gene model overlaps %s:%d-%d; nearest gene %s (%d bp away)",
      chrom, start_i, end_i, nearest$name, nearest$distance_bp
    )
  } else {
    sprintf(
      "no gene model overlaps %s:%d-%d; no gene models on this chromosome",
      chrom, start_i, end_i
    )
  }
  sources <- list(
    gff = list(
      path = as.character(fs::path_abs(paths$gff)),
      sha256 = loaded$gff_sha256,
      bytes = loaded$gff_bytes,
      build = data$build,
      cache_path = loaded$cache_path,
      counts = data$counts,
      header = data$header
    )
  )
  gene_functions <- NULL
  if (isTRUE(extras)) {
    need_desc <- unique(c(ov$name, nearest$name %||% character()))
    gf <- tryCatch(
      soybean_gene_functions_load(paths$gene_functions, cache_dir, build),
      error = function(e) NULL
    )
    if (!is.null(gf)) {
      gene_functions <- list(
        path = gf$path, sha256 = gf$sha256, cache_path = gf$cache_path,
        used = any(need_desc %in% gf$map$name)
      )
      sources$gene_functions <- gene_functions
      gf_map <- stats::setNames(gf$map$description, gf$map$name)
      fill <- ov$description
      use <- is.na(fill) | !nzchar(fill) | fill == "Unknown protein"
      hit <- gf_map[ov$name]
      can <- use & !is.na(hit) & nzchar(hit)
      if (any(can)) {
        fill[can] <- unname(hit[can])
        ov$description <- fill
      }
      if (!is.null(nearest)) {
        hitn <- unname(gf_map[nearest$name])
        if (!is.na(hitn) && nzchar(hitn)) {
          nearest$description <- hitn
        }
      }
    }
  }
  locus_ann <- NULL
  crosscheck <- NULL
  if (isTRUE(extras)) {
    locus_ann <- tryCatch(
      soybean_locus_annotation(
        locus_id, chrom, start_i, end_i, paths$locus_annotation
      ),
      error = function(e) NULL
    )
    if (!is.null(locus_ann)) {
      sources$locus_annotation <- list(
        path = locus_ann$path, sha256 = locus_ann$sha256,
        matched = locus_ann$matched
      )
    }
  }
  if (!is.null(locus_ann) && locus_ann$matched) {
    row <- locus_ann$row
    tbl_genes <- if (is.null(row$genes) || is.na(row$genes)) {
      character()
    } else {
      strsplit(as.character(row$genes), ";", fixed = TRUE)[[1L]]
    }
    crosscheck <- list(
      matched = TRUE,
      genes_match = setequal(sort(tbl_genes), sort(ov$name)),
      annotation_status_match = identical(
        as.character(row$annotation_status %||% NA_character_), status
      ),
      nearest_gene_match = if (is.null(nearest)) {
        is.na(row$nearest_gene %||% NA_character_)
      } else {
        identical(as.character(row$nearest_gene %||% NA_character_), nearest$name)
      },
      nearest_gene_distance_match = if (is.null(nearest)) {
        is.na(row$nearest_gene_distance_bp %||% NA_character_)
      } else {
        identical(
          as.character(row$nearest_gene_distance_bp %||% NA_character_),
          as.character(nearest$distance_bp)
        )
      }
    )
  } else if (!is.null(locus_ann)) {
    crosscheck <- list(matched = FALSE)
  }
  dossier <- NULL
  if (isTRUE(extras)) {
    dossier <- tryCatch(
      soybean_dossier_lookup(locus_id, paths$dossiers),
      error = function(e) NULL
    )
    if (!is.null(dossier)) {
      sources$dossier <- list(
        path = dossier$path, sha256 = dossier$sha256 %||% NA_character_,
        present = isTRUE(dossier$present), parsed = isTRUE(dossier$parsed)
      )
    }
  }
  genes <- if (nrow(ov)) {
    tibble::tibble(
      chrom = ov$chrom, start = ov$start, end = ov$end,
      strand = ov$strand, gene_id = ov$gene_id, name = ov$name,
      description = ov$description,
      transcript_count = ov$transcript_count,
      exon_count = ov$exon_count,
      canonical_transcript = ov$canonical_transcript,
      feature_class = ov$feature_class
    )
  } else {
    soybean_empty_genes()
  }
  exons <- if (nrow(exons_all)) {
    tibble::tibble(
      transcript_id = exons_all$transcript_id,
      gene_id = exons_all$gene_id,
      chrom = exons_all$chrom, start = exons_all$start, end = exons_all$end,
      strand = exons_all$strand, exon_number = exons_all$exon_number,
      exon_count = exons_all$exon_count, parts = exons_all$parts,
      name = exons_all$name
    )
  } else {
    soybean_empty_exons()
  }
  features <- soybean_annotation_features(genes, exons)
  structure(
    list(
      schema = HANDOFF_FEATURE_SCHEMA,
      build = data$build,
      chrom = chrom,
      start = start_i,
      end = end_i,
      status = status,
      reason = reason,
      genes = genes,
      exons = exons,
      features = features,
      nearest_gene = nearest,
      locus_annotation = locus_ann,
      dossier = dossier,
      crosscheck = crosscheck,
      sources = sources
    ),
    class = c("soybean_annotation", "list")
  )
}

soybean_annotation_fields <- function(ann) {
  empty <- list(
    feature_annotation_status = NA_character_,
    feature_genes = NA_character_,
    feature_nearest_gene = NA_character_,
    feature_nearest_gene_distance_bp = NA_integer_,
    feature_source = NA_character_,
    feature_build = NA_character_,
    feature_annotation_reason = NA_character_
  )
  if (is.null(ann) || !is.list(ann)) {
    return(empty)
  }
  genes <- ann$genes
  gene_names <- if (is.data.frame(genes) && nrow(genes)) {
    paste(as.character(genes$name), collapse = ";")
  } else {
    NA_character_
  }
  ng <- ann$nearest_gene
  out <- list(
    feature_annotation_status = as.character(ann$status %||% NA_character_),
    feature_genes = gene_names,
    feature_nearest_gene = if (is.null(ng)) {
      NA_character_
    } else {
      as.character(ng$name %||% NA_character_)
    },
    feature_nearest_gene_distance_bp = if (is.null(ng)) {
      NA_integer_
    } else {
      as.integer(ng$distance_bp %||% NA_integer_)
    },
    feature_source = as.character(
      ann$sources$gff$path %||% ann$sources %||% NA_character_
    ),
    feature_build = as.character(ann$build %||% NA_character_),
    feature_annotation_reason = as.character(ann$reason %||% NA_character_)
  )
  for (nm in names(empty)) {
    if (is.null(out[[nm]])) out[[nm]] <- empty[[nm]]
  }
  out
}

handoff_attach_features <- function(marker, locus_id = NULL,
                                    cache_dir = marker_cache_dir()) {
  snp <- marker$snp
  if (!is.data.frame(snp) || !nrow(snp)) {
    return(marker)
  }
  chrom <- as.character(snp$chrom[[1L]])
  if (!chrom %in% as.character(1:20)) {
    return(marker)
  }
  pos <- snp$pos[[1L]]
  ann <- tryCatch(
    soybean_annotation(
      chrom = chrom, start = pos, end = pos, cache_dir = cache_dir,
      build = HANDOFF_BUILD, locus_id = locus_id, extras = TRUE
    ),
    error = function(e) NULL
  )
  if (!is.null(ann)) {
    marker$feature_annotation <- ann
  }
  marker
}
