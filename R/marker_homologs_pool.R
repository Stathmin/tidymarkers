# =============================================================================
#  marker_homologs_pool.R  --  one pooled homolog search for many targets
# =============================================================================
#  The handoff acceptance layer screens all unique active target windows in one
#  BLAST+ (or minimap2) pass over the cached genome database.  This file owns
#  the shared query/parse helpers; `competitive_homologs()` is the one-target
#  wrapper over the same engine code and `competitive_homologs_pool()` returns
#  target-scoped `homolog_set`s plus the parsed raw alignment table.

homolog_keep_genome_chroms <- function(fit, genome) {
  if (!nrow(fit)) {
    return(fit)
  }
  fit[fit$chrom %in% genome_chroms(genome), , drop = FALSE]
}

homolog_empty_fit <- function() {
  tibble::tibble(
    target_id = character(), homolog_id = character(), chrom = character(),
    start = integer(), end = integer(), strand = character(),
    identity = numeric(), source = character(), build = character(),
    sequence = character(), n_ins = integer(), n_del = integer(),
    indel_positions = list()
  )
}

homolog_blast_parse <- function(out, genome, query_map = NULL) {
  if (!length(out)) {
    return(homolog_empty_fit())
  }
  f <- strsplit(out, "\t", fixed = TRUE)
  f <- f[lengths(f) >= 14L]
  if (!length(f)) {
    return(homolog_empty_fit())
  }
  sstart <- as.integer(vapply(f, `[[`, character(1), 9L))
  send <- as.integer(vapply(f, `[[`, character(1), 10L))
  ops <- lapply(f, function(row) blast_gap_ops(row[[13L]], row[[14L]]))
  qid <- vapply(f, `[[`, character(1), 1L)
  if (!is.null(query_map)) {
    mapped <- unname(query_map[qid])
    qid <- ifelse(is.na(mapped), qid, mapped)
  }
  fit <- tibble::tibble(
    target_id = qid,
    homolog_id = NA_character_,
    chrom = genome_chrom_names(genome, vapply(f, `[[`, character(1), 2L)),
    start = pmin(sstart, send), end = pmax(sstart, send),
    strand = ifelse(sstart <= send, "+", "-"),
    identity = as.numeric(vapply(f, `[[`, character(1), 3L)) / 100,
    source = "blast", build = index_genome_build(genome),
    sequence = NA_character_,
    n_ins = vapply(ops, `[[`, integer(1), "n_ins"),
    n_del = vapply(ops, `[[`, integer(1), "n_del"),
    indel_positions = lapply(ops, `[[`, "positions")
  )
  homolog_keep_genome_chroms(fit, genome)
}

homolog_blast_execute <- function(seqs, genome, max_homologs) {
  db <- index_attached(genome, "blast_db")
  if (is.null(db)) {
    db <- marker_blast_index(genome)
  }
  target_fa <- tempfile(fileext = ".fa")
  on.exit(unlink(target_fa), add = TRUE)
  declared_path(target_fa)
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(seqs), target_fa
  )
  out <- system2(
    "blastn",
    c(
      "-task", "blastn", "-query", shQuote(target_fa), "-db", shQuote(db),
      "-outfmt", shQuote(paste(
        "6 qseqid sseqid pident length mismatch gapopen qstart qend",
        "sstart send evalue bitscore qseq sseq"
      )),
      "-evalue", "1e-5", "-max_target_seqs", as.character(max_homologs * 4L),
      "-num_threads", as.character(blast_threads())
    ),
    stdout = TRUE, stderr = FALSE
  )
  out
}

homolog_minimap2_parse <- function(out, genome, query_map = NULL) {
  empty <- tibble::tibble(
    target_id = character(), homolog_id = character(), chrom = character(),
    start = integer(), end = integer(), strand = character(),
    identity = numeric(), source = character(), build = character(),
    sequence = character()
  )
  if (!length(out)) {
    return(empty)
  }
  f <- strsplit(out, "\t", fixed = TRUE)
  f <- f[lengths(f) >= 12L]
  if (!length(f)) {
    return(empty)
  }
  nmatch <- as.integer(vapply(f, `[[`, character(1), 10L))
  alen <- as.integer(vapply(f, `[[`, character(1), 11L))
  tstart <- as.integer(vapply(f, `[[`, character(1), 8L))
  tend <- as.integer(vapply(f, `[[`, character(1), 9L))
  ok <- !is.na(alen) & alen > 0L
  qid <- vapply(f, `[[`, character(1), 1L)[ok]
  if (!is.null(query_map)) {
    mapped <- unname(query_map[qid])
    qid <- ifelse(is.na(mapped), qid, mapped)
  }
  fit <- tibble::tibble(
    target_id = qid,
    homolog_id = NA_character_,
    chrom = genome_chrom_names(genome, vapply(f, `[[`, character(1), 6L)[ok]),
    start = tstart[ok] + 1L, end = tend[ok],
    strand = vapply(f, `[[`, character(1), 5L)[ok],
    identity = nmatch[ok] / alen[ok],
    source = "minimap2", build = index_genome_build(genome),
    sequence = NA_character_
  )
  homolog_keep_genome_chroms(fit, genome)
}

homolog_minimap2_execute <- function(seqs, genome, threads = 1L) {
  genome_fa <- homolog_genome_fasta(genome)
  target_fa <- tempfile(fileext = ".fa")
  on.exit(unlink(target_fa), add = TRUE)
  declared_path(target_fa)
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(seqs), target_fa
  )
  ref <- homolog_mmi_index(genome)
  system2(
    "minimap2",
    c(
      "-c", "-x", "asm10", "-t", as.character(threads),
      shQuote(if (is.null(ref)) genome_fa else ref), shQuote(target_fa)
    ),
    stdout = TRUE, stderr = FALSE
  )
}

homolog_normalise_pool <- function(targets, genome) {
  if (!is.data.frame(targets) || !nrow(targets)) {
    abort_msg("`targets` must be a non-empty data frame with chrom/start/end.")
  }
  need_cols(targets, c("chrom", "start", "end"), arg = "targets")
  ids <- if ("target_id" %in% names(targets)) {
    as.character(targets$target_id)
  } else {
    as.character(seq_len(nrow(targets)))
  }
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) > 0L) {
    abort_msg("`targets$target_id` must be unique, non-blank ids.")
  }
  rows <- lapply(seq_len(nrow(targets)), function(i) {
    one <- normalise_homolog_target(
      tibble::tibble(
        chrom = as.character(targets$chrom[[i]]),
        start = targets$start[[i]], end = targets$end[[i]]
      ),
      genome
    )
    one$target_id <- ids[[i]]
    one
  })
  out <- dplyr::bind_rows(rows)
  out[, c("target_id", "chrom", "start", "end", "length")]
}

homolog_query_set <- function(targets, genome) {
  seqs <- vapply(seq_len(nrow(targets)), function(i) {
    as.character(genome_seq(
      genome, targets$chrom[[i]], targets$start[[i]], targets$end[[i]]
    ))
  }, character(1))
  stats::setNames(seqs, paste0("q", seq_len(nrow(targets))))
}

homolog_finish_sets <- function(raw, targets, genome, min_identity, max_homologs,
                                method) {
  ids <- as.character(targets$target_id)
  sets <- stats::setNames(vector("list", length(ids)), ids)
  for (i in seq_along(ids)) {
    id <- ids[[i]]
    one_target <- tibble::tibble(
      chrom = targets$chrom[[i]], start = targets$start[[i]],
      end = targets$end[[i]]
    )
    fit <- if (nrow(raw)) {
      raw[raw$target_id == id, setdiff(names(raw), "target_id"), drop = FALSE]
    } else {
      empty_homologs()
    }
    if (!nrow(fit)) {
      set <- empty_homologs()
      attr(set, "method") <- method
    } else {
      set <- homolog_dedup(fit, one_target, genome, min_identity, max_homologs)
      attr(set, "method") <- method
    }
    attr(set, "target") <- one_target
    class(set) <- c("homolog_set", class(set))
    sets[[id]] <- set
  }
  sets
}

#' Pooled competitive homolog search for many target windows
#'
#' Runs one BLAST+ query (or one minimap2 pass, or the k-mer fallback) over all
#' target windows, parses the hit table once and splits it back into
#' target-scoped `homolog_set` objects with the same provenance as
#' [competitive_homologs()].  The parsed raw alignment table is returned too so
#' a caller can cache both the raw and per-target results.
#' @keywords internal
#' @noRd
competitive_homologs_pool <- function(targets, genome, max_homologs = 50L,
                                      min_identity = 0.9,
                                      method = c("minimap2", "blast", "kmer")) {
  method <- match.arg(method)
  targets <- homolog_normalise_pool(targets, genome)
  max_homologs <- check_homolog_count(max_homologs)
  bad_identity <- length(min_identity) != 1L || !is.numeric(min_identity) ||
    is.na(min_identity) || min_identity < 0 || min_identity > 1
  if (bad_identity) {
    abort_msg("`min_identity` must be one number in [0, 1]; got {format(min_identity)}.")
  }
  available <- switch(method,
    minimap2 = has_homolog_binary("minimap2"),
    blast = has_homolog_binary("blastn"),
    kmer = TRUE
  )
  if (!available) {
    warn_msg("`{method}` is not installed; falling back to the k-mer engine.")
    method <- "kmer"
  }
  ids <- as.character(targets$target_id)
  qids <- paste0("q", seq_along(ids))
  map <- stats::setNames(ids, qids)
  raw <- if (identical(method, "blast")) {
    out <- homolog_blast_execute(
      homolog_query_set(targets, genome), genome, max_homologs
    )
    homolog_blast_parse(out, genome, query_map = map)
  } else if (identical(method, "minimap2")) {
    out <- homolog_minimap2_execute(
      homolog_query_set(targets, genome), genome,
      threads = blast_threads()
    )
    homolog_minimap2_parse(out, genome, query_map = map) |>
      dplyr::mutate(n_ins = 0L, n_del = 0L, indel_positions = lapply(seq_len(dplyr::n()), function(i) integer())) |>
      dplyr::select(
        "target_id", "homolog_id", "chrom", "start", "end", "strand",
        "identity", "source", "build", "sequence", "n_ins", "n_del",
        "indel_positions"
      )
  } else {
    parts <- lapply(seq_len(nrow(targets)), function(i) {
      fitted <- homolog_kmer(
        tibble::tibble(
          chrom = targets$chrom[[i]], start = targets$start[[i]],
          end = targets$end[[i]]
        ),
        genome
      )
      if (nrow(fitted)) fitted$target_id <- targets$target_id[[i]]
      fitted
    })
    parts <- Filter(function(x) is.data.frame(x) && nrow(x), parts)
    if (!length(parts)) {
      homolog_empty_fit()
    } else {
      dplyr::bind_rows(lapply(parts, function(x) {
        if (!"n_ins" %in% names(x)) x$n_ins <- 0L
        if (!"n_del" %in% names(x)) x$n_del <- 0L
        if (!"indel_positions" %in% names(x)) x$indel_positions <- rep(list(integer()), nrow(x))
        x
      }))
    }
  }
  if (!nrow(raw)) {
    raw <- homolog_empty_fit()
  }
  sets <- homolog_finish_sets(
    raw, targets, genome, min_identity, max_homologs, method
  )
  list(
    sets = sets,
    raw_hits = raw,
    method = method,
    requested_method = method,
    min_identity = min_identity,
    max_homologs = max_homologs,
    targets = targets,
    n_queries = nrow(targets),
    counters = list(
      queries = nrow(targets),
      blast_calls = as.integer(identical(method, "blast")),
      minimap2_calls = as.integer(identical(method, "minimap2")),
      kmer_calls = as.integer(identical(method, "kmer") * nrow(targets))
    )
  )
}
