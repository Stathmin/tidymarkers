# =============================================================================
#  marker_bowtie.R  --  a bowtie1 whole-genome scan (Rbowtie), the indexed path
# =============================================================================
#  `specificity_seed()` counts 3'-seed matches with Biostrings and is perfect up
#  to the genome sizes you can hold in RAM; `specificity_blast()` is a heuristic
#  BLAST index.  This is the third indexed option and the one built for large
#  genomes: `Rbowtie::bowtie_build()` writes a compact FM index once, then
#  `Rbowtie::bowtie()` reports *every* genomic location each primer matches.
#  It answers the whole-primer question ("where else would this primer bind?")
#  rather than the 3'-seed question, and the query cost is flat in primer count
#  and in genome size (measured: 0.05 s for 1000 primers against a 30 Mb index).
#
#  Measured against the in-memory two-strand `countPattern()` oracle on TAIR10
#  Chr1 the counts agree at 16, 96, 383, 1000 and 5000 primers, the index costs
#  1.34 bytes per genome base (wheat 16 Gb ~ 21.5 GB), and the build is a
#  one-off.  This is why `specificity_of()` prefers it over the Subread FM index
#  (31.7 bytes/bp, and its BAM carries no mismatch tags to filter on).
#
#  A monolithic index is the lever's limit: wheat is 16 Gb, so one index is about
#  21.5 GB and no single build fits a small host.  `marker_bowtie_index(chroms =)`
#  slices the genome into one index per chromosome, and
#  `specificity_bowtie()` sums the hits over the set.  The wheat build-and-query
#  measurement is still owed: no 16 Gb fixpured reference on this host.
# =============================================================================
#  A primer with more than this many alignments is already far past every
#  specificity threshold (the acceptance bar is >1); capping keeps the SAM parse
#  finite on a 950 Mb genome.  The wheat repeat scan measured 7+ min per
#  chromosome at 1000; five hits answer the same pass/fail question.
BOWTIE_HIT_CAP <- 5L

#' Is the bowtie1 scan available (`Rbowtie`)?
#'
#' @return `TRUE` when the `Rbowtie` package is installed.
#' @family specificity
has_bowtie <- function() {
  requireNamespace("Rbowtie", quietly = TRUE)
}

#' Build a bowtie1 index for a genome (`Rbowtie::bowtie_build`)
#'
#' Writes a compact FM index next to `basename` in one pass.  Idempotent: if
#' `<basename>.1.ebwt` already exists it is reused, so calling this on every run
#' only pays the build cost once.  Attach the returned basename to a
#' `marker_genome` with `marker_genome(..., bowtie_index = <basename>)` to let
#' [specificity_of()] use it, or pass it straight to [specificity_bowtie()].
#'
#' bowtie1 needs a non-empty defline on every sequence; unnamed sequences of an
#' in-memory `DNAStringSet` are named `seq1`, `seq2`, ... on the way out.  A
#' BSgenome-backed `marker_genome` has no FASTA and gets a named error; pass a
#' `BSgenome` itself and its FASTA is written once to a content-keyed temp file.
#'
#' @section Index location:
#' The default `basename` is under `tempdir()`, so a built index is never left
#' on disk by accident: it dies with the session.  That is cheap for a small
#' genome and wrong for wheat, where the index is about 1.4x the FASTA (about
#' 21.5 GB for 16 Gb).  Build once into the cache instead and clean up:
#' `marker_bowtie_index(genome, basename = file.path(marker_cache_dir(), "wheat"))`,
#' then `unlink(Sys.glob(file.path(marker_cache_dir(), "wheat.*")))` when done.
#'
#' @param genome a `marker_genome`, a `DNAStringSet` or a `BSgenome`.
#' @param basename index basename to create (no extension); defaults to a name
#'   under [tempdir()] (see *Index location*).
#' @param threads threads for `bowtie_build()`.
#' @param chroms optional character vector of sequence names (see
#'   [genome_chroms()]).  When given, one index per chromosome is built at
#'   `paste0(basename, "_", chrom)` and a named `marker_bowtie_index_set` is
#'   returned, which [specificity_bowtie()] sums hits over; an existing
#'   per-chromosome index is reused like the whole-genome one.  `NULL` (the
#'   default) builds the one whole-genome index.
#' @return the index basename, for [specificity_bowtie()].  With `chroms`, a
#'   named `marker_bowtie_index_set` of basenames, one per chromosome; subset it
#'   (`idx[c("chr1")]`) to query fewer chromosomes.
#' @examples
#' \dontrun{
#' idx <- marker_bowtie_index(marker_genome("genome.fa"))
#' }
#' @family specificity
#' @export
marker_bowtie_index <- function(genome, basename = fs::path(fs::path_temp(), "marker_bowtie"),
                                threads = 4L, chroms = NULL) {
  threads <- check_worker_count(threads, "threads")
  # the genome check comes first, so without Rbowtie a BSgenome genome still says so
  src <- genome_fasta_source(genome, "marker_bowtie_index")
  genome <- src$genome
  rlang::check_installed("Rbowtie", reason = gettext("for the bowtie genome scan"))
  basename <- as.character(basename)
  if (is.null(chroms)) {
    return(bowtie_index_build(genome, basename, threads))
  }
  if (length(chroms) == 0L) {
    abort_msg(
      "`chroms` must name at least one sequence, or be `NULL` for one whole-genome index."
    )
  }
  bowtie_index_set(genome, basename, as.character(chroms), threads)
}

# bowtie1 needs a non-empty defline on every sequence; unnamed sequences of an
# in-memory set are named `seq1`, `seq2`, ... on the way out
bowtie_name_seqs <- function(gs) {
  nm <- names(gs)
  if (is.null(nm)) nm <- rep("", length(gs))
  blank <- is.na(nm) | !nzchar(nm)
  if (any(blank)) {
    # an empty defline leaves the index with unusable reference names
    nm[blank] <- paste0("seq", which(blank))
    names(gs) <- nm
  }
  gs
}

# one index at `basename`, reusing an existing build (the one-off cost)
bowtie_index_build <- function(genome, basename, threads) {
  if (cache_present(paste0(basename, ".1.ebwt"))) {
    cli::cli_alert_info(gettext("Reusing the existing bowtie index at {.path {basename}}."))
    return(basename)
  }
  fasta <- if (inherits(genome, "marker_genome")) {
    genome$path
  } else {
    p <- paste0(basename, ".fa")
    fs::dir_create(fs::path_dir(p))
    declared_path(p)
    Biostrings::writeXStringSet(bowtie_name_seqs(genome), p)
    p
  }
  bowtie_build_fasta(fasta, basename, threads)
}

# the build half, separated so a per-chromosome shard can index the one-sequence
# FASTA it just wrote instead of writing the sequence a second time
bowtie_build_fasta <- function(fasta, basename, threads) {
  declared_index(basename, c(
    ".1.ebwt", ".2.ebwt", ".3.ebwt", ".4.ebwt", ".rev.1.ebwt", ".rev.2.ebwt"
  ))
  cli::cli_alert_info(gettext("Building a bowtie index at {.path {basename}} (one-off)."))
  # bowtie_build reports progress on stdout with no quiet switch
  invisible(utils::capture.output(
    Rbowtie::bowtie_build(
      fasta,
      outdir = fs::path_dir(basename),
      prefix = fs::path_file(basename),
      force = TRUE, strict = FALSE, threads = threads
    )
  ))
  basename
}

# one index per chromosome, so no single build has to hold the whole genome.
# Each chromosome is read on its own (`index_chrom_seq()`), written as a
# one-sequence FASTA and removed after the build: peak disc is one chromosome
# plus its index, peak memory one chromosome.
bowtie_index_set <- function(genome, basename, chroms, threads) {
  # `seqnames` maps the requested name to the FASTA defline (`chrom_map`)
  defline <- if (inherits(genome, "marker_genome")) genome$seqnames else rlang::set_names(names(genome))
  unknown <- chroms[is.na(match(chroms, names(defline)))]
  if (length(unknown) > 0L) {
    abort_msg(
      "{.arg chroms} asks for sequence{?s} {.val {unknown}}, which {.arg genome} does not have.",
      i = "Available: {.val {names(defline)}}."
    )
  }
  bases <- rlang::set_names(paste0(basename, "_", chroms), chroms)
  for (chr in chroms) {
    if (cache_present(paste0(bases[[chr]], ".1.ebwt"))) {
      cli::cli_alert_info(gettext("Reusing the existing bowtie index at {.path {bases[[chr]]}}."))
      next
    }
    fa <- paste0(bases[[chr]], ".fa")
    index_write_chrom_fasta(index_chrom_seq(genome, chr), chr, fa)
    bowtie_build_fasta(fa, bases[[chr]], threads)
    unlink(fa)
  }
  structure(bases, class = c("marker_bowtie_index_set", "character"), chroms = chroms)
}

#' Count genome hits of whole primers with a bowtie1 index (`Rbowtie`)
#'
#' Maps each primer to the index with `Rbowtie::bowtie()` (`a = TRUE` when the
#' count is uncapped; `k = max_hits` otherwise) and counts its alignments.  This
#' is the index-based counterpart of [specificity_seed()]: a *whole-primer* scan
#' of both strands, not the 3'-seed scan.  Unaligned reads (`FLAG 4`) are
#' dropped, so an absent primer reports `0`; the count includes the
#' reverse-complement strand.
#'
#' @param primers named character vector of oligos (5'->3').
#' @param index index basename from [marker_bowtie_index()], or the
#'   per-chromosome set it returns (any vector of two or more basenames).  With a
#'   set, every index is queried and the hits are summed per primer, so a
#'   chromosome that lacks a primer contributes `0`.
#' @param max_mismatches mismatches tolerated over the whole primer (bowtie1
#'   allows at most 3).
#' @param nthreads threads for `Rbowtie::bowtie()`.
#' @param max_hits cap on alignments read per primer (default 5).  A cap
#'   hit is already far above any specificity threshold; set `Inf` to read
#'   every alignment at the cost of a long SAM parse on a large genome.
#' @return tibble `primer`, `seed` (the primer itself) and `hits` (both-strand
#'   genome-wide alignment count; more than one = a potential off-target), plus
#'   `engine` (`"Rbowtie"`) and an `engine_stamp` attribute.  Hits are summed
#'   over every index in `index`, so a per-chromosome set gives the whole-genome
#'   count in one row per primer.
#' @family specificity
specificity_bowtie <- function(primers, index, max_mismatches = 0L, nthreads = 4L,
                               max_hits = BOWTIE_HIT_CAP) {
  nthreads <- check_worker_count(nthreads, "nthreads")
  rlang::check_installed("Rbowtie", reason = gettext("for the bowtie genome scan"))
  max_mismatches <- check_scan_radius(max_mismatches, "max_mismatches")
  if (max_mismatches > 3L) {
    abort_msg("bowtie1 allows at most 3 mismatches (`max_mismatches` is {max_mismatches}).")
  }
  # `as.character()` drops the set's names but keeps its length, which is the
  # only thing a set is told by: two or more basenames are summed
  index <- as.character(index)
  hits <- if (length(index) > 1L) {
    workers <- bowtie_index_workers(length(index))
    rows <- if (workers > 1L) {
      parallel::mclapply(unname(index), function(one) {
        bowtie_primer_hits(primers, one, max_mismatches, 1L, max_hits)
      }, mc.cores = workers, mc.preschedule = FALSE)
    } else {
      lapply(unname(index), function(one) {
        bowtie_primer_hits(primers, one, max_mismatches, nthreads, max_hits)
      })
    }
    Reduce(`+`, rows)
  } else {
    bowtie_primer_hits(primers, index, max_mismatches, nthreads, max_hits)
  }
  marker_with_engine(
    tibble::tibble(primer = names(primers), seed = as.character(primers), hits = hits),
    "Rbowtie"
  )
}


# one index queried, as integer hits in `primers` order.  `-k` caps the SAM
# lines per primer: a count above the cap is already far past any specificity
# threshold, and reading every alignment of a low-complexity primer is what
# made the 950 Mb soybean scan CPU-bound in R.
bowtie_primer_hits <- function(primers, index, max_mismatches, nthreads,
                               max_hits = BOWTIE_HIT_CAP) {
  td <- as.character(withr::local_tempdir())
  reads <- file.path(td, "reads.fa")
  sam <- file.path(td, "hits.sam")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(rlang::set_names(as.character(primers), names(primers))), reads
  )
  # `Inf` means every hit; a finite cap is a whole count, never a fraction
  # Rbowtie would truncate.
  if (is.finite(max_hits) && !is_whole_number(max_hits, min = 1L)) {
    abort_msg(gettextf("`max_hits` must be a whole positive count or Inf, not %s.", max_hits))
  }
  # bowtie prints its summary to stdout with no quiet switch
  invisible(utils::capture.output(
    do.call(
      Rbowtie::bowtie,
      c(
        list(
          sequences = reads, index = index,
          f = TRUE, v = max_mismatches, a = !is.finite(max_hits),
          y = TRUE, S = TRUE,
          p = nthreads, type = "single", outfile = sam, force = TRUE
        ),
        if (is.finite(max_hits)) list(k = as.integer(max_hits))
      )
    )
  ))
  lines <- readLines(sam, warn = FALSE)
  lines <- lines[!startsWith(lines, "@")]
  cnt <- if (length(lines) == 0L) {
    integer(0)
  } else {
    fields <- strsplit(lines, "\t", fixed = TRUE)
    qname <- vapply(fields, `[`, character(1), 1L)
    flag <- as.integer(vapply(fields, `[`, character(1), 2L))
    # an unaligned read still appears in SAM with FLAG 4; counting it would
    # report an absent primer as one hit
    table(qname[bitwAnd(flag, 4L) == 0L])
  }
  hits <- as.integer(cnt[names(primers)])
  hits[is.na(hits)] <- 0L
  hits
}

# Positions of every exact/near match, in the same nested shape
# `pattern_hits_batch()` returns.  The sequence scan is the fallback for a
# genome without an index and for IUPAC patterns; with an index this is the
# whole-genome screen, not a seed prefilter.
pattern_hits_bowtie <- function(patterns, genome, max_mismatch = 0L, nthreads = 4L,
                                max_hits = BOWTIE_HIT_CAP) {
  max_mismatch <- check_scan_radius(max_mismatch, "max_mismatch")
  if (max_mismatch > 3L) {
    abort_msg("bowtie1 allows at most 3 mismatches (`max_mismatch` is {max_mismatch}).")
  }
  nthreads <- check_worker_count(nthreads, "nthreads")
  pats <- unique(as.character(patterns))
  chroms <- genome_chroms(genome)
  # one empty range shared by every empty cell: constructing an `IRanges` per
  # (pattern, chromosome) is a validity check each, and a 39-pattern pool over
  # 21 chromosomes built 1638 of them for nothing
  empty <- IRanges::IRanges()
  fresh <- function() stats::setNames(rep(list(empty), length(chroms)), chroms)
  out <- stats::setNames(lapply(pats, function(p) fresh()), pats)
  idx <- genome$bowtie_index
  if (is.null(idx) || !length(pats)) {
    return(out)
  }
  # The same primer at the same radius is asked again by the next screen of the
  # locus (the leading batch, then the widened survivor batch), and each answer
  # is a whole per-chromosome set of index loads.  Cache the per-pattern answer,
  # keyed by the index set and the radius.  A pathological hit count is not
  # cached: the entry would cost more memory than the rescan.
  idx_sig <- paste0(as.character(idx), collapse = "|")
  cache <- .marker_state$pattern_hits
  key_of <- function(p) paste(idx_sig, max_mismatch, max_hits, p, sep = "\r")
  cached <- stats::setNames(
    lapply(pats, function(p) get0(key_of(p), envir = cache, inherits = FALSE)),
    pats
  )
  out <- stats::setNames(lapply(pats, function(p) {
    if (!is.null(cached[[p]])) {
      return(cached[[p]])
    }
    fresh()
  }), pats)
  miss <- pats[vapply(cached, is.null, logical(1))]
  if (!length(miss)) {
    return(out)
  }
  pats <- miss
  rlang::check_installed("Rbowtie", reason = gettext("for the bowtie genome scan"))
  # A per-chromosome set is 21 index loads of ~0.75 GB each; the loads are
  # independent files, so a bounded fork pool cuts the wall time of one scan
  # without changing a single hit (measured, see
  # docs/metrics/t-pcr-gate-perf-2026-12-08.md).  One thread per child: the
  # parallelism is across indexes, not inside one query.
  idx_chr <- as.character(idx)
  labels <- names(idx) %||% attr(idx, "chroms")
  if (is.null(labels) && length(idx_chr) > 1L) {
    labels <- chroms[seq_along(idx_chr)]
  }
  queries <- lapply(seq_along(idx_chr), function(i) {
    list(index = idx_chr[[i]], label = if (length(idx_chr) > 1L) labels[[i]] else NULL)
  })
  workers <- bowtie_index_workers(length(queries))
  td <- as.character(withr::local_tempdir())
  fa <- file.path(td, "patterns.fa")
  ids <- paste0("p", seq_along(pats))
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(rlang::set_names(pats, ids)), fa
  )
  query_one <- function(q) {
    sam <- tempfile(tmpdir = td, fileext = ".sam")
    args <- list(
      sequences = fa, index = q$index,
      f = TRUE, v = max_mismatch, a = !is.finite(max_hits),
      y = TRUE, S = TRUE, p = 1L, type = "single",
      norc = TRUE, outfile = sam, force = TRUE
    )
    if (is.finite(max_hits)) {
      args$k <- max_hits
    }
    invisible(utils::capture.output(do.call(Rbowtie::bowtie, args)))
    lines <- readLines(sam, warn = FALSE)
    lines <- lines[!startsWith(lines, "@")]
    if (!length(lines)) {
      return(list())
    }
    fields <- strsplit(lines, "\t", fixed = TRUE)
    flag <- as.integer(vapply(fields, `[`, character(1), 2L))
    rows <- data.frame(
      qname = vapply(fields, `[`, character(1), 1L),
      rname = vapply(fields, `[`, character(1), 3L),
      pos = as.integer(vapply(fields, `[`, character(1), 4L)),
      stringsAsFactors = FALSE
    )
    # an unaligned read still appears in SAM with FLAG 4 and POS 0; a POS-0
    # range is not a hit (and scanFa rejects it as "start 0")
    rows[bitwAnd(flag, 4L) == 0L, , drop = FALSE]
  }
  # `mclapply` forks: the 16 Gb genome is copy-on-write, so this does not
  # duplicate it, and the child only writes its own SAM
  sams <- if (workers > 1L) {
    parallel::mclapply(queries, query_one, mc.cores = workers, mc.preschedule = FALSE)
  } else {
    lapply(queries, query_one)
  }
  for (i in seq_along(sams)) {
    rows <- sams[[i]]
    if (inherits(rows, "try-error") || is.null(rows)) {
      # a failed index query is not "no hits": that would silently pass a
      # specificity gate
      abort_msg(
        "The bowtie query of index {.path {queries[[i]]$index}} failed: {conditionMessage(attr(rows, 'condition'))}."
      )
    }
    if (!is.data.frame(rows) || !nrow(rows)) next
    label <- queries[[i]]$label
    # a monolithic index reports the raw defline; the result is keyed by the
    # normalized chromosome of `genome_chroms()`
    ch <- rep(NA_character_, nrow(rows))
    ch[] <- if (is.null(label)) {
      raw <- sub("[[:space:]].*$", "", as.character(genome$seqnames))
      names(genome$seqnames)[match(rows$rname, raw)]
    } else {
      label
    }
    keep <- !is.na(ch) & !is.na(rows$pos)
    if (any(keep)) {
      # One `IRanges` per (pattern, chromosome) built from that cell's starts:
      # appending hit by hit is quadratic in a repetitive primer's hit count
      # and paid 438 of the 808 s a repetitive-primer locus took (54%; with the
      # 244 s of per-cell empties, 84% — see
      # docs/metrics/t-pcr-tail-audit-2026-12-08.md).  `split()` keeps the SAM
      # row order inside a cell, so the ranges are the ones the append loop
      # produced, in the same order.
      pat_of <- pats[as.integer(sub("^p", "", rows$qname[keep]))]
      ch_of <- ch[keep]
      pos_of <- rows$pos[keep]
      cells <- split(seq_along(pos_of), paste(pat_of, ch_of, sep = "\r"))
      for (ids in cells) {
        p <- pat_of[ids[[1L]]]
        out[[p]][[ch_of[ids[[1L]]]]] <- IRanges::IRanges(pos_of[ids], width = nchar(p))
      }
    }
  }
  hits_n <- sum(vapply(pats, function(p) {
    sum(vapply(out[[p]], length, integer(1)))
  }, integer(1)))
  if (hits_n <= HIT_CACHE_MAX) {
    keys <- ls(cache, all.names = TRUE)
    if (length(keys) >= HIT_CACHE_SLOTS) {
      rm(list = keys[seq_len(length(keys) %/% 2L)], envir = cache)
    }
    for (p in pats) {
      assign(key_of(p), out[[p]], envir = cache)
    }
  }
  out
}

# How many per-chromosome index queries to run at once.  Four is the knee on
# this host: page-cache reads of 0.75 GB index files are memory-bandwidth bound,
# and more workers start to compete with the pairing step.  `1` keeps the old
# serial behaviour (and is what a non-forking platform gets).
bowtie_index_workers <- function(n, workers = getOption("tidymarkers.bowtie_workers")) {
  if (is.null(workers)) {
    env <- Sys.getenv("TIDYMARKERS_BOWTIE_WORKERS", "")
    workers <- if (nzchar(env)) suppressWarnings(as.integer(env)) else 4L
  }
  if (!is.numeric(workers) || length(workers) != 1L || is.na(workers) || workers < 1L) {
    workers <- 4L
  }
  # `R CMD check` sets `_R_CHECK_LIMIT_CORES_` and `parallel::mclapply()`
  # refuses more than two children under it, so a check run must not turn the
  # parallel scan into an error.
  limit <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
  if (nzchar(limit) && limit != "false") {
    workers <- min(workers, 2L)
  }
  if (.Platform$OS.type != "unix") {
    return(1L)
  }
  as.integer(max(1L, min(workers, n)))
}
