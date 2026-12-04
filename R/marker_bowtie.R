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
#' @examples
#' has_bowtie()
#' @family specificity
#' @export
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
#' @examples
#' \dontrun{
#' idx <- marker_bowtie_index(marker_genome("genome.fa"))
#' specificity_bowtie(c(AS = "ACGTACGTACGTACGT"), idx)
#' }
#' @family specificity
#' @export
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
    rows <- lapply(unname(index), function(one) {
      bowtie_primer_hits(primers, one, max_mismatches, nthreads, max_hits)
    })
    Reduce(`+`, rows)
  } else {
    bowtie_primer_hits(primers, index, max_mismatches, nthreads, max_hits)
  }
  marker_with_engine(
    tibble::tibble(primer = names(primers), seed = as.character(primers), hits = hits),
    "Rbowtie"
  )
}

# The positional half of the index: the batch scan asks "where", not "how
# many".  `pattern_hits_batch()` reads a whole chromosome per locus with
# Biostrings (14.7 Gb for wheat, >32 min per Omsk locus); the same exact hits
# are one bowtie query per index shard, and the answer is the `IRanges` list
# `pattern_hits_batch()` promises.  Only the exact radius is indexed: bowtie's
# `-v` aligns a read against the index, so a mismatch radius would have to be
# re-derived from SAM tags, while exactness is what the design screens use.
BOWTIE_VARIANT_CAP <- 64L

# IUPAC pattern -> its concrete sequences, or NULL when it cannot be expanded
# cheaply (unknown code, or more variants than the cap).  A degenerate primer
# is a small Cartesian product, so the cap is a guard against `NNNN...`, not a
# limit a real assay hits.
pattern_variants <- function(pattern, cap = BOWTIE_VARIANT_CAP) {
  chars <- strsplit(toupper(pattern), "", fixed = TRUE)[[1L]]
  if (!length(chars)) {
    return(NULL)
  }
  bases <- lapply(chars, function(ch) {
    hit <- Biostrings::IUPAC_CODE_MAP[[ch]]
    if (is.null(hit)) NULL else strsplit(hit, "", fixed = TRUE)[[1L]]
  })
  if (any(vapply(bases, is.null, logical(1)))) {
    return(NULL)
  }
  n <- prod(lengths(bases))
  if (!is.finite(n) || n > cap) {
    return(NULL)
  }
  grid <- expand.grid(bases, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  apply(grid, 1L, paste0, collapse = "")
}

# The positional cache: one design asks for the same primer in the AS screen,
# in the pooled PCR and in the final assay, and every answer costs one pass over
# all 21 wheat shards (about 20 GB of index read).  Exact hits are a pure
# function of genome path + pattern, so the first pass is kept and later batches
# query only the primers they have not seen.  A low-complexity primer with more
# than `HIT_CACHE_MAX` hits is not cached: the entry would cost more than the
# rescan, the same rule `exact_pattern_hits()` uses.
BATCH_CACHE_SLOTS <- 512L

batch_hits_key <- function(genome, pattern) {
  paste(genome$path, pattern, sep = "\r")
}

# the index a batch can use, or NULL for the Biostrings path
batch_bowtie_index <- function(genome, max_mismatch) {
  if (max_mismatch != 0L || !inherits(genome, "marker_genome")) {
    return(NULL)
  }
  index <- genome$bowtie_index
  if (is.null(index) || !length(index) || !has_bowtie()) {
    return(NULL)
  }
  index
}

#' Exact plus-strand hit positions from a bowtie1 index
#'
#' The positional counterpart of [specificity_bowtie()], and the indexed branch
#' of `pattern_hits_batch()`: every concrete variant of an IUPAC pattern is
#' queried once, the SAM is read for coordinates, and only plus-strand
#' alignments are kept (the callers pass a reverse complement when they mean the
#' other strand, exactly as the Biostrings path does).
#' @param patterns plus-strand patterns (IUPAC-aware).
#' @param genome `marker_genome` carrying the `seqnames` map.
#' @param index basename or `marker_bowtie_index_set` from
#'   [marker_bowtie_index()].
#' @return the `pattern_hits_batch()` shape, or `NULL` when a pattern cannot be
#'   expanded (the caller then takes the Biostrings path).
#' @keywords internal
#' @noRd
bowtie_pattern_hits <- function(patterns, genome, index) {
  pats <- unique(patterns)
  chroms <- genome_chroms(genome)
  variants <- lapply(pats, pattern_variants)
  if (any(vapply(variants, is.null, logical(1)))) {
    return(NULL)
  }
  qseq <- unlist(variants, use.names = FALSE)
  if (length(qseq) > 1024L) {
    return(NULL)
  }
  pid <- rep(seq_along(pats), lengths(variants))
  qname <- paste0("p", pid, "_", seq_along(qseq))
  td <- as.character(withr::local_tempdir())
  reads <- file.path(td, "patterns.fa")
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(rlang::set_names(qseq, qname)), reads
  )
  # a monolithic index names a chromosome by its raw defline; a shard is named
  # by the normalized chromosome, so its own name wins
  raw <- sub("[[:space:]].*$", "", as.character(genome$seqnames))
  chrom_of <- rlang::set_names(names(genome$seqnames), raw)
  idx <- as.character(index)
  shard <- names(index)
  rec <- lapply(seq_along(idx), function(i) {
    sam <- file.path(td, paste0("hits", i, ".sam"))
    invisible(utils::capture.output(
      Rbowtie::bowtie(
        sequences = reads, index = idx[[i]], f = TRUE, v = 0L,
        a = TRUE, y = TRUE, S = TRUE, p = 1L, type = "single",
        outfile = sam, force = TRUE
      )
    ))
    lines <- readLines(sam, warn = FALSE)
    lines <- lines[!startsWith(lines, "@")]
    if (!length(lines)) {
      return(NULL)
    }
    fields <- strsplit(lines, "\t", fixed = TRUE)
    qn <- vapply(fields, `[`, character(1), 1L)
    flag <- as.integer(vapply(fields, `[`, character(1), 2L))
    rn <- vapply(fields, `[`, character(1), 3L)
    pos <- as.integer(vapply(fields, `[`, character(1), 4L))
    # unmapped reads and the reverse strand are not hits of a plus-strand
    # pattern (the existing `specificity_bowtie()` count keeps both; a
    # coordinate table cannot, or every primer would duplicate itself)
    keep <- bitwAnd(flag, 4L) == 0L & bitwAnd(flag, 16L) == 0L
    if (!any(keep)) {
      return(NULL)
    }
    chrom <- if (is.null(shard)) unname(chrom_of[rn[keep]]) else rep(shard[[i]], sum(keep))
    qi <- as.integer(sub("^p[0-9]+_", "", qn[keep]))
    data.frame(
      pid = pid[qi], chrom = chrom, start = pos[keep],
      width = nchar(qseq[qi]), stringsAsFactors = FALSE
    )
  })
  rec <- do.call(rbind, rec)
  out <- stats::setNames(
    lapply(pats, function(p) stats::setNames(lapply(chroms, function(ch) IRanges::IRanges()), chroms)),
    pats
  )
  if (!is.null(rec) && nrow(rec)) {
    rec <- unique(rec[!is.na(rec$chrom), , drop = FALSE])
    for (i in unique(rec$pid)) {
      one <- rec[rec$pid == i, , drop = FALSE]
      for (ch in unique(one$chrom)) {
        s <- sort(unique(one$start[one$chrom == ch]))
        out[[pats[[i]]]][[ch]] <- IRanges::IRanges(s, width = nchar(pats[[i]]))
      }
    }
  }
  out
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
