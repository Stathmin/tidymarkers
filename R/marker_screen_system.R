# =============================================================================
#  marker_screen_system.R  --  one genome screen for a whole system
# =============================================================================
#  The cheap gates run first, over the marker candidates.  Surviving primers are
#  de-duplicated across every allele and chemistry, and one genome pass answers
#  every one of them: one rBLAST query for a BLAST database, one
#  `pattern_hits_batch()` call otherwise.  Products and off-targets are read
#  from that one hit set; the seed counts that fill a deferred KASP marker's
#  specificity table come from the same pass (ADR 0232).
# =============================================================================

#' An off-target count: every exact site beyond the intended one
#'
#' The intended site is the primer's own designed binding site on the target.
#' A second copy anywhere (another chromosome, a homoeolog, a duplicate) is an
#' off-target.  When the intended site is absent (a broken design) every exact
#' site is an off-target and `intended` is FALSE, so the number is not silently
#' deflated by subtracting one.
#' @keywords internal
#' @noRd
exact_off_targets <- function(hits, intended) {
  n <- if (is.null(hits)) 0L else nrow(hits)
  found <- isTRUE(any(intended))
  list(count = as.integer(n - as.integer(found)), intended = found)
}

#' Which exact hits of a primer sit on its designed site
#' @keywords internal
#' @noRd
intended_site_mask <- function(hits, primer, snp, strand, com_span = NULL) {
  if (is.null(hits) || !nrow(hits)) {
    return(logical(0))
  }
  same <- as.character(hits$chrom) == as.character(snp$chrom[[1L]])
  if (primer %in% c("COM", "forward", "reverse") && !is.null(com_span)) {
    return(
      same & hits$start <= com_span[[2L]] & hits$end >= com_span[[1L]]
    )
  }
  if (identical(primer, "COM")) {
    if (is.null(com_span)) {
      return(rep(FALSE, nrow(hits)))
    }
    return(
      same & hits$start <= com_span[[2L]] & hits$end >= com_span[[1L]]
    )
  }
  pos <- snp$pos[[1L]]
  if (!is_whole_number(pos)) {
    abort_msg("`snp$pos` must be one positive whole number; got {format(pos)}.")
  }
  pos <- as.integer(pos)
  if (identical(strand, "-")) {
    same & hits$start == pos
  } else {
    same & hits$end == pos
  }
}

#' The seed primers a marker's final screen reads
#'
#' KASP stores the shipped, deliberately mismatched primers; the screen asks
#' whether the target site is unique, so it rebuilds the template-matched AS
#' primers.  Every other scheme screens the primers it would ship.
#' @keywords internal
#' @noRd
system_seed_primers <- function(m) {
  if (!is.null(m$assay) && !is.null(m$snp) && !is.null(m$template)) {
    best <- m$assay[1L, ]
    voff <- as.integer(m$as_variant_offset %||% 0L)
    ref_len <- nchar(as.character(m$snp$ref[[1L]]))
    anchor <- as_anchor(m$template$snp_i, ref_len, best$strand, voff)
    return(c(
      AS_ref = make_as_primer(
        m$template$seq, anchor, best$as_len, m$snp$ref,
        strand = best$strand, variant_offset = voff
      ),
      AS_alt = make_as_primer(
        m$template$seq, anchor, best$as_len, m$snp$alt,
        strand = best$strand, variant_offset = voff
      ),
      COM = as.character(best$com)
    ))
  }
  p <- unname(marker_primers(m))
  if (is.null(names(p)) && length(p)) {
    names(p) <- c("forward", "reverse")[seq_along(p)]
  }
  p
}

#' Every primer in a marker's persisted candidate tables
#'
#' The suite search reads one genome pass for all of them; a marker without
#' candidate tables contributes none.
#' @keywords internal
#' @noRd
system_candidate_primers <- function(m) {
  d <- m$pair_candidates
  if (is.null(d) || !nrow(d)) {
    return(character())
  }
  cols <- intersect(c("as_ref", "as_alt", "com"), names(d))
  if (!length(cols)) {
    return(character())
  }
  p <- unlist(d[, cols, drop = FALSE], use.names = FALSE)
  p <- as.character(p)
  unique(p[!is.na(p) & nzchar(p)])
}

#' The primer pairs a marker's products are built from
#' @keywords internal
#' @noRd
system_marker_pairs <- function(m) {
  if (!is.null(m$assay) && !is.null(m$snp) && !is.null(m$template)) {
    return(as_pcr_pairs(m))
  }
  p <- marker_primers(m)
  if (all(c("forward", "reverse") %in% names(p))) {
    return(list(pair = c(F = unname(p[["forward"]]), R = unname(p[["reverse"]]))))
  }
  list()
}

#' The reverse complement of one oligo
#' @keywords internal
#' @noRd
screen_rc <- function(x) {
  as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
}

#' One rBLAST query over every pattern
#'
#' The blastn thread count for the one screen query (T21)
#' @keywords internal
#' @noRd
blast_threads <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("TIDYMARKERS_BLAST_THREADS", "8")))
  if (is.na(n) || n < 1L) 1L else n
}

#' How many parallel blastn processes the one screen pass uses (T22 step 2)
#' @keywords internal
#' @noRd
blast_chunks <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("TIDYMARKERS_BLAST_CHUNKS", "8")))
  if (is.na(n) || n < 1L) 1L else n
}

#' `blast_primers()` refuses a database prefix that is not itself a file, and a
#' `marker_genome` may name the built prefix, so the query asks rBLAST directly.
#' @keywords internal
#' @noRd
blast_out_fields <- function() {
  c(
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qseq", "sseq"
  )
}

#' Parse a tabular BLAST report with readr (T19)
#'
#' rBLAST::predict() reads the report with readLines twice and
#' read.table(sep="@") without colClasses; the same report parsed by readr
#' with explicit column types is 10x faster on the wheat screen.  The column
#' types are the ones the screen uses: ids and alignment strings are
#' character, integer columns integer, scores double.
#' @param path the BLAST report path.
#' @param fields report column names in order.
#' @return a tibble with those columns.
#' @keywords internal
#' @noRd
screen_blast_parse <- function(path, fields = blast_out_fields()) {
  types <- stats::setNames(rep("c", length(fields)), fields)
  types[intersect(
    c("length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send"),
    fields
  )] <- "i"
  types[intersect(c("pident", "evalue", "bitscore"), fields)] <- "d"
  readr::read_tsv(
    path,
    col_names = fields,
    col_types = do.call(readr::cols, as.list(types)),
    quote = "",
    progress = FALSE,
    show_col_types = FALSE,
    name_repair = "minimal"
  )
}

screen_blast_run_chunk <- function(patterns, ids, db, threads) {
  fields <- blast_out_fields()
  qfile <- tempfile(fileext = ".fasta")
  outfile <- tempfile(fileext = ".tsv")
  on.exit(unlink(qfile), add = TRUE)
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(stats::setNames(patterns, ids)), qfile
  )
  status <- with_blast({
    open <- rBLAST::blast(db, type = "blastn")
    exe <- Sys.which(open$type %||% "blastn")
    if (!nzchar(exe)) exe <- "blastn"
    args <- c(
      "-db", shQuote(open$db),
      "-query", shQuote(qfile),
      "-out", shQuote(outfile),
      "-outfmt", shQuote(paste("6", paste(fields, collapse = " "))),
      "-task", "blastn-short",
      "-word_size", as.character(BLAST_WORD_SIZE),
      "-dust", "no",
      "-max_target_seqs", as.character(BLAST_MAX_TARGET_SEQS),
      "-num_threads", as.character(threads)
    )
    system2(exe, args, stdout = FALSE, stderr = FALSE)
  })
  if (!identical(as.integer(status), 0L)) {
    abort_msg(gettextf(
      "blastn failed (status %d) for the indexed genome scan", as.integer(status)
    ))
  }
  outfile
}

screen_blast_query <- function(patterns, ids, db, chunks = blast_chunks()) {
  rlang::check_installed("rBLAST", reason = gettext("for the indexed genome scan"))
  fields <- blast_out_fields()
  n <- length(patterns)
  k <- if (n <= 1L) 1L else min(as.integer(chunks), n)
  .b_t0 <- proc.time()[["elapsed"]]
  if (k <= 1L) {
    outfile <- screen_blast_run_chunk(patterns, ids, db, blast_threads())
    ans <- screen_blast_parse(outfile, fields)
    unlink(outfile)
  } else {
    # T22 step 2: split the 131 primers over k parallel blastn processes (each
    # with threads/k threads), concatenate the raw reports, parse once
    threads <- max(1L, as.integer(blast_threads()) %/% k)
    groups <- split(seq_len(n), cut(seq_len(n), breaks = k, labels = FALSE))
    files <- parallel::mclapply(groups, function(g) {
      screen_blast_run_chunk(patterns[g], ids[g], db, threads)
    }, mc.cores = k)
    merged <- tempfile(fileext = ".tsv")
    on.exit(unlink(c(merged, unlist(files))), add = TRUE)
    file.create(merged)
    for (f in files) {
      if (file.exists(f) && file.info(f)$size > 0) {
        file.append(merged, f)
      }
    }
    ans <- screen_blast_parse(merged, fields)
  }
  perf_add("blastn", proc.time()[["elapsed"]] - .b_t0, k)
  attr(ans, "calls") <- k
  ans
}

#' Mismatch positions between the query and subject strings of one alignment
#' @keywords internal
#' @noRd
blast_mismatch_positions <- function(qseq, sseq) {
  q <- strsplit(toupper(as.character(qseq)), "")[[1L]]
  s <- strsplit(toupper(as.character(sseq)), "")[[1L]]
  n <- min(length(q), length(s))
  if (!n) {
    return(integer())
  }
  which(q[seq_len(n)] != s[seq_len(n)])
}

#' Classify one full-length ungapped alignment site
#'
#' T16 site classes: `exact` (0 mismatches), `seed` (a mismatch inside the 3'
#' seed of SEED_K bases at the query 3' end), `body` (1..PRIMER_BLAST_BODY_K
#' mismatches outside the seed), else `other` (too many mismatches to be a
#' tolerant site).  `gapped` is a separate class, never a mismatch count.
#' @keywords internal
#' @noRd
blast_site_class <- function(mismatches, positions, query_len) {
  if (mismatches == 0L) {
    return("exact")
  }
  seed_from <- query_len - SEED_K + 1L
  if (length(positions) && any(positions >= seed_from)) {
    return("seed")
  }
  if (mismatches <= PRIMER_BLAST_BODY_K) "body" else "other"
}

#' Alignment sites from an rBLAST table, with class and positions
#'
#' Keeps every full-length ungapped alignment on the query's plus strand,
#' normalises the subject interval to plus coordinates, deduplicates by
#' (query, chrom, start, end) keeping the fewest mismatches, and attaches the
#' mismatch positions and site class (T16).  Minus-strand alignments are
#' skipped because the pool also carries each primer's reverse complement, so
#' one genomic site is one (query, chrom, start, end) row.
#' @keywords internal
#' @noRd
screen_blast_alignments <- function(bl, patterns, ids, chroms,
                                    query_patterns = patterns,
                                    map_strand = FALSE) {
  empty <- tibble::tibble(
    pattern = character(), chrom = character(), start = integer(),
    end = integer(), mismatches = integer(), mismatch_positions = list(integer()),
    class = character()
  )
  if (is.null(bl) || !nrow(bl)) {
    return(empty)
  }
  chr <- function(v) as.character(v)
  int <- function(v) suppressWarnings(as.integer(v))
  k <- match(chr(bl$qseqid), ids)
  qpat <- query_patterns[k]
  len <- int(bl$length)
  mism <- int(bl$mismatch)
  gaps <- int(bl$gapopen)
  qs <- int(bl$qstart)
  qe <- int(bl$qend)
  a <- int(bl$sstart)
  b <- int(bl$send)
  chrom <- chr(bl$sseqid)
  minus <- map_strand & !is.na(a) & !is.na(b) & a > b
  # T21: reverse-complement each unique query ONCE, then look it up - ifelse()
  # evaluates its yes-branch for every row, so the old vapply rebuilt a
  # DNAString per alignment row (78% of the profile)
  pat <- qpat
  if (any(minus)) {
    uniq <- unique(qpat[minus])
    rc_map <- stats::setNames(vapply(uniq, screen_rc, character(1)), uniq)
    pat[minus] <- unname(rc_map[qpat[minus]])
  }
  full <- !is.na(k) & !is.na(len) & !is.na(mism) & !is.na(gaps) &
    !is.na(qs) & !is.na(qe) & !is.na(a) & !is.na(b) &
    gaps == 0L & len == nchar(qpat) & qs == 1L & qe == len &
    (map_strand | a <= b) & !is.na(chrom) & chrom %in% chroms
  if (!any(full)) {
    return(empty)
  }
  idx <- which(full)
  has_qs <- all(c("qseq", "sseq") %in% names(bl))
  pos <- lapply(idx, function(i) {
    p <- if (has_qs) {
      blast_mismatch_positions(bl$qseq[[i]], bl$sseq[[i]])
    } else {
      integer()
    }
    if (minus[idx][[1L]] && length(p)) {
      sort(nchar(qpat[[idx[[1L]]]]) - p + 1L)
    } else {
      p
    }
  })
  d <- tibble::tibble(
    pattern = pat[idx], chrom = chrom[idx],
    start = ifelse(minus[idx], b[idx], a[idx]),
    end = ifelse(minus[idx], a[idx], b[idx]),
    mismatches = mism[idx],
    mismatch_positions = pos
  )
  d$class <- vapply(seq_len(nrow(d)), function(i) {
    blast_site_class(
      d$mismatches[[i]],
      if (has_qs) d$mismatch_positions[[i]] else integer(),
      nchar(d$pattern[[i]])
    )
  }, character(1))
  # a gapped HSP is a separate class, never counted as a substitution site
  d <- d[d$class != "other", , drop = FALSE]
  d[order(d$pattern, d$chrom, d$start, d$end, d$mismatches), , drop = FALSE] |>
    dplyr::distinct(.data$pattern, .data$chrom, .data$start, .data$end, .keep_all = TRUE)
}

#' Parse an rBLAST alignment table into per-pattern per-chromosome ranges
#'
#' T15: the same rule the row loop applied (full-length exact ungapped
#' alignments; a non-seed pattern keeps plus-strand rows only; chromosomes must
#' be known), done as one vectorised pass: the numeric columns are converted
#' once, one logical mask filters, and each (pattern, chromosome) group becomes
#' one reduced IRanges.  rBLAST reads its report with `read.table(sep = "@")`,
#' so the numeric columns are already integer and the per-row
#' `suppressWarnings(as.integer())` never warned; it only cost time.
#' @param bl the alignment table (`qseqid`, `sseqid`, `length`, `mismatch`,
#'   `gapopen`, `qstart`, `qend`, `sstart`, `send`).
#' @param patterns the pattern strings, in `ids` order.
#' @param ids the query ids handed to BLAST (`p1`, `p2`, ...).
#' @param seeds patterns that are 3' seeds (they keep both strands).
#' @param chroms chromosomes to report.
#' @keywords internal
#' @noRd
screen_blast_sites <- function(bl, patterns, ids, seeds, chroms,
                               query_patterns = patterns, map_strand = FALSE) {
  out <- stats::setNames(
    lapply(patterns, function(p) stats::setNames(vector("list", length(chroms)), chroms)),
    patterns
  )
  fill_empty <- function(out) {
    for (p in patterns) {
      for (chrom in chroms) {
        out[[p]][[chrom]] <- IRanges::IRanges()
      }
    }
    out
  }
  if (is.null(bl) || !nrow(bl)) {
    return(fill_empty(out))
  }
  # the T16 site parser keeps plus-strand rows; a legacy seed pattern keeps
  # both strands (T15 parser contract)
  d <- screen_blast_alignments(bl, patterns, ids, chroms,
    query_patterns = query_patterns, map_strand = map_strand
  )
  if (length(seeds)) {
    # seed patterns count both strands: add the minus-strand rows the
    # alignments parser skipped, normalised to plus intervals
    idx <- match(as.character(bl$qseqid), ids)
    pat <- patterns[idx]
    a <- suppressWarnings(as.integer(bl$sstart))
    b <- suppressWarnings(as.integer(bl$send))
    keep <- !is.na(idx) & pat %in% seeds & !is.na(a) & !is.na(b) & a > b
    if (any(keep)) {
      extra <- tibble::tibble(
        pattern = pat[keep], chrom = as.character(bl$sseqid)[keep],
        start = pmin(a[keep], b[keep]), end = pmax(a[keep], b[keep]),
        mismatches = 0L, mismatch_positions = list(integer()), class = "exact"
      )
      extra <- extra[extra$chrom %in% chroms, , drop = FALSE]
      d <- dplyr::bind_rows(d, extra)
    }
  }
  out <- fill_empty(out)
  if (!nrow(d)) {
    return(out)
  }
  groups <- split(seq_len(nrow(d)), paste(d$pattern, d$chrom, sep = "\r"))
  for (idx in groups) {
    i <- idx[[1L]]
    out[[d$pattern[[i]]]][[d$chrom[[i]]]] <- IRanges::reduce(
      IRanges::IRanges(d$start[idx], d$end[idx])
    )
  }
  out
}

#' Queries whose report reached the BLAST subject cap
#'
#' `blastn -max_target_seqs` caps the number of subject SEQUENCES reported per
#' query, not the number of HSP rows.  A query is capped when its rows cover at
#' least `limit` distinct `sseqid`s; many HSPs on a 22-sequence genome are not a
#' cap (B).  Returns the capped query ids (character(0) when none).
#' @param bl an rBLAST alignment table (`qseqid`, `sseqid`).
#' @param limit the `-max_target_seqs` value in force.
#' @keywords internal
#' @noRd
screen_blast_saturated_queries <- function(bl, limit = BLAST_MAX_TARGET_SEQS) {
  if (is.null(bl) || !nrow(bl) || !all(c("qseqid", "sseqid") %in% names(bl))) {
    return(character())
  }
  q <- as.character(bl$qseqid)
  s <- as.character(bl$sseqid)
  ok <- !is.na(q) & !is.na(s)
  if (!any(ok)) {
    return(character())
  }
  n <- tapply(s[ok], q[ok], function(x) length(unique(x)))
  unname(names(n)[n >= as.integer(limit)])
}

#' One rBLAST pass over every pattern, as per-pattern per-chromosome ranges
#'
#' `blastn` reports plus-strand coordinates for an alignment on either strand,
#' so a full-primer pattern keeps only its plus-strand alignments (the minus
#' occurrences are carried by the pattern's reverse complement).  A seed is
#' counted on both strands, because the specificity count is both-strand.
#' @keywords internal
#' @noRd
screen_blast_hits <- function(patterns, seeds, genome,
                              query_patterns = patterns, map_strand = FALSE) {
  chroms <- genome_chroms(genome)
  out <- stats::setNames(
    lapply(patterns, function(p) stats::setNames(vector("list", length(chroms)), chroms)),
    patterns
  )
  db <- genome$blast_db
  if (length(db) != 1L || !is.character(db) || !nzchar(db)) {
    return(NULL)
  }
  ids <- paste0("p", seq_along(query_patterns))
  # one logical screen wave (blast_calls = 1); the number of parallel blastn
  # processes is the measured perf counter perf_calls_blastn (T22 step 2)
  count_genome_blast(genome)
  bl <- tryCatch(screen_blast_query(query_patterns, ids, db), error = function(e) NULL)
  if (is.null(bl) || !nrow(bl)) {
    return(out)
  }
  bl$sseqid <- genome_chrom_names(genome, bl$sseqid)
  hit_caps <- screen_blast_saturated_queries(bl, BLAST_MAX_TARGET_SEQS)
  if (length(hit_caps)) {
    signal_screen_saturated(
      "blastn -max_target_seqs", BLAST_MAX_TARGET_SEQS,
      paste0(length(hit_caps), " primer(s)")
    )
    out <- screen_blast_sites(bl, patterns, ids, seeds, chroms,
      query_patterns = query_patterns, map_strand = map_strand
    )
    attr(out, "saturated") <- gettextf(
      paste0(
        "blastn -max_target_seqs reached its limit (%d subjects) for %d ",
        "primer(s): the screen is saturated, not clean."
      ),
      BLAST_MAX_TARGET_SEQS, length(hit_caps)
    )
    return(out)
  }
  screen_blast_sites(bl, patterns, ids, seeds, chroms,
    query_patterns = query_patterns, map_strand = map_strand
  )
}

#' The engine label and scan question of the genome a screen ran on
#' @keywords internal
#' @noRd
screen_engine <- function(genome) {
  if (inherits(genome, "marker_genome")) {
    if (!is.null(genome$bowtie_index)) {
      return(list(
        engine = "Rbowtie", scan = "whole-primer",
        both_strands = FALSE
      ))
    }
    if (!is.null(genome$blast_db)) {
      return(list(
        engine = "BLAST+", scan = "3'-seed",
        both_strands = TRUE
      ))
    }
  }
  list(
    engine = "Biostrings", scan = "3'-seed",
    both_strands = FALSE
  )
}

# a design that relaxed one of its own ladder gates names it as `gate_<x>`;
# only the screen gate that measures the same criterion is dropped
SCREEN_RELAXED_GATES <- c(
  gate_amplicon = "amplicon_window"
)

#' Apply the scheme's cheap gates to one marker candidate
#' @keywords internal
#' @noRd
screen_gate_candidate <- function(m, primers) {
  gates <- marker_scheme_gates(marker_gate_scheme(m))
  # a design that cleared its own ladder with a declared relaxation is not
  # re-judged by the screen at the hard bar: the relaxation is part of the
  # accepted design, and `selection$relaxed` names it
  relaxed <- tryCatch(m$selection$relaxed, error = function(e) character())
  mapped <- unname(SCREEN_RELAXED_GATES[intersect(relaxed, names(SCREEN_RELAXED_GATES))])
  if (length(mapped)) {
    gates <- gates[!vapply(gates, function(g) g$name %in% mapped, logical(1))]
  }
  list(
    gates = gates,
    # the candidate carries its scheme: gate_scheme() otherwise reads the
    # KASP default and grades a 249 bp caps product against the KASP window
    candidate = list(
      marker = m, primers = unname(primers), scheme = marker_gate_scheme(m)
    )
  )
}

# The assembly door: a candidate whose gate answered fail or unknown must never
# reach a pair/product build.  The screen drops it first; this guard is the
# second door and names the offender instead of silently skipping it.
screen_require_pass <- function(status, candidate) {
  if (!identical(status, "pass")) {
    abort_msg(
      "Candidate {candidate} reached product assembly with gate status {status}; only a `pass` may be assembled.",
      candidate = candidate, status = status
    )
  }
  invisible(TRUE)
}

#' One genome screen for every surviving marker in a system
#'
#' The survivors are the markers whose cheapest gates passed.  Their primers are
#' de-duplicated by sequence across every allele and chemistry, and one genome
#' pass searches all of them (plus reverse complements and the 3'-seeds the
#' specificity table reads): an rBLAST query for a BLAST database, one
#' `pattern_hits_batch()` call otherwise.  Products are paired from the
#' exact hits of that one table; off-targets are its exact hits; a deferred KASP
#' marker's seed counts are read from it.  No marker gets its own genome pass.
#' @param designs named list of marker objects (a `NULL` entry is a chemistry
#'   that designed nothing).
#' @param genome a `marker_genome` or `DNAStringSet`.
#' @param BPPARAM optional `BiocParallel` backend.
#' @return `list(markers, counters)` with counters `genome_screens`,
#'   `blast_calls`, `unique_primers`, `duplicates` (primer occurrences removed
#'   by the de-duplication), `design_screens` (genome screens the design paid
#'   before this function ran — must be `0` inside a system), `dropped` (markers)
#'   and `dropped_primers`.
#' @keywords internal
#' @noRd
screen_system <- function(designs, genome, BPPARAM = NULL) {
  if (is.null(names(designs))) names(designs) <- as.character(seq_along(designs))
  present <- !vapply(designs, is.null, logical(1))
  markers <- designs
  markers[!present] <- list(NULL)

  # the design's own genome screens were paid before this function ran; they
  # are reported, not forgiven: a design that scans the genome inside a system
  # is exactly what ADR 0236 forbids
  design_screens <- genome_screen_count(genome)
  blasts_before <- genome_blast_count(genome)
  candidates <- list()
  dropped <- 0L
  dropped_primers <- 0L
  rejected <- list()
  for (nm in names(markers)) {
    m <- markers[[nm]]
    if (is.null(m)) next
    p <- system_seed_primers(m)
    gated <- screen_gate_candidate(m, p)
    verdict <- marker_gates_run(gated$gates, gated$candidate)
    if (verdict$status != "pass") {
      dropped <- dropped + 1L
      dropped_primers <- dropped_primers + length(p)
      last <- verdict$gates[nrow(verdict$gates), , drop = FALSE]
      rejected[[nm]] <- list(
        cause = "marker_screened_out",
        gate = as.character(last$name[[1L]]),
        status = as.character(last$status[[1L]]),
        answer = if (nrow(last)) as.character(last$answer[[1L]]) else NA_character_
      )
      markers[[nm]] <- NULL
      next
    }
    candidates[[nm]] <- list(
      marker = m, primers = p, gate_status = verdict$status
    )
  }

  # every candidate's primers join the same batch, not just the chosen trio:
  # the suite search reads their hit counts from this one pass (B)
  primer_pool <- c(
    unlist(lapply(candidates, `[[`, "primers"), use.names = FALSE),
    unlist(lapply(candidates, function(c) system_candidate_primers(c$marker)),
      use.names = FALSE
    )
  )
  used <- unique(primer_pool)
  used <- used[!is.na(used) & nzchar(used)]
  counters <- list(
    genome_screens = 0L, blast_calls = 0L, design_screens = design_screens,
    unique_primers = length(used),
    duplicates = sum(!is.na(primer_pool) & nzchar(primer_pool)) - length(used),
    dropped = dropped, dropped_primers = dropped_primers,
    saturated = character()
  )
  if (!length(used)) {
    return(list(markers = markers, counters = counters, rejected = rejected))
  }

  scanning <- screen_engine(genome)
  stored_bars <- tryCatch(
    tibble::tibble(
      chrom = genome_chroms(genome),
      length = vapply(
        genome_chroms(genome), function(ch) genome_length(genome, ch), numeric(1)
      )
    ),
    error = function(e) NULL
  )
  # T16: full primers only (plus their reverse complements, one per strand);
  # the 15-mer seed patterns are no longer sent to BLAST - a capped seed search
  # saturated the report and produced partial HSPs, and the seed class is read
  # from the full-primer alignment instead
  rc <- vapply(used, screen_rc, character(1))
  patterns <- unique(c(used, rc))
  # one site model for both engines: sites within PRIMER_BLAST_BODY_K
  # substitutions on either strand are classified exact / body / seed from the
  # primer alignment (a whole-primer index engine stays exact)
  radius <- if (identical(scanning$scan, "whole-primer")) {
    0L
  } else {
    max(1L, as.integer(PRIMER_BLAST_BODY_K))
  }
  hits <- if (identical(scanning$engine, "BLAST+")) {
    # T21: ask BLAST only the unique primers, not their reverse complements
    # (blastn searches both strands; minus-strand hits map to the rc pattern)
    screen_blast_hits(
      patterns, character(0), genome,
      query_patterns = unique(used), map_strand = TRUE
    )
  } else {
    NULL
  }
  if (is.null(hits)) {
    hits <- pattern_hits_batch(patterns, genome, radius, BPPARAM = BPPARAM)
  }
  sat_msg <- attr(hits, "saturated")
  counters$genome_screens <- 1L
  if (length(sat_msg)) counters$saturated <- sat_msg
  # measured, not declared: the engine bumps the genome's counter where the
  # query happens, so a second pass cannot hide behind this line
  counters$blast_calls <- genome_blast_count(genome) - blasts_before

  tables <- new.env(parent = emptyenv())
  hit_table <- function(pattern, side) {
    key <- paste(side, pattern, sep = "\r")
    if (!exists(key, envir = tables, inherits = FALSE)) {
      policy <- specificity_policy("pcr")
      assign(
        key,
        primer_hit_table_from_hits(
          pattern, hits[[pattern]], genome, radius, policy$mode,
          side = side
        ),
        envir = tables
      )
    }
    get(key, envir = tables, inherits = FALSE)
  }
  # A count is a count of occurrences, so it reads the ranges the search
  # returned.
  hits_n <- function(pattern) {
    sum(vapply(hits[[pattern]], length, integer(1)))
  }
  # T16: a site is one row with a class from the alignment (exact / body /
  # seed).  The specificity count asks how many sites leave the 3' seed intact,
  # on either strand, read from the same full-primer tables - no separate seed
  # BLAST.
  site_class <- function(tbl) {
    if (is.null(tbl) || !nrow(tbl)) {
      return(character())
    }
    ifelse(
      tbl$seed_mismatch > 0L, "seed",
      ifelse(tbl$n_mismatch == 0L, "exact",
        ifelse(tbl$n_mismatch <= PRIMER_BLAST_BODY_K, "body", "other")
      )
    )
  }
  seed_intact_counts <- function(pattern) {
    plus <- hit_table(pattern, "f")
    n <- sum(site_class(plus) %in% c("exact", "body"))
    minus <- hit_table(screen_rc(pattern), "r")
    n <- n + sum(site_class(minus) %in% c("exact", "body"))
    as.integer(n)
  }

  for (nm in names(candidates)) {
    m <- candidates[[nm]]$marker
    p <- candidates[[nm]]$primers
    # fail-fast door: the gate loop above already dropped a fail/unknown, so a
    # non-pass here is a caller bug that would spend the assembly on a candidate
    # the cheap gates rejected.  Name it instead of skipping it silently.
    screen_require_pass(candidates[[nm]]$gate_status, nm)
    pairs <- system_marker_pairs(m)
    products <- lapply(pairs, function(pr) {
      f <- pr[["F"]]
      r <- pr[["R"]]
      # T16: feed the same hit table shape (mismatch count + positions) for
      # every site; the product carries the worst class of its two primers
      fh <- hit_table(f, "f")
      rh <- hit_table(screen_rc(r), "r")
      out <- pcr_products_from_hits(
        fh, rh, genome_chroms(genome), f, r, BPPARAM
      )
      out <- finish_pcr_products(out, specificity_policy("pcr"))
      if (nrow(out)) {
        out$product_class <- ifelse(
          out$seed_mismatch > 0L, "seed",
          ifelse(out$n_mismatch == 0L, "exact",
            ifelse(out$n_mismatch <= PRIMER_BLAST_BODY_K, "tolerant", "other")
          )
        )
      } else if ("seed_mismatch" %in% names(out)) {
        out$product_class <- character()
      }
      out
    })
    off <- stats::setNames(
      lapply(p, function(one) hit_table(one, "f")),
      names(p)
    )
    m$products <- products
    # Caps keep their original contract; every other screened chemistry reads
    # the same product tables through the shared adverse layer.  KASP is left
    # untouched here so its frozen whole-system RDS stays byte-identical.
    if (inherits(m, "marker_caps") || !identical(marker_scheme_of(m), "kasp")) {
      m <- adverse_attach_products(m, genome)
    }
    if (length(sat_msg)) {
      m$screens$saturated <- unique(c(m$screens$saturated, sat_msg))
      m$chain$bounded <- list(
        cut = TRUE,
        reasons = unique(c(m$chain$bounded$reasons, sat_msg))
      )
    }
    # an off-target is a site beyond the intended one (T8)
    strand_m <- as.character((m$assay$strand %||% "+")[[1L]])
    com_span <- if (!is.null(m$assay$com_start) && !is.na(m$assay$com_start[[1L]])) {
      c(as.integer(m$assay$com_start[[1L]]), as.integer(m$assay$com_end[[1L]]))
    } else if (!is.null(m$amplicon) && all(c("start", "end") %in% names(m$amplicon))) {
      c(as.integer(m$amplicon$start[[1L]]), as.integer(m$amplicon$end[[1L]]))
    } else {
      NULL
    }
    ot <- lapply(names(off), function(nm) {
      tbl <- off[[nm]]
      exact_tbl <- tbl[site_class(tbl) == "exact", , drop = FALSE]
      mask <- intended_site_mask(exact_tbl, nm, m$snp, strand_m, com_span)
      exact_off_targets(exact_tbl, mask)
    })
    names(ot) <- names(off)
    m$off_targets <- off
    m$off_target_counts <- vapply(ot, `[[`, integer(1), "count")
    m$intended_sites <- vapply(ot, `[[`, logical(1), "intended")
    # T16 class counts of off-target sites (beyond the intended site), per
    # primer: exact, body (<= k outside the seed), seed-mismatch
    class_counts <- lapply(names(off), function(nm) {
      tbl <- off[[nm]]
      cls <- site_class(tbl)
      mask <- intended_site_mask(tbl, nm, m$snp, strand_m, com_span)
      list(
        exact = as.integer(sum(cls == "exact" & !mask)),
        body = as.integer(sum(cls == "body" & !mask)),
        seed = as.integer(sum(cls == "seed" & !mask))
      )
    })
    names(class_counts) <- names(off)
    m$off_target_classes <- class_counts
    # A design that deferred its genome confirmation is judged here, from the
    # products the one batch already paired: the same rule the designer used
    # (`caps_marker()$confirm()`: exactly one product for the pair), without a
    # second genome pass.
    deferred_caps <- identical(scheme_base(marker_gate_scheme(m)), "caps") &&
      isTRUE(m$selection$deferred)
    if (deferred_caps) {
      n_prod <- vapply(products, function(d) if (is.null(d)) 0L else nrow(d), integer(1))
      if (!length(n_prod) || any(n_prod != 1L)) {
        dropped <- dropped + 1L
        rejected[[nm]] <- list(
          cause = "caps_confirm", gate = "caps_one_product", status = "fail",
          answer = paste0("products: ", paste(n_prod, collapse = ","))
        )
        markers[[nm]] <- NULL
        next
      }
    }
    if (is.null(m$specificity) && !is.null(m$assay) && !is.null(m$snp) && !is.null(m$template)) {
      if (identical(scanning$scan, "whole-primer")) {
        counts <- vapply(
          p,
          function(one) hits_n(one) + hits_n(screen_rc(one)),
          integer(1)
        )
      } else {
        # T16: seed-intact sites from the full-primer alignment classes
        counts <- vapply(p, seed_intact_counts, integer(1))
      }
      sel <- tibble::tibble(
        primer = names(p),
        seed = unname(substr(p, nchar(p) - SEED_K + 1L, nchar(p))),
        hits = as.integer(counts)
      )
      # the same shape specificity_of() answers: the engine column and stamp,
      # then the scan question and class
      sel <- marker_with_engine(sel, scanning$engine)
      m$specificity <- mark_scan(sel, scanning$scan)
    }
    cp <- unique(system_candidate_primers(m))
    if (length(cp)) {
      m$candidate_hits <- tibble::tibble(
        primer = cp,
        hits = as.integer(vapply(cp, function(one) {
          if (identical(scanning$scan, "whole-primer")) {
            hits_n(one) + hits_n(screen_rc(one))
          } else {
            seed_intact_counts(one)
          }
        }, integer(1)))
      )
    }
    # the site classes and product classes this screen measured are criteria:
    # re-grade the marker so the evaluation carries exact/body/seed off-target
    # rows and the tolerant-product row (A).  The screen's own fields are on `m`
    # when marker_design_checks() reads them.
    if (!is.null(m$evaluation)) {
      m$evaluation <- tryCatch(
        marker_design_checks(m),
        error = function(e) m$evaluation
      )
      m$mismatch_evidence <- mismatch_evidence_from_eval(m$evaluation)
    }
    if (!is.null(stored_bars)) {
      marker_ideogram_cache_bars(m, stored_bars)
    }
    markers[[nm]] <- m
  }
  list(markers = markers, counters = counters, rejected = rejected)
}
