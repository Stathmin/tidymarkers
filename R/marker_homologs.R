# =============================================================================
#  marker_homologs.R  --  competitive homologs: paralog / homeolog traps
# =============================================================================
#  A polyploid genome carries near-identical copies of a locus (homeologs A/B/D,
#  paralogs).  A primer designed on one copy can anneal to another, so the target
#  copy stops being the only template and the assay is no longer allele-specific.
#  `competitive_homologs()` finds the copies; a plan's `marker_traps()` layer
#  then refuses, penalises or merely reports a primer that lands on one.  The
#  scan is opt-in: `traps = NULL` leaves every earlier verdict intact.

# The k-mer engine is an ungapped seed scan: it finds same-length collinear
# copies and misses heavily rearranged ones.  Production runs should prefer
# minimap2 or blast; kmer exists so the feature works without an external tool.
# shortcut: ungapped only, upgrade to minimap2/blast for indel-rich homeologs.

#' Find competitive homologs of a target region
#'
#' A polyploid genome holds near-identical copies of a locus (homeologs A/B/D,
#' paralogs).  This function scans the genome for those copies and returns a
#' `homolog_set`: one row per homolog with its sequence, coordinates, identity
#' and the provenance (`source`, `build`).  The target's own locus is excluded,
#' so the set contains only the competing copies.
#'
#' Three engines are available.  `"minimap2"` and `"blast"` call the external
#' binaries and report aligned identity; `"kmer"` is a pure-R exact-seed scan
#' that reports ungapped identity.  When the requested binary is absent the
#' engine falls back to `"kmer"` with a warning, so the default works on a bare
#' machine.
#'
#' @param target the target region: a one-row data frame (or tibble) with
#'   `chrom`, `start` and `end`, or a `GRanges` row.
#' @param genome a `marker_genome` or a named `DNAStringSet` to search.
#' @param max_homologs maximum number of homologs to return (best identity
#'   first).
#' @param min_identity minimum identity to keep a homolog, in `[0, 1]`.
#' @param method engine: `"minimap2"`, `"blast"` or `"kmer"` (see Details).
#' @return a `homolog_set` tibble with columns `homolog_id`, `chrom`, `start`,
#'   `end`, `strand`, `identity`, `source`, `build` and `sequence`.  The target
#'   and the method are attributes (`target`, `method`).
#' @examples
#' fa <- withr::local_tempfile(fileext = ".fa")
#' target <- "ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCA"
#' homolog <- target
#' substr(homolog, 35, 35) <- "A"
#' writeLines(c(">ChrA", target, ">ChrB", homolog), fa)
#' genome <- marker_genome(fa, build = "demo")
#' competitive_homologs(
#'   data.frame(chrom = "ChrA", start = 1L, end = 40L),
#'   genome,
#'   method = "kmer"
#' )
#' @family specificity
#' @export
competitive_homologs <- function(target, genome, max_homologs = 50L,
                                 min_identity = 0.9,
                                 method = c("minimap2", "blast", "kmer")) {
  method <- match.arg(method)
  target <- normalise_homolog_target(target, genome)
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

  fit <- if (method == "kmer") {
    homolog_kmer(target, genome)
  } else if (method == "minimap2") {
    homolog_minimap2(target, genome)
  } else {
    homolog_blast(target, genome, max_homologs)
  }
  # every engine returns plus-strand sequence + coordinates; overlapping HSPs
  # collapse to the best one so one homolog cannot fill the whole set
  out <- homolog_dedup(fit, target, genome, min_identity, max_homologs)
  attr(out, "target") <- target
  attr(out, "method") <- method
  class(out) <- c("homolog_set", class(out))
  out
}

# One target row, validated against the genome.
normalise_homolog_target <- function(target, genome) {
  if (inherits(target, "GRanges")) {
    if (length(target) != 1L) {
      abort_msg("`target` must name exactly one region; got {length(target)}.")
    }
    chrom <- as.character(GenomicRanges::seqnames(target))
    start <- GenomicRanges::start(target)
    end <- GenomicRanges::end(target)
  } else if (is.data.frame(target)) {
    need_cols(target, c("chrom", "start", "end"), arg = "target")
    if (nrow(target) != 1L) {
      abort_msg("`target` must name exactly one region; got {nrow(target)} rows.")
    }
    chrom <- as.character(target$chrom)
    start <- target$start
    end <- target$end
  } else {
    abort_msg("`target` must be a one-row data frame with `chrom`, `start`, `end`, or a `GRanges` row.")
  }
  start <- check_coord(start, "start")
  end <- check_coord(end, "end")
  if (!chrom %in% genome_chroms(genome)) {
    abort_msg("Unknown sequence in `target`: {chrom}")
  }
  if (start > end) {
    abort_msg("`start` ({start}) must not be past `end` ({end}).")
  }
  if (end > genome_length(genome, chrom)) {
    abort_msg("`target` ends at {end}, past the length of {chrom} ({genome_length(genome, chrom)}).")
  }
  tibble::tibble(chrom = chrom, start = start, end = end, length = end - start + 1L)
}

check_homolog_count <- function(x) {
  if (length(x) != 1L || !is.numeric(x) || is.na(x) || x < 1 || x != floor(x)) {
    abort_msg("`max_homologs` must be one positive whole number; got {format(x)}.")
  }
  as.integer(x)
}

has_homolog_binary <- function(tool) {
  nzchar(Sys.which(tool))
}

homolog_target_seq <- function(target, genome) {
  as.character(genome_seq(genome, target$chrom, target$start, target$end))
}

# A FASTA path for an in-memory genome; the caller removes it.
homolog_genome_fasta <- function(genome) {
  if (inherits(genome, "marker_genome")) {
    if (is.null(genome$path)) {
      abort_msg("This genome has no FASTA on disk (BSgenome-backed); use `method = \"kmer\"`.")
    }
    return(genome$path)
  }
  path <- tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(genome, path)
  path
}

homolog_query_fasta <- function(seq, path) {
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(stats::setNames(seq, "target")),
    path
  )
  path
}

# ---------------------------------------------------------------------------
#  k-mer engine: exact seeds vote for a diagonal, then ungapped identity
# ---------------------------------------------------------------------------
homolog_kmer <- function(target, genome) {
  target_seq <- homolog_target_seq(target, genome)
  len <- nchar(target_seq)
  k <- min(21L, len)
  offsets <- unique(as.integer(round(seq(1L, len - k + 1L, length.out = min(24L, len - k + 1L)))))
  chroms <- genome_chroms(genome)
  # The scan needs every base of every chromosome, but never a whole chromosome
  # at once: read it as overlapping range windows (`genome_scan_ranges()`).  The
  # overlap is `k - 1` so a seed that straddles a boundary is fully inside the
  # next window; a diagonal is kept only when the target-length window it votes
  # for fits inside the chromosome.
  seed_seqs <- c(
    `+` = target_seq,
    `-` = as.character(Biostrings::reverseComplement(Biostrings::DNAString(target_seq)))
  )
  votes <- new.env(parent = emptyenv())
  for (chrom in chroms) {
    chrom_len <- genome_length(genome, chrom)
    for (rng in genome_scan_ranges(genome, chrom, overlap = k - 1L)) {
      subject <- Biostrings::DNAStringSet(
        as.character(genome_seq(genome, chrom, rng[[1L]], rng[[2L]]))
      )
      for (strand in c("+", "-")) {
        seed_seq <- seed_seqs[[strand]]
        for (i in seq_along(offsets)) {
          off <- offsets[[i]]
          seed <- substr(seed_seq, off, off + k - 1L)
          hits <- Biostrings::vmatchPattern(
            Biostrings::DNAString(seed), subject,
            fixed = TRUE
          )[[1L]]
          if (!length(hits)) next
          # `off` is 1-based inside the target, so the window start is 1-based
          # too; the chunk offset turns it into a genome coordinate
          diag <- IRanges::start(hits) - off + rng[[1L]]
          keep <- diag >= 1L & (diag + len - 1L) <= chrom_len
          if (!any(keep)) next
          for (d in unique(diag[keep])) {
            key <- paste(chrom, d, strand, sep = "|")
            votes[[key]] <- unique(c(votes[[key]], i))
          }
        }
      }
    }
  }
  keys <- ls(votes)
  if (!length(keys)) {
    return(empty_homologs())
  }
  parts <- strsplit(keys, "|", fixed = TRUE)
  chrom <- vapply(parts, `[[`, character(1), 1L)
  start <- as.integer(vapply(parts, `[[`, character(1), 2L))
  strand <- vapply(parts, `[[`, character(1), 3L)
  n_seed <- vapply(keys, function(k) length(votes[[k]]), integer(1))
  ord <- order(-n_seed, start)
  chrom <- chrom[ord]
  start <- start[ord]
  strand <- strand[ord]
  keep <- !duplicated(paste(chrom, start, strand))
  chrom <- chrom[keep]
  start <- start[keep]
  strand <- strand[keep]
  len_seq <- target_seq
  ref_rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(target_seq)))
  identity <- numeric(length(chrom))
  sequence <- character(length(chrom))
  for (i in seq_along(chrom)) {
    window <- as.character(genome_seq(genome, chrom[[i]], start[[i]], start[[i]] + len - 1L))
    ref <- if (strand[[i]] == "+") len_seq else ref_rc
    identity[[i]] <- mean(strsplit(window, "")[[1L]] == strsplit(ref, "")[[1L]])
    sequence[[i]] <- window
  }
  tibble::tibble(
    homolog_id = paste0("H", seq_along(chrom)),
    chrom = chrom, start = start, end = start + len - 1L, strand = strand,
    identity = identity, source = "kmer",
    build = index_genome_build(genome), sequence = sequence
  )
}

# ---------------------------------------------------------------------------
#  External engines: minimap2 PAF and blast tabular output
# ---------------------------------------------------------------------------
# One minimap2 index per genome FASTA, keyed by the content hash the rest of the
# package uses for indexes (ADR 0005/0010): `declared_index()` owns the name,
# `cache_present()` decides a hit, and a copy of the same FASTA under another
# path or mtime reuses the build instead of paying minutes on a 14 Gb genome.
homolog_mmi_index <- function(genome) {
  src <- genome_fasta_source(genome, "competitive_homologs")
  sha <- index_source_sha256(src$genome)
  if (is.na(sha)) {
    sha <- substr(genome_signature(src$genome), 1L, 16L)
  }
  fs::dir_create(marker_cache_dir())
  prefix <- fs::path(marker_cache_dir(), paste0("mmi-", sha))
  declared_index(prefix, ".mmi")
  mmi <- paste0(prefix, ".mmi")
  if (cache_present(mmi)) {
    return(mmi)
  }
  tmp <- paste0(mmi, ".tmp")
  status <- system2(
    "minimap2",
    c("-d", shQuote(tmp), "-x", "asm10", shQuote(src$fasta)),
    stdout = FALSE, stderr = FALSE
  )
  if (status != 0L || !file.exists(tmp)) {
    unlink(tmp)
    return(NULL)
  }
  file.rename(tmp, mmi)
  mmi
}

homolog_minimap2 <- function(target, genome) {
  genome_fa <- homolog_genome_fasta(genome)
  target_fa <- tempfile(fileext = ".fa")
  on.exit(unlink(target_fa), add = TRUE)
  homolog_query_fasta(homolog_target_seq(target, genome), target_fa)
  ref <- homolog_mmi_index(genome)
  out <- system2(
    "minimap2",
    c("-c", "-x", "asm10", "-t", "1", shQuote(if (is.null(ref)) genome_fa else ref), shQuote(target_fa)),
    stdout = TRUE, stderr = FALSE
  )
  if (!length(out)) {
    return(empty_homologs())
  }
  f <- strsplit(out, "\t", fixed = TRUE)
  f <- f[lengths(f) >= 12L]
  if (!length(f)) {
    return(empty_homologs())
  }
  nmatch <- as.integer(vapply(f, `[[`, character(1), 10L))
  alen <- as.integer(vapply(f, `[[`, character(1), 11L))
  tstart <- as.integer(vapply(f, `[[`, character(1), 8L))
  tend <- as.integer(vapply(f, `[[`, character(1), 9L))
  ok <- !is.na(alen) & alen > 0L
  tibble::tibble(
    homolog_id = NA_character_,
    chrom = genome_chrom_names(genome, vapply(f, `[[`, character(1), 6L)[ok]),
    start = tstart[ok] + 1L, end = tend[ok],
    strand = vapply(f, `[[`, character(1), 5L)[ok],
    identity = nmatch[ok] / alen[ok],
    source = "minimap2", build = index_genome_build(genome),
    sequence = NA_character_
  )
}

homolog_blast <- function(target, genome, max_homologs) {
  # `blast_db` is the index the rest of the package already uses (specificity,
  # the KASP scan); scanning the FASTA with `-subject` ignored it and re-read a
  # genome-sized file on every call.  Build it once beside the FASTA when absent.
  db <- index_attached(genome, "blast_db")
  if (is.null(db)) {
    db <- marker_blast_index(genome)
  }
  target_fa <- tempfile(fileext = ".fa")
  on.exit(unlink(target_fa), add = TRUE)
  homolog_query_fasta(homolog_target_seq(target, genome), target_fa)
  out <- system2(
    "blastn",
    c(
      "-task", "blastn", "-query", shQuote(target_fa), "-db", shQuote(db),
      "-outfmt", shQuote(paste(
        "6 qseqid sseqid pident length mismatch gapopen qstart qend",
        "sstart send evalue bitscore qseq sseq"
      )),
      "-evalue", "1e-5", "-max_target_seqs", as.character(max_homologs * 4L),
      # T22 step 3: blastn is the whole 17 s traps stage; let it use the
      # screen's thread budget instead of one core
      "-num_threads", as.character(blast_threads())
    ),
    stdout = TRUE, stderr = FALSE
  )
  if (!length(out)) {
    return(empty_homologs())
  }
  f <- strsplit(out, "\t", fixed = TRUE)
  f <- f[lengths(f) >= 14L]
  if (!length(f)) {
    return(empty_homologs())
  }
  sstart <- as.integer(vapply(f, `[[`, character(1), 9L))
  send <- as.integer(vapply(f, `[[`, character(1), 10L))
  ops <- lapply(f, function(row) blast_gap_ops(row[[13L]], row[[14L]]))
  tibble::tibble(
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
}

#' Gaps of one BLAST alignment, relative to the subject sequence
#'
#' T17b: qseq/sseq (outfmt fields 13/14) carry the local alignment ops.  A gap
#' in qseq is an insertion in the subject homolog; a gap in sseq is a deletion.
#' Positions are 1-based subject coordinates (the gap sits after that base for
#' a deletion, at the next base for an insertion).
#' @keywords internal
#' @noRd
blast_gap_ops <- function(qseq, sseq) {
  q <- strsplit(toupper(as.character(qseq)), "", fixed = TRUE)[[1L]]
  s <- strsplit(toupper(as.character(sseq)), "", fixed = TRUE)[[1L]]
  if (!length(q) || length(q) != length(s)) {
    return(list(n_ins = 0L, n_del = 0L, positions = integer()))
  }
  subj <- 0L
  pos <- integer()
  n_ins <- 0L
  n_del <- 0L
  for (i in seq_along(q)) {
    if (q[[i]] == "-") {
      n_ins <- n_ins + 1L
      pos <- c(pos, subj + 1L)
    } else if (s[[i]] == "-") {
      n_del <- n_del + 1L
      pos <- c(pos, subj)
    } else {
      subj <- subj + 1L
    }
  }
  list(n_ins = n_ins, n_del = n_del, positions = unique(pos))
}

# ---------------------------------------------------------------------------
#  Shared: drop the target locus, collapse overlaps, fetch plus-strand sequence
# ---------------------------------------------------------------------------
empty_homologs <- function() {
  tibble::tibble(
    homolog_id = character(0), chrom = character(0), start = integer(0),
    end = integer(0), strand = character(0), identity = numeric(0),
    source = character(0), build = character(0), sequence = character(0),
    n_ins = integer(0), n_del = integer(0), indel_positions = list()
  )
}

homolog_dedup <- function(fit, target, genome, min_identity, max_homologs) {
  if (!nrow(fit)) {
    return(empty_homologs())
  }
  if (!"n_ins" %in% names(fit)) fit$n_ins <- 0L
  if (!"n_del" %in% names(fit)) fit$n_del <- 0L
  if (!"indel_positions" %in% names(fit)) fit$indel_positions <- rep(list(integer()), nrow(fit))
  fit <- fit[!is.na(fit$identity) & fit$identity >= min_identity, , drop = FALSE]
  self <- fit$chrom == target$chrom &
    fit$start <= target$end & fit$end >= target$start
  fit <- fit[!self, , drop = FALSE]
  if (!nrow(fit)) {
    return(empty_homologs())
  }
  fit <- fit[order(-fit$identity, fit$start), , drop = FALSE]
  keep <- logical(nrow(fit))
  for (i in seq_len(nrow(fit))) {
    if (i > 1L) {
      overlap <- keep & fit$chrom == fit$chrom[[i]] &
        pmin(fit$end, fit$end[[i]]) >= pmax(fit$start, fit$start[[i]])
      if (any(overlap)) next
    }
    keep[[i]] <- TRUE
  }
  fit <- utils::head(fit[keep, , drop = FALSE], max_homologs)
  # engines without sequence (minimap2/blast) read the plus-strand window here
  if (anyNA(fit$sequence)) {
    chroms <- unique(fit$chrom)
    for (chrom in chroms) {
      idx <- which(fit$chrom == chrom & is.na(fit$sequence))
      seqs <- vapply(idx, function(i) {
        as.character(genome_seq(genome, chrom, fit$start[[i]], fit$end[[i]]))
      }, character(1))
      fit$sequence[idx] <- seqs
    }
  }
  fit$homolog_id <- paste0("H", seq_len(nrow(fit)))
  fit
}

#' Every amplification oligo a marker carries, for the trap screen
#'
#' A KASP assay has three arms; the other chemistries carry a plain pair, ARMS
#' adds two inner primers and castPCR an allele-specific primer. A trap is a
#' homolog a primer could bind, so every amplification oligo is screened - not
#' only the KASP trio.
#' @keywords internal
#' @noRd
trap_screen_primers <- function(assay) {
  if (is.null(assay)) {
    return(NULL)
  }
  if (system_kasp_like(assay)) {
    a <- assay$assay
    return(c(
      AS_ref = as.character(a$as_ref[[1L]]),
      AS_alt = as.character(a$as_alt[[1L]]),
      COM = as.character(a$com[[1L]])
    ))
  }
  p <- system_primer_pair(assay)
  out <- if (is.null(p)) character() else c(F = p[["F"]], R = p[["R"]])
  inner <- assay$inner
  if (is.list(inner)) {
    add <- c(
      if (is.list(inner$ref)) as.character(inner$ref$primer) else character(),
      if (is.list(inner$alt)) as.character(inner$alt$primer) else character()
    )
    if (length(add) == 2L) names(add) <- c("inner_ref", "inner_alt")
    out <- c(out, add)
  }
  asp <- assay$primers$as_primer %||% assay$asp
  if (!is.null(asp)) out <- c(out, ASP = as.character(asp))
  out <- out[!is.na(out) & nzchar(out)]
  if (!length(out)) NULL else out
}

#' Local alignment of one primer against one trap sequence (T17b)
#'
#' A small Smith-Waterman pass (match +2, mismatch -3, gap -4) used only when
#' the exact/1-mismatch scan finds nothing, to tell a gapped footprint (an
#' indel inside the primer site: the primer does not bind) from a real site.
#' @keywords internal
#' @noRd
trap_local_align <- function(pattern, seq, match = 2L, mismatch = -3L, gap = -4L) {
  a <- strsplit(toupper(as.character(pattern)), "", fixed = TRUE)[[1L]]
  b <- strsplit(toupper(as.character(seq)), "", fixed = TRUE)[[1L]]
  n <- length(a)
  m <- length(b)
  # semi-global: the whole primer is aligned (first column gap*i), the trap
  # sequence may start anywhere (first row 0), and the best end is in the last
  # primer row - so a deletion inside the footprint is one gapped alignment
  dp <- matrix(0L, n + 1L, m + 1L)
  for (i in seq_len(n)) dp[i + 1L, 1L] <- gap * i
  for (i in seq_len(n)) {
    for (j in seq_len(m)) {
      score <- if (identical(a[[i]], b[[j]])) match else mismatch
      dp[i + 1L, j + 1L] <- max(
        dp[i, j] + score,
        dp[i, j + 1L] + gap, dp[i + 1L, j] + gap
      )
    }
  }
  last <- dp[n + 1L, -1L]
  jj <- which.max(last)
  if (!length(jj) || last[[jj]] < gap * n) {
    return(list(gaps = 0L, coverage = 0, mismatches = n, positions = integer(), j = NA_integer_))
  }
  ii <- n
  ra <- character()
  rb <- character()
  pos <- integer()
  gaps <- 0L
  mismatches <- 0L
  while (ii > 0L) {
    if (jj > 0L) {
      score <- if (identical(a[[ii]], b[[jj]])) match else mismatch
      if (dp[ii + 1L, jj + 1L] == dp[ii, jj] + score) {
        ra <- c(a[[ii]], ra)
        rb <- c(b[[jj]], rb)
        if (!identical(a[[ii]], b[[jj]])) mismatches <- mismatches + 1L
        ii <- ii - 1L
        jj <- jj - 1L
        next
      }
    }
    if (jj > 0L && dp[ii + 1L, jj + 1L] == dp[ii + 1L, jj] + gap) {
      ra <- c(a[[ii]], ra)
      rb <- c("-", rb)
      gaps <- gaps + 1L
      pos <- c(jj + 1L, pos)
      ii <- ii - 1L
    } else if (jj > 0L) {
      ra <- c("-", ra)
      rb <- c(b[[jj]], rb)
      gaps <- gaps + 1L
      pos <- c(jj, pos)
      jj <- jj - 1L
    } else {
      ra <- c(a[[ii]], ra)
      rb <- c("-", rb)
      gaps <- gaps + 1L
      pos <- c(1L, pos)
      ii <- ii - 1L
    }
  }
  list(
    gaps = gaps,
    coverage = nchar(gsub("-", "", paste0(ra, collapse = ""))),
    mismatches = mismatches, positions = unique(pos),
    j = if (jj + 1L >= 1L) as.integer(jj + 1L) else NA_integer_
  )
}

#' Which assay primers land on a homolog trap (internal)
#'
#' Searches each of the three KASP primers, and its reverse complement, in every
#' trap sequence at most `max_mismatch` mismatches away.  The trap sequence is
#' the plus-strand interval, so a hit maps straight back to `start + pos - 1`.
#'
#' @param assay a `marker_assay`.
#' @param traps a `homolog_set` (or any data frame with `sequence`).
#' @param max_mismatch non-negative whole number.
#' @return a tibble of hits (`primer`, `homolog_id`, `chrom`, `start`, `end`,
#'   `strand`, `mismatches`); zero rows when nothing lands.
#' @keywords internal
#' @noRd
homolog_trap_hits <- function(assay, traps, max_mismatch = 1L) {
  bad_mismatch <- length(max_mismatch) != 1L || !is.numeric(max_mismatch) ||
    is.na(max_mismatch) || max_mismatch < 0 || max_mismatch != floor(max_mismatch)
  if (bad_mismatch) {
    abort_msg("`max_mismatch` must be one non-negative whole number; got {format(max_mismatch)}.")
  }
  if (is.null(traps) || !nrow(traps)) {
    return(homolog_hit_table())
  }
  need_cols(traps, "sequence", arg = "traps")
  primers <- trap_screen_primers(assay)
  if (is.null(primers) || !length(primers)) {
    return(homolog_hit_table())
  }
  out <- list()
  # T22: precompute the reverse complements and the per-strand pattern objects
  # once, not inside every trap x primer x strand iteration
  rc_patterns <- vapply(primers, function(p) {
    as.character(Biostrings::reverseComplement(Biostrings::DNAString(p)))
  }, character(1))
  pat_objs <- stats::setNames(lapply(names(primers), function(nm) {
    list(
      "+" = Biostrings::DNAString(primers[[nm]]),
      "-" = Biostrings::DNAString(rc_patterns[[nm]])
    )
  }), names(primers))
  n_ins_t <- if ("n_ins" %in% names(traps)) as.integer(traps$n_ins) else rep(0L, nrow(traps))
  n_del_t <- if ("n_del" %in% names(traps)) as.integer(traps$n_del) else rep(0L, nrow(traps))
  for (t in seq_len(nrow(traps))) {
    seq_chr <- as.character(traps$sequence[[t]])
    seq_dss <- Biostrings::DNAStringSet(seq_chr)
    seq <- Biostrings::DNAString(seq_chr)
    if (nchar(seq_chr) == 0L) next
    chr <- if ("chrom" %in% names(traps)) as.character(traps$chrom[[t]]) else NA_character_
    hid <- if ("homolog_id" %in% names(traps)) as.character(traps$homolog_id[[t]]) else NA_character_
    trap_start <- if ("start" %in% names(traps)) as.integer(traps$start[[t]]) else NA_integer_
    for (nm in names(primers)) {
      primer <- primers[[nm]]
      for (strand in c("+", "-")) {
        pattern <- if (strand == "+") primer else rc_patterns[[nm]]
        hits <- Biostrings::vmatchPattern(
          pat_objs[[nm]][[strand]], seq_dss,
          max.mismatch = max_mismatch, fixed = TRUE
        )[[1L]]
        if (length(hits)) {
          hit_start <- IRanges::start(hits)
          hit_end <- IRanges::end(hits)
          window <- vapply(seq_along(hits), function(i) {
            as.character(Biostrings::subseq(seq, hit_start[[i]], hit_end[[i]]))
          }, character(1))
          mismatches <- vapply(seq_along(hits), function(i) {
            sum(strsplit(window[[i]], "")[[1L]] != strsplit(pattern, "")[[1L]])
          }, integer(1))
          out[[length(out) + 1L]] <- tibble::tibble(
            primer = nm, homolog_id = hid, chrom = chr,
            start = if (!is.na(trap_start)) as.integer(trap_start + hit_start - 1L) else NA_integer_,
            end = if (!is.na(trap_start)) as.integer(trap_start + hit_end - 1L) else NA_integer_,
            strand = strand, mismatches = mismatches,
            class = ifelse(mismatches == 0L, "exact", "mismatch"),
            cause = NA_character_, bind = TRUE, gap_position = NA_integer_,
            n_ins = n_ins_t[[t]], n_del = n_del_t[[t]],
            amplicon_delta_bp = n_ins_t[[t]] - n_del_t[[t]]
          )
          next
        }
        # no exact/1-mismatch site: a gapped footprint alignment is a trap
        # that does not bind; report it with cause "indel", never as a mismatch
        la <- trap_local_align(pattern, seq_chr)
        ok_gapped <- la$gaps > 0L && la$mismatches <= max_mismatch &&
          la$coverage >= 0.7 * nchar(pattern)
        if (ok_gapped) {
          out[[length(out) + 1L]] <- tibble::tibble(
            primer = nm, homolog_id = hid, chrom = chr,
            start = if (!is.na(trap_start) && !is.na(la$j)) {
              as.integer(trap_start + la$j - 1L)
            } else {
              NA_integer_
            },
            end = if (!is.na(trap_start) && !is.na(la$j)) {
              as.integer(trap_start + la$j + nchar(pattern) - 1L)
            } else {
              NA_integer_
            },
            strand = strand, mismatches = NA_integer_,
            class = "gapped", cause = "indel", bind = FALSE,
            gap_position = if (length(la$positions)) as.integer(la$positions[[1L]]) else NA_integer_,
            n_ins = n_ins_t[[t]], n_del = n_del_t[[t]],
            amplicon_delta_bp = n_ins_t[[t]] - n_del_t[[t]]
          )
        }
      }
    }
  }
  if (!length(out)) {
    return(homolog_hit_table())
  }
  dplyr::distinct(dplyr::bind_rows(out))
}

homolog_hit_table <- function() {
  tibble::tibble(
    primer = character(0), homolog_id = character(0), chrom = character(0),
    start = integer(0), end = integer(0), strand = character(0),
    mismatches = integer(0), class = character(0), cause = character(0),
    bind = logical(0), gap_position = integer(0), n_ins = integer(0),
    n_del = integer(0), amplicon_delta_bp = integer(0)
  )
}


# The verdict side of a trap hit, split out so each policy is unit-testable.
# One short English reason for the verdict note.
homolog_trap_note <- function(hits) {
  hits <- hits[order(hits$primer, hits$homolog_id, hits$mismatches), , drop = FALSE]
  hits <- hits[!duplicated(paste(hits$primer, hits$homolog_id)), , drop = FALSE]
  parts <- vapply(seq_len(nrow(hits)), function(i) {
    sprintf(
      "%s hits homolog %s (%d mismatch%s)",
      hits$primer[[i]], hits$homolog_id[[i]], hits$mismatches[[i]],
      if (hits$mismatches[[i]] == 1L) "" else "es"
    )
  }, character(1))
  paste0("homolog trap: ", paste(parts, collapse = "; "))
}
