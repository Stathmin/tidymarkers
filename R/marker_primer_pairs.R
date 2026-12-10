# =============================================================================
#  marker_primer_pairs.R  --  generic PCR primer-pair primitives (marker-agnostic)
# =============================================================================
#  Every marker family here (KASP, CAPS/dCAPS, tetra-primer ARMS) ends up
#  scanning for primers that pass the same composition filters and pairing them
#  across a product window.  That scan used to be copy-pasted three times; this
#  is the one place it lives.  It is deliberately marker-agnostic: no KASP
#  3'-anchor, no restriction logic - just "candidate primers of these lengths at
#  these positions, GC/Tm-screened, paired by Tm balance".
# =============================================================================

#' The physical sanity window every scheme's primers share
#'
#' A scheme's gate floor may widen its *design* window; it must not widen what
#' counts as an oligo.  A "primer" with a Tm of 99 C, a GC fraction of 0.02 or a
#' five-base homopolymer is not a primer at any gate floor, so it is rejected
#' here, before the ladder ranks it and before any genome screen can be paid for.
#' `max_run` follows the package rule: a run of `max_run` identical bases is
#' already rejected (the longest tolerated run is `max_run - 1`).
#' @keywords internal
#' @noRd
PRIMER_SANITY <- list(length = c(15L, 35L), tm = c(35, 75), gc = c(0.15, 0.85), max_run = 4L)

#' The physical sanity gate a candidate grid fails, one name per rejected row
#'
#' Reads the metrics a grid carries (`primer`/`primer_f`/`primer_r` with their
#' `tm`, `gc`; the ARMS quartet; CAPS' `primers` pair list) and answers the
#' first gate each row fails, in the order length -> GC -> Tm -> homopolymer.  A
#' metric the grid does not record is unknown and is left to the scheme filter
#' that built the primer; the sequence is always checked.  Cost is one regex per
#' oligo: no Tm is computed here, so the gate never turns a design into a scan.
#' @param grid a candidate grid (one row per candidate).
#' @param window the physical window (see `PRIMER_SANITY`).
#' @return a character vector, `NA` where the row is sane.
#' @keywords internal
#' @noRd
primer_sanity_gate <- function(grid, window = PRIMER_SANITY) {
  n <- nrow(grid)
  gate <- rep(NA_character_, n)
  if (!n) {
    return(gate)
  }
  mark <- function(gate, bad, name) {
    bad[is.na(bad)] <- FALSE
    gate[bad & is.na(gate)] <- name
    gate
  }
  probe <- function(gate, seq, tm = NULL, gc = NULL) {
    seq <- as.character(seq)
    len <- nchar(seq)
    gate <- mark(gate, !is.na(len) & (len < window$length[1L] | len > window$length[2L]), "length")
    if (!is.null(gc)) {
      gate <- mark(gate, gc < window$gc[1L] | gc > window$gc[2L], "gc")
    }
    if (!is.null(tm)) {
      gate <- mark(gate, tm < window$tm[1L] | tm > window$tm[2L], "tm")
    }
    mark(gate, has_run(seq, window$max_run), "homopolymer")
  }
  for (sfx in c("_f", "_r")) {
    col <- paste0("primer", sfx)
    if (col %in% names(grid)) {
      gate <- probe(
        gate, grid[[col]],
        if (paste0("tm", sfx) %in% names(grid)) grid[[paste0("tm", sfx)]],
        if (paste0("gc", sfx) %in% names(grid)) grid[[paste0("gc", sfx)]]
      )
    }
  }
  if ("primer" %in% names(grid)) {
    gate <- probe(
      gate, grid$primer,
      if ("tm" %in% names(grid)) grid$tm,
      if ("gc" %in% names(grid)) grid$gc
    )
  }
  for (col in c("outer_forward", "outer_reverse", "ref_primer", "alt_primer")) {
    if (col %in% names(grid)) {
      gate <- probe(gate, grid[[col]])
    }
  }
  if ("primers" %in% names(grid)) {
    p <- grid$primers
    gate <- probe(
      gate,
      vapply(p, function(b) as.character(b$forward %||% NA_character_), character(1)),
      vapply(p, function(b) as.numeric(b$tm_f %||% NA_real_), numeric(1))
    )
    gate <- probe(
      gate,
      vapply(p, function(b) as.character(b$reverse %||% NA_character_), character(1)),
      vapply(p, function(b) as.numeric(b$tm_r %||% NA_real_), numeric(1))
    )
  }
  gate
}

#' A GC/Tm-screened grid of candidate primers along one strand
#'
#' Builds every (start, length) primer on `seq`, takes the reverse complement for
#' the `"-"` strand, and keeps those free of homopolymer runs / SSRs and inside
#' the GC and Tm windows.  `start`/`end` are always plus-strand coordinates, so a
#' reverse primer's `start` is still left of its `end`.
#' @param seq the template (plus strand).
#' @param starts 1-based plus-strand start positions to try.
#' @param lengths primer lengths to try, as positive whole numbers.
#' @param strand `"+"` (primer equals the plus strand) or `"-"` (reverse
#'   complement).
#' @param tm_range,gc_range accepted windows.
#' @param conditions reaction conditions for [primer_tm()] (`NULL` = the
#'   historical 50 mM Na / 37 C buffer).  Only the buffer fields of `conditions`
#'   enter the nearest-neighbour Tm.
#' @return tibble with `start`, `len`, `end`, `primer`, `tm`, `gc`.
#' @keywords internal
#' @noRd
primer_candidates <- function(seq, starts, lengths, strand = c("+", "-"), tm_range, gc_range,
                              conditions = NULL) {
  strand <- match.arg(strand)
  s <- as.character(seq)
  n <- nchar(s)
  # `stringr::str_sub()` truncates a fractional end, so 20.9 built a 20 nt
  # primer while the row reported `len` 20.9 and a 200.9 `end` (ADR 0056).
  # The callers are internal, but the exported designers pass their `lengths`
  # straight through.
  lengths <- check_nucleotide_length(lengths, "lengths", multi = TRUE)
  d <- tidyr::crossing(start = starts, len = lengths) |>
    dplyr::filter(.data$start >= 1L, .data$start + .data$len - 1L <= n) |>
    dplyr::mutate(
      primer = stringr::str_sub(s, .data$start, .data$start + .data$len - 1L),
      end = .data$start + .data$len - 1L
    )
  if (!nrow(d)) {
    # no candidate start: an empty set has no primer to score, and the Tm
    # engine raises on an empty sequence
    return(d)
  }
  # ADR 0128 says the design path keeps an IUPAC letter away from the Tm
  # boundary; it did so only for the allele it writes, not for the template it
  # scans.  A reference gap (`N`) inside a 500 bp flank reached `primer_tm()`
  # and aborted the whole design with "Oligo 1 has `N`" (ADR 0156).  A window
  # the grid cannot read is not a candidate primer, so drop the row and keep
  # scanning the other windows.  `I` is in the Tm alphabet but not in
  # Biostrings' complement table, so a minus-strand window holding one failed
  # in `reverseComplement()`; the class is ACGT on both strands.
  d <- dplyr::filter(d, grepl("^[ACGTacgt]+$", .data$primer))
  if (!nrow(d)) {
    return(d)
  }
  if (identical(strand, "-")) {
    d$primer <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(d$primer)))
  }
  d <- dplyr::filter(d, !has_run(.data$primer), !has_repeat(.data$primer))
  if (!nrow(d)) {
    return(d)
  }
  d$tm <- primer_tm(d$primer, conditions = conditions)
  d$gc <- gc_frac(d$primer)
  # the physical sanity window applies before (and independently of) the
  # scheme's own window: a wide `tm_range` must not admit a non-primer
  d <- dplyr::filter(
    d, dplyr::between(.data$tm, PRIMER_SANITY$tm[1L], PRIMER_SANITY$tm[2L]),
    dplyr::between(.data$gc, PRIMER_SANITY$gc[1L], PRIMER_SANITY$gc[2L])
  )
  dplyr::filter(
    d, dplyr::between(.data$tm, tm_range[1L], tm_range[2L]),
    dplyr::between(.data$gc, gc_range[1L], gc_range[2L])
  )
}

#' A `primer_candidates()` grid that treats "all filtered out" as empty
#'
#' The shared screener fails inside `primer_tm()` when every candidate is
#' removed by the homopolymer / SSR filter, and the two isothermal arms (LAMP,
#' RPA) probe windows narrow enough for that.  An empty grid is returned
#' instead, with the columns the callers index.  `strand` is required so a new
#' call site cannot shift the windows into its place.
#' @param seq,starts,lengths,strand,tm_range,gc_range,conditions see
#'   `primer_candidates()`.
#' @keywords internal
#' @noRd
safe_candidates <- function(seq, starts, lengths, strand, tm_range, gc_range,
                            conditions = NULL) {
  empty <- tibble::tibble(
    start = integer(0), len = integer(0), end = integer(0),
    primer = character(0), tm = numeric(0), gc = numeric(0)
  )
  out <- tryCatch(
    primer_candidates(seq, starts, lengths, strand, tm_range, gc_range,
      conditions = conditions
    ),
    error = function(e) NULL
  )
  if (is.null(out)) empty else out
}

#' A GC/Tm-screened grid of plus-strand probes spanning a position
#'
#' The shared enumeration behind the hydrolysis-probe schemes (TaqMan, castPCR):
#' every (start, length) plus-strand window whose span covers `snp_i`, GC/Tm/
#' composition-screened by `primer_candidates()`.  Callers add their own extra
#' filters (e.g. no 5'-G) and ranking.
#' @param seq the template (plus strand).
#' @param snp_i 1-based variant position on `seq`.
#' @param lengths probe lengths to try.
#' @param tm_range,gc_range accepted windows.
#' @param conditions reaction conditions for [primer_tm()] (see
#'   `primer_candidates()`; `NULL` keeps the historical buffer).
#' @return a tibble (see `primer_candidates()`), possibly zero rows.
#' @keywords internal
#' @noRd
spanning_probe_candidates <- function(seq, snp_i, lengths, tm_range, gc_range,
                                      conditions = NULL) {
  n <- nchar(as.character(seq))
  starts <- seq.int(max(1L, snp_i - max(lengths) + 1L), min(n, snp_i))
  primer_candidates(seq, starts, lengths, "+", tm_range, gc_range,
    conditions = conditions
  ) |>
    dplyr::filter(.data$start <= snp_i, .data$end >= snp_i)
}

#' The best Tm-balanced forward x reverse pair in a product window
#'
#' `fwd` must be a `"+"` candidate set, `rev` a `"-"` set (plus-strand
#' coordinates).  Returns the one with the closest Tm within the product window,
#' or `NULL`.
#'
#' `min_gap` requires at least that many bases between the forward primer's end
#' and the reverse primer's start.  castPCR needs it to leave room for the locus
#' probe; every other caller leaves it at `0L`, which adds no column and no
#' filter, so the row schema is unchanged.
#' @keywords internal
#' @noRd
pick_primer_pair <- function(fwd, rev, min_product, max_product, min_gap = 0L) {
  if (!nrow(fwd) || !nrow(rev)) {
    return(NULL)
  }
  pairs <- dplyr::cross_join(fwd, rev, suffix = c("_f", "_r")) |>
    dplyr::mutate(
      product = .data$end_r - .data$start_f + 1L,
      dtm = abs(.data$tm_f - .data$tm_r)
    ) |>
    dplyr::filter(dplyr::between(.data$product, min_product, max_product))
  if (min_gap > 0L) {
    pairs <- pairs |>
      dplyr::mutate(gap = .data$start_r - .data$end_f - 1L) |>
      dplyr::filter(.data$gap >= min_gap)
  }
  if (!nrow(pairs)) {
    return(NULL)
  }
  pairs[order(pairs$dtm, pairs$product), ][1L, ]
}

#' One pair row as the marker-facing list
#' @keywords internal
#' @noRd
pair_to_list <- function(b) {
  list(
    forward = b$primer_f, reverse = b$primer_r,
    start = b$start_f, end = b$end_r, product = b$product,
    tm_f = b$tm_f, tm_r = b$tm_r
  )
}

#' A flanking primer pair with both primers outside a region
#'
#' The generic outer pair (used by [design_arms_marker()]): a forward primer
#' ending before `lo` and a reverse primer starting after `hi`.
#' @keywords internal
#' @noRd
design_flanking_pair <- function(seq, lo, hi, lengths = 18:25,
                                 min_product = 200L, max_product = 800L,
                                 tm_range = KASP_LIMITS$com_tm, gc_range = KASP_LIMITS$gc) {
  # every caller's window is judged here, at the primitive that hands it to
  # primer_candidates()/pick_primer_pair(), so no scheme can bypass the rule
  # (ADR 0088, ZV118; amplicon window ADR 0091, ZV121)
  tm_range <- check_window(tm_range, "tm_range")
  gc_range <- check_window(gc_range, "gc_range", unit = c(0, 1))
  prod <- check_window_pair(min_product, max_product, "min_product", "max_product")
  min_product <- prod[[1L]]
  max_product <- prod[[2L]]
  n <- nchar(as.character(seq))
  if (lo <= 1L || hi >= n) {
    return(NULL)
  }
  fwd <- primer_candidates(seq, seq_len(lo - 1L), lengths, "+", tm_range, gc_range) |>
    dplyr::filter(.data$end < lo)
  rev <- primer_candidates(seq, seq.int(hi + 1L, n), lengths, "-", tm_range, gc_range)
  b <- pick_primer_pair(dplyr::filter(fwd, .data$end < hi), rev, min_product, max_product)
  if (is.null(b)) {
    return(NULL)
  }
  pair_to_list(b)
}

#' A primer pair around a short restricted region, both orientations
#'
#' One primer of the pair *covers* `[lo, hi]` (the site a primer introduces or the
#' cut an enzyme makes) and extends to a flanking mate on the other side; both
#' orientations (forward/covering, reverse/covering) are tried and the best
#' Tm-balanced valid pair is returned.  Used by CAPS/dCAPS.
#' @keywords internal
#' @noRd
design_site_pair <- function(seq, lo, hi, site_lengths = 18:28, mate_lengths = 18:25,
                             min_product = 120L, max_product = 1200L,
                             tm_range = KASP_LIMITS$as_tm, gc_range = KASP_LIMITS$gc) {
  # the same primitive-level rule as design_flanking_pair() (ADR 0088, ZV118;
  # amplicon window ADR 0091, ZV121)
  tm_range <- check_window(tm_range, "tm_range")
  gc_range <- check_window(gc_range, "gc_range", unit = c(0, 1))
  prod <- check_window_pair(min_product, max_product, "min_product", "max_product")
  min_product <- prod[[1L]]
  max_product <- prod[[2L]]
  n <- nchar(as.character(seq))
  if (lo <= 1L || hi >= n) {
    return(NULL)
  }
  s_starts <- seq.int(max(1L, lo - max(site_lengths) + 1L), lo)
  cover_f <- primer_candidates(seq, s_starts, site_lengths, "+", tm_range, gc_range) |>
    dplyr::filter(.data$end >= hi)
  cover_r <- primer_candidates(seq, s_starts, site_lengths, "-", tm_range, gc_range) |>
    dplyr::filter(.data$end >= hi)
  mate_r <- primer_candidates(seq, seq.int(hi + 1L, n), mate_lengths, "-", tm_range, gc_range)
  mate_f <- primer_candidates(seq, seq_len(lo - 1L), mate_lengths, "+", tm_range, gc_range) |>
    dplyr::filter(.data$end < lo)
  p1 <- pick_primer_pair(cover_f, mate_r, min_product, max_product)
  p2 <- pick_primer_pair(mate_f, cover_r, min_product, max_product)
  cand <- dplyr::bind_rows(p1, p2)
  if (!nrow(cand)) {
    return(NULL)
  }
  pair_to_list(cand[which.min(abs(cand$tm_f - cand$tm_r)), ])
}
