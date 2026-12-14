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
  unname(marker_primers(m))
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
#' `blast_primers()` refuses a database prefix that is not itself a file, and a
#' `marker_genome` may name the built prefix, so the query asks rBLAST directly.
#' @keywords internal
#' @noRd
screen_blast_query <- function(patterns, ids, db) {
  rlang::check_installed("rBLAST", reason = gettext("for the indexed genome scan"))
  open <- with_blast(rBLAST::blast(db, type = "blastn"))
  with_blast(stats::predict(
    open,
    newdata = Biostrings::DNAStringSet(stats::setNames(patterns, ids)),
    BLAST_args = c("-task", "blastn-short", "-word_size", "7", "-dust", "no")
  ))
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
screen_blast_sites <- function(bl, patterns, ids, seeds, chroms) {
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
  chr <- function(v) as.character(v)
  int <- function(v) suppressWarnings(as.integer(v))
  k <- match(chr(bl$qseqid), ids)
  pat <- patterns[k]
  len <- int(bl$length)
  mism <- int(bl$mismatch)
  gaps <- int(bl$gapopen)
  qs <- int(bl$qstart)
  qe <- int(bl$qend)
  a <- int(bl$sstart)
  b <- int(bl$send)
  chrom <- chr(bl$sseqid)
  keep <- !is.na(k) & !is.na(len) & !is.na(mism) & !is.na(gaps) &
    !is.na(qs) & !is.na(qe) & !is.na(a) & !is.na(b) &
    mism == 0L & gaps == 0L & len == nchar(pat) & qs == 1L & qe == len &
    (pat %in% seeds | a <= b) & !is.na(chrom) & chrom %in% chroms
  out <- fill_empty(out)
  if (!any(keep)) {
    return(out)
  }
  d <- tibble::tibble(
    pattern = pat[keep], chrom = chrom[keep],
    start = pmin(a[keep], b[keep]), end = pmax(a[keep], b[keep])
  )
  groups <- split(seq_len(nrow(d)), paste(d$pattern, d$chrom, sep = "\r"))
  for (idx in groups) {
    i <- idx[[1L]]
    out[[d$pattern[[i]]]][[d$chrom[[i]]]] <- IRanges::reduce(
      IRanges::IRanges(d$start[idx], d$end[idx])
    )
  }
  out
}

#' One rBLAST pass over every pattern, as per-pattern per-chromosome ranges
#'
#' `blastn` reports plus-strand coordinates for an alignment on either strand,
#' so a full-primer pattern keeps only its plus-strand alignments (the minus
#' occurrences are carried by the pattern's reverse complement).  A seed is
#' counted on both strands, because the specificity count is both-strand.
#' @keywords internal
#' @noRd
screen_blast_hits <- function(patterns, seeds, genome) {
  chroms <- genome_chroms(genome)
  out <- stats::setNames(
    lapply(patterns, function(p) stats::setNames(vector("list", length(chroms)), chroms)),
    patterns
  )
  db <- genome$blast_db
  if (length(db) != 1L || !is.character(db) || !nzchar(db)) {
    return(NULL)
  }
  ids <- paste0("p", seq_along(patterns))
  count_genome_blast(genome)
  bl <- tryCatch(screen_blast_query(patterns, ids, db), error = function(e) NULL)
  if (is.null(bl) || !nrow(bl)) {
    return(out)
  }
  screen_blast_sites(bl, patterns, ids, seeds, chroms)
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
    dropped = dropped, dropped_primers = dropped_primers
  )
  if (!length(used)) {
    return(list(markers = markers, counters = counters, rejected = rejected))
  }

  scanning <- screen_engine(genome)
  rc <- vapply(used, screen_rc, character(1))
  seeds <- unname(substr(used, nchar(used) - SEED_K + 1L, nchar(used)))
  # a plus-only engine needs the reverse complement as its own pattern; BLAST
  # already searches both strands, so adding it there would count every seed
  # twice
  seed_rc <- if (isTRUE(scanning$both_strands)) character(0) else vapply(seeds, screen_rc, character(1))
  patterns <- unique(c(used, rc, seeds, seed_rc))
  # BLAST and bowtie answer the shipped screen exactly; the in-memory seed tier
  # counts one-mismatch hits, so only that engine takes the wider radius (its
  # exact products are filtered back out below)
  radius <- if (isTRUE(scanning$both_strands) || identical(scanning$scan, "whole-primer")) {
    0L
  } else {
    max(1L, as.integer(SEED_MISMATCH))
  }
  hits <- if (identical(scanning$engine, "BLAST+")) {
    screen_blast_hits(patterns, seeds, genome)
  } else {
    NULL
  }
  if (is.null(hits)) {
    hits <- pattern_hits_batch(patterns, genome, radius, BPPARAM = BPPARAM)
  }
  counters$genome_screens <- 1L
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
  exact <- function(tbl) tbl[tbl$n_mismatch == 0L, , drop = FALSE]

  # A count is a count of occurrences, so it reads the ranges the search
  # returned.  Profiling them against the plus footprint would score a
  # minus-strand hit as a mismatch and answer zero on BLAST.
  hits_n <- function(pattern) {
    sum(vapply(hits[[pattern]], length, integer(1)))
  }
  seed_counts <- function(seed) {
    n <- hits_n(seed)
    if (!isTRUE(scanning$both_strands)) n <- n + hits_n(screen_rc(seed))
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
      fh <- exact(hit_table(f, "f"))
      rh <- exact(hit_table(screen_rc(r), "r"))
      out <- pcr_products_from_hits(
        fh, rh, genome_chroms(genome), f, r, BPPARAM
      )
      finish_pcr_products(out, specificity_policy("pcr"))
    })
    off <- stats::setNames(
      lapply(p, function(one) exact(hit_table(one, "f"))),
      names(p)
    )
    m$products <- products
    # an off-target is a site beyond the intended one (T8)
    strand_m <- as.character((m$assay$strand %||% "+")[[1L]])
    com_span <- if (!is.null(m$assay$com_start) && !is.na(m$assay$com_start[[1L]])) {
      c(as.integer(m$assay$com_start[[1L]]), as.integer(m$assay$com_end[[1L]]))
    } else {
      NULL
    }
    ot <- lapply(names(off), function(nm) {
      exact_off_targets(
        off[[nm]], intended_site_mask(off[[nm]], nm, m$snp, strand_m, com_span)
      )
    })
    names(ot) <- names(off)
    m$off_targets <- off
    m$off_target_counts <- vapply(ot, `[[`, integer(1), "count")
    m$intended_sites <- vapply(ot, `[[`, logical(1), "intended")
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
        counts <- vapply(unname(substr(p, nchar(p) - SEED_K + 1L, nchar(p))), seed_counts, integer(1))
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
            seed_counts(unname(substr(one, nchar(one) - SEED_K + 1L, nchar(one))))
          }
        }, integer(1)))
      )
    }
    markers[[nm]] <- m
  }
  list(markers = markers, counters = counters, rejected = rejected)
}
