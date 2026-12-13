# =============================================================================
#  marker_suite.R  --  choose one designed candidate per allele, with reasons
# =============================================================================
#  The system keeps every candidate a designer graded (marker$pair_candidates,
#  marker$com_candidates) together with that candidate's registry status, the
#  hits the one system-wide screen counted, and its cost.  This file turns that
#  table into a suite: one candidate per allele, chosen so the alleles are
#  distinguishable by their signal vectors (which arms product, at which width),
#  then by worst-case separation, then by cost.  A shared COM is a bonus.
#
#  No gate is re-run per combination: the status is read from the table (C).
# =============================================================================

#' A candidate's signal vector on one haplotype window
#'
#' KASP: width of the REF-arm pair and of the ALT-arm pair.  A pair scheme: the
#' pair's width.  `0` marks "no product", so the vector keeps its length.
#' @keywords internal
#' @noRd
suite_signal_row <- function(seq, cand, strand = "+", max_mismatch = 0L) {
  width <- function(f, r) {
    res <- tryCatch(
      suppressWarnings(
        in_silico_pcr(
          f, r,
          # an unnamed set has no chromosome to pair on: the hit table drops
          # every product, so the signal would read 0 for a real amplicon
          Biostrings::DNAStringSet(stats::setNames(seq, "Chr")),
          max_mismatch = max_mismatch
        )
      ),
      error = function(e) NULL
    )
    if (is.null(res) || !nrow(res)) {
      return(0L)
    }
    res <- res[res$n_mismatch <= max_mismatch, , drop = FALSE]
    if (!nrow(res)) 0L else as.integer(res$width[[1L]])
  }
  if (all(c("as_ref", "as_alt", "com") %in% names(cand))) {
    f_ok <- !is.na(cand$as_ref) && nzchar(cand$as_ref)
    a_ok <- !is.na(cand$as_alt) && nzchar(cand$as_alt)
    c_ok <- !is.na(cand$com) && nzchar(cand$com)
    # a minus-strand AS primer is the reverse primer of the pair
    f1 <- if (identical(strand, "-")) cand$com[[1L]] else cand$as_ref[[1L]]
    r1 <- if (identical(strand, "-")) cand$as_ref[[1L]] else cand$com[[1L]]
    f2 <- if (identical(strand, "-")) cand$com[[1L]] else cand$as_alt[[1L]]
    r2 <- if (identical(strand, "-")) cand$as_alt[[1L]] else cand$com[[1L]]
    ref <- if (f_ok && c_ok) width(f1, r1) else 0L
    alt <- if (a_ok && c_ok) width(f2, r2) else 0L
    return(c(ref = ref, alt = alt))
  }
  if (all(c("forward", "reverse") %in% names(cand))) {
    return(c(pair = width(cand$forward[[1L]], cand$reverse[[1L]])))
  }
  c(none = 0L)
}

#' A CAPS candidate's digest signature on every allele
#'
#' The amplicon is the candidate pair's own product on that haplotype; a dCAPS
#' pair has its primer bases written in first.  The signature is the sorted
#' fragment vector (`NA` when the pair does not product).
#' @keywords internal
#' @noRd
suite_caps_signal <- function(d, win, cand) {
  f <- as.character(cand$forward[[1L]])
  r <- as.character(cand$reverse[[1L]])
  radius <- if (isTRUE(d$dcaps)) 1L else 0L
  en <- tibble::tibble(
    enzyme = as.character(d$enzyme),
    site = as.character(d$site$motif[[1L]]),
    cut = as.integer(d$site$cut[[1L]])
  )
  vapply(seq_along(win$seq), function(i) {
    s <- as.character(win$seq[[i]])
    res <- tryCatch(
      suppressWarnings(
        in_silico_pcr(
          f, r, Biostrings::DNAStringSet(stats::setNames(s, "Chr")),
          max_mismatch = radius
        )
      ),
      error = function(e) NULL
    )
    if (is.null(res) || !nrow(res)) {
      return(NA_character_)
    }
    res <- res[res$n_mismatch <= radius, , drop = FALSE]
    if (!nrow(res)) {
      return(NA_character_)
    }
    amp <- substr(s, res$start[[1L]], res$end[[1L]])
    if (isTRUE(d$dcaps)) {
      amp <- caps_write_primer(amp, f, "+")
      amp <- caps_write_primer(amp, r, "-")
    }
    fr <- caps_fragments(amp, en)$fragments[[1L]]
    if (!length(fr)) NA_character_ else paste(sort(as.integer(fr)), collapse = "+")
  }, character(1))
}

#' The signals every allele shows for one candidate
#' @keywords internal
#' @noRd
suite_candidate_signal <- function(genome, al, design, cand, flank) {
  d <- design
  if (is.null(d$snp)) {
    return(NULL)
  }
  win <- system_haplotype_windows(
    genome, al,
    tibble::tibble(
      chrom = as.character(d$snp$chrom[[1L]]),
      pos = as.integer(d$snp$pos[[1L]])
    ),
    flank
  )[[paste(d$snp$chrom[[1L]], d$snp$pos[[1L]], sep = ":")]]
  if (is.null(win)) {
    return(NULL)
  }
  # the shipped AS primers may carry a stability mismatch; rebuild the
  # template-matched arm this candidate's geometry names (the matrix does the
  # same), so the signal answers "which haplotype does this arm product on"
  strand <- if ("strand" %in% names(cand)) {
    as.character(cand$strand[[1L]] %||% "+")
  } else if (!is.null(d$assay$strand)) {
    as.character(d$assay$strand[[1L]])
  } else {
    "+"
  }
  if (!is.null(d$enzyme) && all(c("forward", "reverse") %in% names(cand))) {
    sig <- suite_caps_signal(d, win, cand)
    names(sig) <- al$allele
    return(sig)
  }
  ref_len <- nchar(as.character(d$snp$ref[[1L]]))
  anchor <- as_anchor(
    win$snp_i[[1L]], ref_len, strand, as.integer(d$as_variant_offset %||% 0L)
  )
  probe <- cand
  if (!is.null(d$template) && !is.null(cand$as_len) && !is.na(cand$as_len[[1L]])) {
    probe$as_ref <- make_as_primer(
      win$seq[[1L]], anchor, as.integer(cand$as_len[[1L]]),
      as.character(d$snp$ref[[1L]]),
      strand = strand,
      variant_offset = as.integer(d$as_variant_offset %||% 0L)
    )
    probe$as_alt <- make_as_primer(
      win$seq[[1L]], anchor, as.integer(cand$as_len[[1L]]),
      as.character(d$snp$alt[[1L]]),
      strand = strand,
      variant_offset = as.integer(d$as_variant_offset %||% 0L)
    )
  }
  mm <- if (isTRUE(d$dcaps) || isTRUE(cand$dcaps)) 1L else 0L
  parts <- lapply(win$seq, function(s) suite_signal_row(s, probe, strand, mm))
  names(parts) <- al$allele
  unlist(parts, use.names = TRUE)
}

#' One candidate row of the suite input
#' @keywords internal
#' @noRd
suite_candidates_of <- function(marker, scheme) {
  d <- marker$pair_candidates
  if (is.null(d) || !nrow(d)) {
    d <- marker$assay
    if (is.null(d) || !nrow(d)) {
      return(NULL)
    }
    d$gate_status <- "unknown"
    d$reason <- NA_character_
    d$oligos <- if (scheme %in% c("caps", "dpcr", "taqman", "snapshot")) 2L else 3L
    d$tubes <- 1L
    d$channels <- if (identical(scheme, "caps")) 1L else 2L
  }
  d$.candidate <- seq_len(nrow(d))
  d$scheme <- scheme
  d
}

#' Score one complete set of choices
#'
#' Hard rule: the chosen signal vectors are pairwise distinct.  Then the
#' worst-case separation (the smallest fraction of differing signal components
#' between any two alleles), then cost, then the candidate order.
#' @keywords internal
#' @noRd
suite_score <- function(combo) {
  # a one-row tibble's list column answers a list of one; unwrap it
  sig <- lapply(combo$signal, function(x) if (is.list(x)) x[[1L]] else x)
  n <- length(sig)
  alleles <- combo$allele %||% as.character(seq_len(n))
  if (n < 2L) {
    return(list(
      ok = TRUE, separation = 1, cost = sum(combo$cost),
      rank = sum(as.numeric(combo$rank), na.rm = TRUE), reason = NA_character_
    ))
  }
  # a candidate whose vector is the same on every allele cannot tell two
  # alleles apart, whatever its width or digest
  constant <- vapply(sig, function(v) length(unique(v)) <= 1L, logical(1))
  if (any(constant)) {
    return(list(
      ok = FALSE, separation = 0, cost = Inf,
      rank = sum(as.numeric(combo$rank), na.rm = TRUE),
      reason = gettextf(
        "%s shows one signal vector on every allele", alleles[[which(constant)[[1L]]]]
      )
    ))
  }
  same <- function(a, b) {
    if (length(a) != length(b)) {
      return(FALSE)
    }
    all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))
  }
  dist <- outer(seq_len(n), seq_len(n), Vectorize(function(i, j) {
    if (same(sig[[i]], sig[[j]])) {
      return(0)
    }
    a <- sig[[i]]
    b <- sig[[j]]
    if (length(a) != length(b)) {
      return(1)
    }
    mean(!((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)))
  }))
  zero <- which(upper.tri(dist) & dist == 0, arr.ind = TRUE)
  if (nrow(zero)) {
    i <- zero[1L, 1L]
    j <- zero[1L, 2L]
    return(list(
      ok = FALSE, separation = 0, cost = Inf,
      rank = sum(as.numeric(combo$rank), na.rm = TRUE),
      reason = gettextf(
        "alleles %s and %s share one signal vector", alleles[[i]], alleles[[j]]
      )
    ))
  }
  sep <- min(dist[upper.tri(dist)])
  cost <- sum(combo$cost) + max(combo$tubes) + max(combo$channels)
  coms <- combo$com[!is.na(combo$com)]
  if (length(coms) == n && length(unique(coms)) == 1L) {
    cost <- cost - 0.5 # a shared COM is one oligo fewer in the tube
  }
  list(
    ok = TRUE, separation = sep, cost = cost,
    rank = sum(as.numeric(combo$rank), na.rm = TRUE), reason = NA_character_
  )
}

#' Choose one candidate per allele from a prepared candidate table
#'
#' `cands` has one row per candidate with `allele`, `signal` (a list column of
#' numeric vectors), `cost`, `com`, `tubes`, `channels` and a deterministic
#' `order`.  Exhaustive when the grid is small, beam-limited otherwise; both are
#' deterministic.
#' @keywords internal
#' @noRd
suite_choose <- function(cands, beam = 200L) {
  alleles <- unique(cands$allele)
  by_allele <- lapply(alleles, function(a) {
    d <- cands[cands$allele == a, , drop = FALSE]
    d[order(d$order), , drop = FALSE]
  })
  names(by_allele) <- alleles
  grid <- prod(vapply(by_allele, nrow, integer(1)))
  paths <- list()
  if (grid <= 5000L) {
    paths <- list(list())
    for (a in alleles) {
      d <- by_allele[[a]]
      paths <- lapply(paths, function(p) {
        lapply(seq_len(nrow(d)), function(i) c(p, list(d[i, , drop = FALSE])))
      })
      paths <- unlist(paths, recursive = FALSE)
    }
  } else {
    paths <- lapply(seq_len(nrow(by_allele[[1L]])), function(i) {
      list(by_allele[[1L]][i, , drop = FALSE])
    })
    for (a in alleles[-1L]) {
      d <- by_allele[[a]]
      expanded <- list()
      for (p in paths) {
        for (i in seq_len(nrow(d))) {
          expanded[[length(expanded) + 1L]] <- c(p, list(d[i, , drop = FALSE]))
        }
      }
      scored <- lapply(expanded, function(p) {
        s <- suite_score(list(
          signal = lapply(p, `[[`, "signal"),
          allele = vapply(p, function(x) as.character(x$allele[[1L]]), character(1)),
          cost = vapply(p, function(x) as.numeric(x$cost), numeric(1)),
          rank = vapply(p, function(x) as.numeric(x$.rank %||% NA_real_), numeric(1)),
          tubes = vapply(p, function(x) as.numeric(x$tubes), numeric(1)),
          channels = vapply(p, function(x) as.numeric(x$channels), numeric(1)),
          com = vapply(p, function(x) as.character(x$com[[1L]]), character(1))
        ))
        list(p = p, s = s)
      })
      ok <- scored[vapply(scored, function(x) isTRUE(x$s$ok), logical(1))]
      if (!length(ok)) {
        ok <- scored
      }
      ord <- order(
        -vapply(ok, function(x) x$s$separation, numeric(1)),
        vapply(ok, function(x) x$s$cost, numeric(1)),
        vapply(ok, function(x) x$s$rank, numeric(1))
      )
      paths <- lapply(ok[utils::head(ord, beam)], `[[`, "p")
    }
  }
  scored <- lapply(paths, function(p) {
    s <- suite_score(list(
      signal = lapply(p, `[[`, "signal"),
      allele = vapply(p, function(x) as.character(x$allele[[1L]]), character(1)),
      cost = vapply(p, function(x) as.numeric(x$cost), numeric(1)),
      rank = vapply(p, function(x) as.numeric(x$.rank %||% NA_real_), numeric(1)),
      tubes = vapply(p, function(x) as.numeric(x$tubes), numeric(1)),
      channels = vapply(p, function(x) as.numeric(x$channels), numeric(1)),
      com = vapply(p, function(x) as.character(x$com[[1L]]), character(1))
    ))
    list(p = p, s = s)
  })
  ok <- scored[vapply(scored, function(x) isTRUE(x$s$ok), logical(1))]
  if (!length(ok)) {
    # name why no complete assignment worked: the closest rejected combination
    reason <- NA_character_
    if (length(scored)) {
      ord <- order(vapply(scored, function(x) x$s$separation, numeric(1)),
        decreasing = TRUE
      )
      reason <- scored[[ord[[1L]]]]$s$reason %||% NA_character_
    }
    return(list(
      ok = FALSE, table = NULL, separation = 0, cost = Inf,
      reason = reason %||% "no combination separates every allele"
    ))
  }
  keys <- vapply(ok, function(x) {
    paste(vapply(x$p, function(d) as.character(d$.candidate[[1L]]), character(1)),
      collapse = "|"
    )
  }, character(1))
  ord <- order(
    -vapply(ok, function(x) x$s$separation, numeric(1)),
    vapply(ok, function(x) x$s$cost, numeric(1)),
    vapply(ok, function(x) x$s$rank, numeric(1)),
    keys
  )
  best <- ok[[ord[[1L]]]]
  choices <- dplyr::bind_rows(lapply(best$p, function(d) d))
  list(
    ok = TRUE,
    reason = NA_character_,
    table = tibble::tibble(
      allele = choices$allele,
      scheme = choices$scheme,
      candidate = choices$.candidate,
      rank = choices$.rank,
      com = choices$com,
      gate_status = choices$gate_status,
      signal = choices$signal
    ),
    separation = best$s$separation,
    cost = best$s$cost
  )
}

#' Apply the trap policy to the candidate table
#'
#' A candidate with an exact trap hit is a homoeolog hit, not a marker.  The
#' policy decides its fate before selection, never after it: `reject` removes
#' it, `penalise` adds its cost, `report` leaves it in and lets the signal
#' decide.  The same call is the "flipping trap_policy changes the suite" test.
#' @keywords internal
#' @noRd
suite_apply_policy <- function(cands, policy = c("reject", "penalise", "report")) {
  policy <- match.arg(policy)
  if (is.null(cands) || !nrow(cands) || !"trap_exact" %in% names(cands)) {
    return(cands)
  }
  if (identical(policy, "reject")) {
    return(cands[!cands$trap_exact, , drop = FALSE])
  }
  if (identical(policy, "penalise")) {
    cands$cost <- cands$cost + 2 * as.numeric(cands$trap_exact)
  }
  cands
}

#' Build the suite input for every screened marker of a system
#'
#' One row per promising candidate: registry status `pass` or `relaxed`, the
#' per-allele signal vector, the candidate's cost and its COM.  The top
#' `per_allele` are kept, ranked by discrimination then by the screen's hits.
#' @keywords internal
#' @noRd
system_suite <- function(genome, al, markers, costs = NULL, flank = 150L,
                         per_allele = 4L) {
  rows <- list()
  for (nm in names(markers)) {
    m <- markers[[nm]]
    if (is.null(m)) next
    scheme <- sub("^.*\\|", "", nm)
    allele <- sub("\\|.*$", "", nm)
    cands <- if (scheme %in% c("kasp")) {
      d <- suite_candidates_of(m, scheme)
      if (!is.null(d)) {
        keep <- d$gate_status %in% c("pass", "relaxed")
        d <- d[keep, , drop = FALSE]
        if (nrow(d)) {
          hit <- if (!is.null(m$candidate_hits)) {
            m$candidate_hits$hits[match(d$com, m$candidate_hits$primer)]
          } else {
            rep(NA_integer_, nrow(d))
          }
          d$.hits <- hit
          ord <- order(-as.numeric(d$discrimination), d$.hits, d$.candidate)
          d$.rank <- NA_integer_
          d$.rank[ord] <- seq_along(ord)
          d <- d[utils::head(ord, per_allele), , drop = FALSE]
        }
      }
      d
    } else if (!is.null(m$primers)) {
      tibble::tibble(
        forward = m$primers$forward, reverse = m$primers$reverse,
        com = NA_character_, gate_status = "pass", reason = "pass",
        cost = 1L, oligos = 2L, tubes = 1L, channels = 1L,
        .candidate = 1L, scheme = scheme
      )
    }
    if (is.null(cands) || !nrow(cands)) next
    sig <- lapply(seq_len(nrow(cands)), function(i) {
      suite_candidate_signal(genome, al, m, cands[i, , drop = FALSE], flank)
    })
    ok <- !vapply(sig, is.null, logical(1))
    if (!any(ok)) next
    cands <- cands[ok, , drop = FALSE]
    sig <- sig[ok]
    cands$allele <- allele
    # the adverse rows this marker already carries: an exact trap hit is a
    # homoeolog product, and it travels with the candidate into selection
    hits <- m$trap_hits
    cands$trap_exact <- if (is.null(hits) || !nrow(hits)) {
      FALSE
    } else {
      any(hits$mismatches == 0L)
    }
    cands$trap_n <- if (is.null(hits)) 0L else nrow(hits)
    cands$signal <- sig
    if (!is.null(costs)) {
      cands$cost <- cands$cost + (costs[[scheme]] %||% 0)
    }
    rows[[length(rows) + 1L]] <- cands
  }
  if (!length(rows)) {
    return(NULL)
  }
  dplyr::bind_rows(rows)
}

#' The chosen suite, with the reason each non-top candidate was kept
#'
#' `sys` is the screened system: `markers`, the allele table and the screen
#' counters.  The suite is stored on the object; the reasons are read from the
#' candidate table, never re-graded.
#' @keywords internal
#' @noRd
system_suite_choose <- function(genome, al, markers, costs = NULL, flank = 150L,
                                policy = c("reject", "penalise", "report")) {
  policy <- match.arg(policy)
  cands <- system_suite(genome, al, markers, costs, flank)
  if (is.null(cands) || !nrow(cands)) {
    return(NULL)
  }
  cands <- suite_apply_policy(cands, policy)
  if (is.null(cands) || !nrow(cands)) {
    return(list(
      ok = FALSE, table = NULL, separation = 0, cost = Inf,
      reason = "the trap policy leaves no candidate"
    ))
  }
  cands$order <- seq_len(nrow(cands))
  chosen <- tryCatch(suite_choose(cands), error = function(e) NULL)
  if (is.null(chosen)) {
    return(NULL)
  }
  if (!isTRUE(chosen$ok)) {
    return(chosen)
  }
  # a per-allele reason: the discrimination rank the chosen candidate held
  reasons <- vapply(seq_len(nrow(chosen$table)), function(i) {
    r <- chosen$table$rank[[i]]
    if (is.na(r) || r == 1L) {
      return("the best-ranked candidate for this allele")
    }
    gettextf(
      "kept for separation or a shared COM; ranked %d on discrimination", r
    )
  }, character(1))
  chosen$table$reason <- reasons
  chosen$table$cost <- cands$cost[match(
    paste(chosen$table$allele, chosen$table$candidate),
    paste(cands$allele, cands$.candidate)
  )]
  chosen
}
