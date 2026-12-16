# =============================================================================
#  marker_assemble.R  --  assemble and score one complete assay
# =============================================================================
# =============================================================================
#  7. Assemble + score one complete assay
# =============================================================================

#' A target no assay clears the gates for (a partial design record)
#'
#' Returned by [assemble_kasp_assay()] instead of aborting when the strict gates
#' leave no AS primer / no pairing.  It carries the target, the template and the
#' reason (and the candidate table when one was built), so a caller can report or
#' plot the doomed target rather than lose it to an error.
#' @keywords internal
#' @noRd
marker_doomed <- function(reason, stage, snp, template, as_candidates = NULL) {
  structure(
    list(snp = snp, template = template, reason = reason, stage = stage, as_candidates = as_candidates),
    class = c("marker_doomed", "marker")
  )
}

#' @keywords internal
#' @noRd
is_kasp_doomed <- function(x) inherits(x, "marker_doomed")

#' Drop the grader's helper columns from an AS candidate table
#' @keywords internal
#' @noRd
tidy_as_candidates <- function(x) {
  drop <- grep("^\\.neg_|^m_|^gate_|^tier|^as_row$", names(x), value = TRUE)
  x[, setdiff(names(x), drop), drop = FALSE]
}

# ---- assemble_kasp_assay() stages ------------------------------------------
# The assembly below is one straight pipeline; these helpers are its stages, so
# each is readable (and testable) on its own without changing the behaviour.

# How many ranked AS placements the pair stage may try before it dooms.  The
# greedy pick is one placement; a second (or third) costs one more pairing pass
# and can only help when the first sits above the COM Tm ceiling.  This is a beam
# over placements, not a lowered gate: every placement is graded by the same
# ladder and the winner still has to clear `COM Tm >= AS Tm`.
KASP_AS_BEAM <- 3L

# The COM search used to run in the hard-coded 0.40-0.60 window whatever the
# profile asked for, which dooms AT-rich soybean flanks for no physical reason.
# Search the caller's window, clamped to the acceptance one: a COM outside
# `limits$gc` cannot pass its own GC row, so designing it only lets it displace a
# usable primer (T1c).
clamp_gc <- function(min_gc, max_gc, limits) {
  c(max(min_gc, limits$gc[[1L]]), min(max_gc, limits$gc[[2L]]))
}

# An AS placement whose Tm sits more than the relaxed `gate_tm` floor above every
# accepted COM Tm cannot yield any pairing: `m_tm_com = com_tm - as_tm` and the
# gate is never lowered past `KASP_GATE_FLOOR_PAIR[["gate_tm"]]`.  Answering that
# before `design_common_primers()` (and its engine calls) is exact pruning, not
# a cap: a placement the bound rejects could not clear the gate at any bar.
pair_tm_reachable <- function(as_tm, com_window) {
  as_tm <- as.numeric(as_tm)
  if (all(is.na(as_tm))) {
    return(TRUE) # unknown is not a proof against the placement
  }
  max(as_tm, na.rm = TRUE) <=
    com_window[[2L]] + abs(KASP_GATE_FLOOR_PAIR[["gate_tm"]])
}

# The retry grid for a ranked-dirty trio. `design_as_primers()` refuses a
# stabilising position above the shortest primer's 5'-penultimate base and
# ignores the 3' base itself, so the grid runs 2..min(lengths) - 1. `NA` stays
# first so a locus clean without a mismatch keeps its primer.
# @keywords internal
# @noRd
as_stab_grid <- function(as_lengths) {
  c(NA, 2:(min(as_lengths) - 1L))
}

# A settings list plus the optional evidence context and `...` overrides.
# Refuses an unknown name so a typo cannot silently keep a default; a NULL
# override falls back to the declared default, which is how a caller clears
# `linked` or `haplotypes`.
kasp_merge_options <- function(options, context = NULL, dots = list()) {
  if (!inherits(options, "kasp_options")) {
    abort_msg("`options` must be the list returned by `kasp_options()`.")
  }
  extra <- c(context %||% list(), dots)
  if (length(extra)) {
    if (is.null(names(extra)) || any(!nzchar(names(extra)))) {
      abort_msg("Every `context` entry and `...` override must be named.")
    }
    unknown <- setdiff(names(extra), names(options))
    if (length(unknown)) {
      abort_msg(
        "Unknown KASP setting(s): {paste(unknown, collapse = ', ')}.",
        i = "Known settings: {paste(names(options), collapse = ', ')}."
      )
    }
  }
  do.call(kasp_options, utils::modifyList(as.list(options), extra))
}

#' Resolve the ALT allele(s) of a target row
#'
#' A target may carry one ALT or several (a list-column `alt`, or an `alt2`
#' column).  A purely SNP row with >1 ALT is *degenerate*: one ALT primer whose
#' 3' base is the IUPAC consensus covers them all, so every ALT goes to the
#' engine.  A mixed or non-SNP ALT keeps the single-allele path (first ALT).
#' @keywords internal
#' @noRd
marker_snp_alts <- function(snp) {
  alts_in <- c(
    as.character(unlist(snp$alt)),
    if ("alt2" %in% names(snp)) as.character(snp$alt2) else character(0)
  )
  alts_in <- alts_in[!is.na(alts_in) & nzchar(alts_in)]
  # An allele is not a spelling: REF and ALTs are compared in one case, as
  # marker_site_class() and the rest of the package do (ADR 0118).  Without
  # this, alt2 = "A" under ref = "a" is not the REF and enters the degenerate
  # 3' code, so the "ALT" primer also extends the reference template.
  alts_in <- unique(toupper(alts_in))
  ref <- toupper(as.character(snp$ref)[1L])
  # An "ALT" that is the REF base is not an ALT.  If it were kept, REF would enter
  # the degenerate 3' code and the "ALT" primer would also extend the reference
  # template - i.e. discriminate nothing - so it is dropped from the consensus
  # set (marker_site_class() excludes it the same way).  alts_in itself is left
  # untouched, so the single-ALT fallback and `is_indel` are unchanged.
  snp_alts <- setdiff(
    unique(alts_in[nchar(alts_in) == 1L & grepl("^[ACGT]$", alts_in)]),
    ref
  )
  degenerate <- length(snp_alts) > 1L && length(snp_alts) == length(alts_in)
  alt_pass <- if (degenerate) snp_alts else alts_in[1L]
  if (length(alts_in) > 1L) snp$alt <- alts_in[1L]
  list(alts_in = alts_in, degenerate = degenerate, alt_pass = alt_pass, snp = snp)
}

#' Per-position ALT alleles (and optional weights) of the variant table
#' @keywords internal
#' @noRd
marker_variant_alleles <- function(variants, snp, seq, off) {
  vpos <- if (is.null(variants)) NULL else variants$pos[variants$chrom == snp$chrom]
  # optional per-variant weights (population allele frequency); absent -> all 1,
  # a missing value -> the same whole-variant weight, never a zero cost (ADR 0086)
  vweight <- if (!is.null(variants) && "pop_freq" %in% names(variants)) {
    check_variant_weights(variants$pop_freq[variants$chrom == snp$chrom])
  } else {
    NULL
  }
  vsub <- NULL
  valt <- NULL
  if (!is.null(variants)) {
    vsub <- variants[variants$chrom == snp$chrom, , drop = FALSE]
    if ("alt" %in% names(vsub)) {
      valt <- as.character(vsub$alt)
    } else if ("ref_genome" %in% names(vsub)) {
      # Ensembl shape: alleles as a vector; the ALT allele is the one that is not
      # the (genome) reference base at that position
      p <- vsub$pos
      bi <- p - off + 1L
      ok <- !is.na(bi) & bi >= 1L & bi <= length(seq)
      base <- rep(NA_character_, nrow(vsub))
      if (any(ok)) base[ok] <- substring(as.character(seq), bi[ok], bi[ok])
      valt <- purrr::map2_chr(vsub$ref_genome, base, function(al, b) {
        a <- setdiff(as.character(al), b)
        a <- a[nzchar(a) & grepl("^[ACGTNacgtn]+$", a)]
        if (length(a)) a[[1L]] else NA_character_
      })
    }
  }
  list(vpos = vpos, vweight = vweight, vsub = vsub, valt = valt)
}

#' Co-segregating substitutions to bake into the ALT primer
#'
#' Maps the linked positions that ride with the target to template coordinates
#' and returns them plus the excluded positions of the AS zone (the target's own
#' bases and the linked ones - a linked variant in the AS zone is not a threat).
#' @keywords internal
#' @noRd
marker_linked_offsets <- function(linked, snp, vpos, valt, vsub, seq, off, snp_i, vblock) {
  linked_off <- NULL
  linked_skipped <- 0L
  if (!is.null(linked) && nrow(linked) && all(c("target", "linked") %in% names(linked))) {
    lnk <- linked[linked$target == snp$pos, , drop = FALSE]
    # a grouped (per-haplotype) linked table bakes only the positions shared by
    # every ALT haplotype - a single ALT primer must bind them all; a flat
    # (target, linked) table is taken as-is
    if ("shared" %in% names(lnk)) lnk <- lnk[!is.na(lnk$shared) & lnk$shared, , drop = FALSE]
    lp <- unique(lnk$linked)
    li <- match(lp, vpos)
    ok <- !is.na(li) & !is.na(valt[li])
    if (any(ok)) {
      offset <- lp[ok] - off + 1L
      # the full REF allele (1 base for a substitution, longer for an indel) so
      # the ALT window can be rebuilt length-aware
      ref_allele <- if (!is.null(vsub) && "ref" %in% names(vsub)) {
        as.character(vsub$ref[li[ok]])
      } else {
        substring(as.character(seq), offset, offset)
      }
      cand <- tibble::tibble(offset = offset, ref = ref_allele, alt = valt[li[ok]])
      cand <- cand[
        cand$offset >= 1L & (cand$offset + nchar(cand$ref) - 1L) <= length(seq), ,
        drop = FALSE
      ]
      if (nrow(cand)) linked_off <- cand
    }
    linked_skipped <- length(lp) - (if (is.null(linked_off)) 0L else nrow(linked_off))
  }
  link_pos <- if (is.null(linked_off)) integer(0) else snp$pos - snp_i + linked_off$offset
  list(
    linked_off = linked_off, linked_skipped = linked_skipped,
    link_pos = link_pos, as_exclude = c(vblock, link_pos)
  )
}

#' Build the zone-dropout service for one template
#'
#' Returns `batch_or_safe(primers, starts, ends, forwards, nvars, exclude)`: it
#' pools the candidates' DECIPHER pairs into one call and falls back to a
#' per-candidate pass on error (NA semantics preserved).  With no OligoArrayAux
#' every zone is `NA`.
#' @keywords internal
#' @noRd
marker_dropout_batch <- function(tmpl, off, vpos, valt, vweight, use_eff, BPPARAM) {
  safe_dropout <- purrr::possibly(
    function(pr, a, b, forward, cnt, exclude) {
      zone_dropout(pr, a, b, forward, cnt, tmpl, off, vpos, exclude, valt, vweight)
    },
    otherwise = NA_real_
  )
  function(primers, starts, ends, forwards, nvars, exclude) {
    if (!use_eff) {
      return(rep(NA_real_, length(primers)))
    }
    tryCatch(
      zone_dropouts(primers, starts, ends, forwards, nvars, tmpl, off, vpos, exclude, valt, vweight,
        cores = marker_ncores(BPPARAM)
      ),
      error = function(e) {
        purrr::pmap_dbl(
          list(primers, starts, ends, forwards, nvars),
          function(pr, a, b, fw, cnt) safe_dropout(pr, a, b, fw, cnt, exclude = exclude)
        )
      }
    )
  }
}

#' Candidate AS primers, unified to one schema for either variant kind
#'
#' Returns the table (`ref_primer`/`alt_primer`, efficiencies, `discrimination`,
#' `tm`, `gc`, `as_length`, `strand`, genomic footprints `as_*`/`as_alt_*`), or a
#' `marker_doomed` object when no candidate clears the filters.
#' @param strands which AS-primer orientations to search (see [design_as_primers()]).
#' @param conditions reaction conditions passed to [design_as_primers()]
#'   (`NULL` keeps the historical buffer).
#' @param max_run longest homopolymer tolerated in a primer (see
#'   `KASP_LIMITS$max_run`); a candidate is dropped at `max_run` identical bases.
#' @param stab_ats the stabilising-mismatch positions tried (see
#'   [design_as_primers()]); the KASP default is the ARMS -3/-2 policy.
#' @keywords internal
#' @noRd
marker_as_candidates <- function(tmpl, snp, alt_pass, is_indel, off, strands, tm_range,
                                 min_gc, max_gc, linked_off, ref_len, alt_len, BPPARAM,
                                 conditions = NULL, variant_offset = 0L,
                                 as_lengths = KASP_AS_LENGTHS, max_run = 4L,
                                 stab_ats = c(NA, 2L, 3L), avoid = NULL,
                                 max_seconds_per_locus = Inf) {
  if (!is_indel) {
    # cheap pre-gate: when no length can clear the GC/Tm window the whole grid is
    # built and thrown away, so answer the doomed case before paying for it.  The
    # reason/stage are the ones the empty table produced below, unchanged.
    if (!as_grid_can_pass(
      tmpl$seq, tmpl$snp_i, snp$ref, strands, as_lengths,
      gc_range = c(min_gc, max_gc), tm_range = tm_range, conditions = conditions,
      variant_offset = variant_offset
    )) {
      return(marker_doomed(gettext("No AS primer passed the GC/Tm filter."), "as", snp, tmpl))
    }
    raw_as <- design_as_primers(
      tmpl$seq, tmpl$snp_i, snp$ref, alt_pass,
      strands = strands, linked = linked_off, lengths = as_lengths,
      avoid = avoid,
      gc_range = c(min_gc, max_gc), tm_range = tm_range, BPPARAM = BPPARAM,
      conditions = conditions, variant_offset = variant_offset,
      stab_ats = stab_ats, max_seconds_per_locus = max_seconds_per_locus
    )
    if (nrow(raw_as) == 0L) {
      return(marker_doomed(gettext("No AS primer passed the GC/Tm filter."), "as", snp, tmpl))
    }
    # the GC/Tm window is already applied inside design_as_primers(); only the
    # sequence-motif filters are left for here.  An inverted repeat is NOT
    # filtered here: it is graded where the acceptance check reads it, on the
    # assembled triple (see grade_assay_pairs()), because dropping it at the
    # candidate stage can empty the pool of every placement that clears the hard
    # discrimination gate.
    as_cand <- dplyr::filter(
      raw_as,
      !has_run(.data$ref_primer, max_run),
      !has_repeat(.data$ref_primer)
    ) |>
      dplyr::mutate(
        as_start = .data$tmpl_start + off - 1L,
        as_end = .data$tmpl_end + off - 1L,
        as_alt_start = .data$as_start,
        as_alt_end = .data$as_end,
        # the wobble is a property of the 3'-terminal allele pair, so at a
        # degenerate (multi-allelic) site it is the WORST case over every ALT:
        # if any ALT the primer must bind forms a weak G:T / A:C terminal pair
        # with REF, the ALT primer discriminates poorly there.
        wobble = any(wobble_mismatch(snp$ref, alt_pass))
      )
    if (nrow(as_cand) == 0L) {
      return(marker_doomed(gettext("No AS primer passed the homopolymer/SSR filter."), "as", snp, tmpl))
    }
    as_cand <- marker_degenerate_alt_gate(as_cand, alt_pass, snp, tmpl)
    if (is_kasp_doomed(as_cand)) {
      return(as_cand)
    }
  } else {
    ind <- design_as_primers_indel(
      tmpl$seq, tmpl$snp_i, snp$ref, snp$alt,
      strands = strands, gc_range = c(min_gc, max_gc), tm_range = tm_range, BPPARAM = BPPARAM,
      conditions = conditions
    )
    if (nrow(ind) == 0L) {
      return(marker_doomed(gettext("No indel AS primer passed the GC/Tm filter."), "as", snp, tmpl))
    }
    ind <- dplyr::filter(ind, !has_run(.data$primer, max_run), !has_repeat(.data$primer))
    if (nrow(ind) == 0L) {
      return(marker_doomed(gettext("No indel AS primer passed the homopolymer/SSR filter."), "as", snp, tmpl))
    }
    # alt-template coordinate -> REF/genomic coordinate (block clamps to REF)
    alt_to_ref <- function(x) {
      dplyr::case_when(
        x < tmpl$snp_i ~ x,
        x <= tmpl$snp_i + alt_len - 1L ~ pmin(x, tmpl$snp_i + ref_len - 1L),
        TRUE ~ x - (alt_len - ref_len)
      )
    }
    top <- function(a) {
      ind |>
        dplyr::filter(.data$allele == a) |>
        dplyr::group_by(.data$strand) |>
        dplyr::slice_max(.data$discrimination, n = 1L, with_ties = FALSE) |>
        dplyr::ungroup()
    }
    ref_p <- top("ref")
    alt_p <- top("alt")
    as_cand <- dplyr::inner_join(ref_p, alt_p, by = "strand", suffix = c("_ref", "_alt")) |>
      dplyr::transmute(
        strand = .data$strand,
        as_length = .data$as_length_ref,
        ref_primer = .data$primer_ref,
        alt_primer = .data$primer_alt,
        alt_degen = .data$primer_alt, # length-changing ALT: no IUPAC consensus
        ref_on = .data$on_eff_ref, ref_off = .data$off_eff_ref,
        alt_on = .data$on_eff_alt, alt_off = .data$off_eff_alt,
        discrimination = (.data$discrimination_ref + .data$discrimination_alt) / 2,
        tm = .data$tm_ref, gc = .data$gc_ref,
        dg_3p = terminal_dg(.data$primer_ref),
        # A length change has no substitution wobble, so the substitution flag is
        # only defined when the two AS primers are the SAME length: then the
        # junction differs by a single 3'-terminal base (a substitution-like
        # junction) and the usual G:T / A:C rule applies.  A length-differing pair
        # mismatches by a bulge, not a wobble, so it is not flagged.
        # `wobble_mismatch()` reads plus-strand alleles, so a '-' primer's 3' base
        # is normalised to its plus-strand allele first.
        wobble = dplyr::if_else(
          nchar(.data$primer_ref) == nchar(.data$primer_alt),
          wobble_mismatch(
            plus_3p_base(.data$primer_alt, .data$strand),
            plus_3p_base(.data$primer_ref, .data$strand)
          ),
          FALSE
        ),
        as_start = .data$as_start_ref + off - 1L,
        as_end = .data$as_end_ref + off - 1L,
        as_alt_start = alt_to_ref(.data$as_start_alt) + off - 1L,
        as_alt_end = alt_to_ref(.data$as_end_alt) + off - 1L
      )
  }
  as_cand
}

#' Doom a multi-allelic design whose ALT primer is not the ALT-set consensus
#'
#' At a degenerate (all-SNP multi-allelic) site one physical ALT primer must bind
#' every ALT, so its 3'-terminal base has to be the IUPAC code over the whole ALT
#' set (`iupac_code()`) and must not also match REF (an "ALT" primer that extends
#' the reference template discriminates nothing).  The engine carries that
#' consensus in `alt_degen`; this verifies it instead of trusting it, so a site
#' whose ALT set no single primer can cover is *doomed* rather than returned as a
#' single-ALT primer that claims full coverage.
#' @param as_cand the AS candidate table (see `marker_as_candidates()`).
#' @param alt_pass the ALT allele(s) the primer must bind.
#' @param snp,tmpl the target and template (for the doomed record).
#' @return `as_cand`, or a `marker_doomed` object when no candidate carries the code.
#' @keywords internal
#' @noRd
marker_degenerate_alt_gate <- function(as_cand, alt_pass, snp, tmpl) {
  if (length(alt_pass) < 2L) {
    return(as_cand) # a biallelic site has one ALT: nothing to cover
  }
  code <- iupac_code(alt_pass)
  members <- if (is.na(code)) NA_character_ else Biostrings::IUPAC_CODE_MAP[[code]]
  last <- substr(as_cand$alt_degen, nchar(as_cand$alt_degen), nchar(as_cand$alt_degen))
  ok <- !is.na(members) & last == code & !grepl(snp$ref, members, fixed = TRUE)
  if (!any(ok)) {
    return(marker_doomed(
      gettext("No ALT primer's 3' code is the consensus of every ALT."),
      "as", snp, tmpl, as_cand
    ))
  }
  as_cand[ok, , drop = FALSE]
}
#'
#' Adds `n_3p`/`n_var`/`w_var` and the expected `as_dropout`/`as_foot_dropout`,
#' then applies the optional hard `max_footprint_variants` cap.  Returns the
#' enriched table or a `marker_doomed` object when the cap removes everything.
#' @keywords internal
#' @noRd
marker_as_zone_metrics <- function(as_cand, clean_3p, vpos, vweight, as_exclude,
                                   batch_or_safe, max_footprint_variants, snp, tmpl,
                                   variant_offset = 0L) {
  # T19b: the per-candidate grid used to be rebuilt through dplyr::mutate()
  # (897 samples); plain vectors keep the same columns in the same order and
  # avoid the tidyverse dispatch in the hottest AS loop.
  plus <- as_cand$strand == "+"
  win3p_start <- ifelse(
    plus,
    as_cand$as_end - clean_3p + 1L - variant_offset,
    as_cand$as_start + 1L + variant_offset
  )
  win3p_end <- ifelse(
    plus,
    as_cand$as_end - 1L - variant_offset,
    as_cand$as_start + clean_3p - 1L + variant_offset
  )
  n_3p <- count_variants_ranges(win3p_start, win3p_end, vpos, as_exclude)
  n_var <- count_variants_ranges(as_cand$as_start, as_cand$as_end, vpos, as_exclude)
  w_var <- variant_load_ranges(
    as_cand$as_start, as_cand$as_end, vpos, vweight, as_exclude
  )
  as_cand$win3p_start <- win3p_start
  as_cand$win3p_end <- win3p_end
  as_cand$n_3p <- n_3p
  as_cand$n_var <- n_var
  as_cand$w_var <- w_var
  # expected dropout of the AS 3' window (position- and identity-aware)
  as_cand$as_dropout <- batch_or_safe(
    as_cand$ref_primer, win3p_start, win3p_end,
    as_cand$strand == "+", n_3p, as_exclude
  )
  # expected dropout of the whole AS footprint: a rare mid-body variant is
  # cheap (Taq still extends from a matched 3' end), a 3'-terminal one costly
  as_cand$as_foot_dropout <- batch_or_safe(
    as_cand$ref_primer, as_cand$as_start, as_cand$as_end,
    as_cand$strand == "+", n_var, as_exclude
  )
  # "N-masking" as a hard constraint: optionally drop candidates sitting on
  # other catalogued variants (their footprint would be ambiguous).  An
  # unevaluated footprint (`n_var = NA`) is not a measured excess: the uncapped
  # run keeps it, so the cap must keep it too or the named cap changes the
  # answer rather than only bounding the work (ADR 0101).
  if (is.finite(max_footprint_variants)) {
    as_cand <- dplyr::filter(
      as_cand,
      is.na(.data$n_var) | .data$n_var <= max_footprint_variants
    )
  }
  if (nrow(as_cand) == 0L) {
    return(marker_doomed(
      glue::glue(gettext(
        "No AS primer survived the footprint cap (max_footprint_variants = {max_footprint_variants})."
      )),
      "as", snp, tmpl, as_cand
    ))
  }
  as_cand
}

#' Vectorised variant counts over many intervals (T19b)
#'
#' One [IRanges::findOverlaps()] over all intervals instead of one IRanges per
#' candidate.  Same rule as [count_variants_in():] NA `vpos` is unknown, a
#' collapsed interval is 0, duplicates are one site.
#' @keywords internal
#' @noRd
count_variants_ranges <- function(starts, ends, vpos, exclude = NA_integer_) {
  n <- length(starts)
  if (is.null(vpos)) {
    return(rep(NA_integer_, n))
  }
  v <- unique(vpos[!is.na(vpos)])
  if (length(exclude) && !all(is.na(exclude))) {
    v <- v[!(v %in% exclude[!is.na(exclude)])]
  }
  out <- integer(n)
  if (!length(v)) {
    return(out)
  }
  valid <- !is.na(starts) & !is.na(ends) & starts <= ends
  if (any(valid)) {
    hits <- IRanges::findOverlaps(
      IRanges::IRanges(v, v), IRanges::IRanges(starts[valid], ends[valid])
    )
    out[valid] <- as.integer(tabulate(S4Vectors::subjectHits(hits), nbins = sum(valid)))
  }
  out
}

#' Vectorised weighted variant load over many intervals (T19b)
#'
#' One [IRanges::findOverlaps()] for every interval; mirrors
#' [variant_load_in()] (one site = one position, unknown weight counts once).
#' @keywords internal
#' @noRd
variant_load_ranges <- function(starts, ends, vpos, vweight = NULL,
                                exclude = NA_integer_) {
  n <- length(starts)
  if (is.null(vpos)) {
    return(rep(NA_real_, n))
  }
  keep <- !is.na(vpos) & !(vpos %in% exclude)
  v <- vpos[keep]
  out <- numeric(n)
  if (!length(v)) {
    return(out)
  }
  w <- if (is.null(vweight)) rep(1, length(vpos)) else as.numeric(vweight)
  w[is.na(w)] <- 1
  w <- w[keep]
  site <- tapply(w, v, sum)
  pos <- as.numeric(names(site))
  valid <- !is.na(starts) & !is.na(ends) & starts <= ends
  if (!any(valid)) {
    return(out)
  }
  hits <- IRanges::findOverlaps(
    IRanges::IRanges(pos, pos), IRanges::IRanges(starts[valid], ends[valid])
  )
  if (!length(hits)) {
    return(out)
  }
  val <- as.numeric(site[S4Vectors::queryHits(hits)])
  agg <- tapply(val, S4Vectors::subjectHits(hits), sum)
  out[which(valid)[as.integer(names(agg))]] <- as.numeric(agg)
  out
}


#' Grade and pick the AS placement (with the genome 3'-seed tie-break)
#'
#' Gates the grave sins, screens the leading placements for 3'-seed uniqueness,
#' then selects via the relaxation ladder.  Returns `best_as`, the raw `pick` and
#' the tidied candidate table, or a `marker_doomed` object.
#' @keywords internal
#' @noRd
marker_pick_as <- function(as_cand, genome, min_disc, BPPARAM, snp, tmpl,
                           limits = KASP_LIMITS, tm_target = AS_TM_TARGET,
                           prefer_clean = FALSE, seed_screen = TRUE) {
  # An inverted repeat is an acceptance row on the assembled triple, so an AS
  # placement whose own primers form one can still clear the AS ladder.  When the
  # caller asks for it, grade the palindrome-free placements first: a palindromic
  # winner would force every pairing built from it to fail that row.  If the clean
  # pool cannot clear the ladder, fall back to the full pool so the lattice still
  # produces a (reported) design instead of dooming at the AS stage.
  clean <- rep(TRUE, nrow(as_cand))
  if (prefer_clean && all(c("ref_primer", "alt_primer") %in% names(as_cand))) {
    clean <- !purrr::pmap_lgl(
      list(as_cand$ref_primer, as_cand$alt_primer),
      function(r, a) any(primer_palindrome(c(r, a)))
    )
  }
  grade <- function(cand) {
    .g0 <- proc.time()[["elapsed"]]
    graded_as <- grade_as_candidates(cand, limits, min_disc, tm_target = tm_target)
    perf_add("pick_grade_as", proc.time()[["elapsed"]] - .g0, 1L)
    graded_as$data$seed_hits <- NA_integer_
    n_screened <- 0L
    saturated <- character()
    # `seed_hits` is a TIE-BREAK after every tier margin, so only a row that
    # ties the tier leader on all of them can win through it.  A row that is
    # worse on any tier is dominated and leaves without a screen; screening
    # the tied frontier is therefore exact, where the old top-N shortlist
    # could drop the true winner (wave 2026-12-12 #4).  The probe runs the
    # ladder with the tie-break unscreened: its winner's tier vector is the
    # only one the final ladder can select, because gate relaxation reads the
    # margins, not `seed_hits`.
    probe <- select_with_ladder(
      graded_as$data, graded_as$gates, KASP_RELAX_AS,
      graded_as$tiers, setdiff(graded_as$ties, "seed_hits"),
      graded_as$gate_margin, graded_as$gate_floor
    )
    if (seed_screen && !is.null(probe$best)) {
      tied <- rep(TRUE, nrow(graded_as$data))
      for (col in graded_as$tiers) {
        same <- (graded_as$data[[col]] == probe$best[[col]]) |
          (is.na(graded_as$data[[col]]) & is.na(probe$best[[col]]))
        tied <- tied & same
      }
      tied[is.na(tied)] <- FALSE
      idx <- which(tied)
      seeds <- rlang::set_names(
        substr(
          graded_as$data$ref_primer[idx],
          nchar(graded_as$data$ref_primer[idx]) - SEED_K + 1L,
          nchar(graded_as$data$ref_primer[idx])
        ),
        graded_as$data$as_row[idx]
      )
      # Ranking, not acceptance: the final `specificity_of()` and the pooled PCR
      # screen still scan every chromosome.  On a 14.7 Gb hexaploid, however,
      # `-v 1` over 21 indexes for each placement dominated a locus (measured
      # 19 min before any row); ranking on the target chromosome keeps the same
      # final gate and cuts that to one index.
      seed_genome <- genome
      bi <- genome$bowtie_index
      if (!is.null(bi) && length(bi) > 1L && !is.null(snp$chrom) && snp$chrom %in% names(bi)) {
        seed_genome$bowtie_index <- bi[snp$chrom]
      }
      .s0 <- proc.time()[["elapsed"]]
      hits <- withCallingHandlers(
        specificity_seed(seeds, seed_genome,
          k = SEED_K, max_mismatch = SEED_MISMATCH,
          BPPARAM = BPPARAM
        )$hits,
        marker_screen_saturated = function(c) {
          saturated <<- c(saturated, conditionMessage(c))
        }
      )
      graded_as$data$seed_hits[idx] <- hits
      perf_add("pick_seed_screen", proc.time()[["elapsed"]] - .s0, 1L)
      n_screened <- length(idx)
    }
    list(
      graded = graded_as,
      pick = local({
        .l0 <- proc.time()[["elapsed"]]
        v <- select_with_ladder(
          graded_as$data, graded_as$gates, KASP_RELAX_AS,
          graded_as$tiers, graded_as$ties, graded_as$gate_margin, graded_as$gate_floor
        )
        perf_add("pick_ladder", proc.time()[["elapsed"]] - .l0, 1L)
        v
      }),
      n_seed_screened = n_screened,
      saturated = saturated
    )
  }
  has_clean <- any(clean)
  sel <- if (prefer_clean && has_clean) grade(as_cand[clean, , drop = FALSE]) else grade(as_cand)
  used_clean <- prefer_clean && has_clean && any(!clean)
  if (is.null(sel$pick$best) && used_clean) {
    sel <- grade(as_cand)
    used_clean <- FALSE
  }
  graded_as <- sel$graded
  pick_as <- sel$pick
  if (is.null(pick_as$best)) {
    return(marker_doomed(
      gettext("No AS primer survived even the relaxed constraints."), "as",
      snp, tmpl, tidy_as_candidates(rank_candidates(graded_as$data, graded_as$tiers, graded_as$ties))
    ))
  }
  list(
    best_as = pick_as$best, pick_as = pick_as, used_clean = used_clean,
    as_cand = tidy_as_candidates(rank_candidates(graded_as$data, graded_as$tiers, graded_as$ties)),
    n_seed_screened = sel$n_seed_screened,
    saturated = sel$saturated
  )
}

#' Warn about the chosen AS placement and report linkage dependence
#'
#' Names the soft failures (variants in the 3' window / footprint, discrimination
#' below `min_disc`) and the linkage dependence - a design that holds only because
#' co-segregating variants were excluded.  Returns `linked_dependent`.
#' @keywords internal
#' @noRd
marker_as_warnings <- function(best_as, snp, clean_3p, min_disc, link_pos) {
  if (!is.na(best_as$n_3p) && best_as$n_3p > 0L) {
    cli::cli_warn(c(
      gettext(
        "Target SNP {snp$chrom}:{snp$pos} has {best_as$n_3p} other variant(s) in the AS 3'-terminal {clean_3p} nt."
      ),
      i = gettext("Allele specificity on strand {best_as$strand} may not hold across accessions.")
    ))
  }
  if (!is.na(best_as$n_var) && best_as$n_var > 0L) {
    cli::cli_warn(c(
      gettext("AS primer overlaps {best_as$n_var} other variant(s) in its footprint."),
      i = gettext("No candidate with fewer passed the GC/Tm/discrimination filters.")
    ))
  }
  if (best_as$discrimination < min_disc) {
    cli::cli_warn(c(
      gettext(
        "Best AS primer discrimination = {round(best_as$discrimination, 2)} is below min_disc = {min_disc}."
      ),
      i = gettext("Consider widening `strands` or `tm_range`.")
    ))
  }
  # a design can hold *only* because co-segregating variants were excluded: they
  # ride with the ALT haplotype (baked into the ALT primer), so the AS 3' window
  # and footprint look clean without them.  That is valid only where the linked
  # haplotype is present - say so rather than pass in silence.
  linked_dependent <- FALSE
  if (length(link_pos)) {
    in_3p <- link_pos >= best_as$win3p_start & link_pos <= best_as$win3p_end
    in_foot <- link_pos >= best_as$as_start & link_pos <= best_as$as_end
    n_link <- sum(in_3p | in_foot)
    linked_dependent <- n_link > 0L
    if (linked_dependent) {
      cli::cli_warn(c(
        gettext(
          "Design at {snp$chrom}:{snp$pos} relies on linkage ({n_link} linked variant(s) in the AS zone)."
        ),
        i = gettext("The ALT primer is valid only in accessions carrying the linked haplotype.")
      ))
    }
  }
  linked_dependent
}
