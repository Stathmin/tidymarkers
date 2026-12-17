# =============================================================================
#  marker_design.R  --  common and allele-specific primer design
# =============================================================================
# =============================================================================
#  3. Common (reverse) primer: a small library-scored candidate scan
# =============================================================================

#' Design candidate common primers
#'
#' Enumerates the partner primer and keeps the ones whose length, GC, Tm and
#' complexity look like a good KASP common primer.  `strand` is the orientation
#' of the *allele-specific* primer: the common primer must sit on the opposite
#' side of the SNP and point back at it, otherwise the amplicon would not close.
#'
#'   * `strand = "+"`: AS extends downstream, so the common primer is a reverse
#'     primer *downstream* of the SNP (sequence = reverse complement).
#'   * `strand = "-"`: AS extends upstream, so the common primer is a forward
#'     primer *upstream* of the SNP (sequence = the plus strand itself).
#'
#' Metrics come from packages (TmCalculator, Biostrings); enumeration/filtering
#' is ours.
#' @param window plus-strand template window (from [snp_template()]).
#' @param snp_i template coordinate of the variant anchor.
#' @param strand assay orientation.
#' @param lengths candidate primer lengths in nt: one or more positive whole
#'   numbers.
#' @param gaps distance from the anchor to the common primer, as one or more
#'   positive whole numbers of nucleotides.
#' @param target_tm preferred common-primer Tm.
#' @param min_gc,max_gc GC bounds.
#' @param tm_range accepted Tm window (C).
#' @param conditions reaction conditions for [primer_tm()] (`NULL` = the
#'   historical 50 mM Na / 37 C buffer).  Only the buffer fields of `conditions`
#'   enter the nearest-neighbour Tm, so no scheme changes a number today.
#' @return a tibble of candidates (`com`, `len`, `gap`, `start`, `end`, `com_gc`,
#'   `com_tm`, `run`, `ssr`, `rank`).
#' @examples
#' set.seed(1)
#' w <- Biostrings::DNAString(paste(sample(c("A", "C", "G", "T"), 160L, TRUE), collapse = ""))
#' design_common_primers(w, 80L)
#' @family design
#' @export
design_common_primers <- function(window, snp_i, strand = "+", lengths = 18:25,
                                  gaps = 18:80, target_tm = COM_TM_TARGET,
                                  min_gc = 0.40, max_gc = 0.60,
                                  tm_range = c(57, 64), conditions = NULL) {
  wlen <- length(window)
  # `substring()` and the reported `start`/`end`/`len` truncate a fraction, so
  # 20.9 named a 20 nt primer and a 123.9 end (ADR 0055).  Check the caller's
  # values, then cast once.
  snp_i <- check_coord(snp_i, "snp_i")
  lengths <- check_nucleotide_length(lengths, "lengths", multi = TRUE)
  gaps <- check_nucleotide_length(gaps, "gaps", multi = TRUE)
  gc <- check_window_pair(min_gc, max_gc, "min_gc", "max_gc", unit = c(0, 1))
  min_gc <- gc[[1L]]
  max_gc <- gc[[2L]]
  tm_range <- check_window(tm_range, "tm_range")
  target_tm <- check_target(target_tm, "target_tm")
  strand <- check_strands(strand, "strand")
  plus <- identical(strand, "+")
  grid <- tidyr::crossing(L = lengths, gap = gaps)

  # vectorised COM geometry (the `COM` branch of primer_interval()).  The
  # scalar-IRanges + one-row-tibble loop was a top profile entry: hundreds of
  # allocations per assembly, all of it pure bookkeeping.
  if (plus) {
    start <- snp_i + grid$gap
    end <- start + grid$L - 1L
  } else {
    end <- snp_i - grid$gap
    start <- end - grid$L + 1L
  }
  keep <- start >= 1L & end <= wlen
  cand <- tibble::tibble(
    com = NA_character_, len = grid$L[keep], gap = grid$gap[keep],
    start = start[keep], end = end[keep]
  )
  if (nrow(cand)) {
    # substring(), not subseq(): a single DNAString does not vectorise start/end
    seq_plus <- substring(as.character(window), cand$start, cand$end)
    cand$com <- if (plus) {
      as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(seq_plus)))
    } else {
      seq_plus
    }
  }
  cand <- cand |>
    dplyr::mutate(
      com_gc = gc_frac(.data$com),
      com_tm = primer_tm(.data$com, conditions = conditions),
      run = has_run(.data$com),
      ssr = has_repeat(.data$com)
    ) |>
    dplyr::filter(
      !.data$run, !.data$ssr,
      dplyr::between(.data$com_gc, min_gc, max_gc),
      dplyr::between(.data$com_tm, tm_range[1], tm_range[2])
    ) |>
    dplyr::arrange(abs(.data$com_tm - target_tm))

  if (nrow(cand) == 0L) {
    abort_msg("No common primer passed the filters.",
      i = "Widen `tm_range`/GC or increase `flank` in snp_template()."
    )
  }
  cand |>
    dplyr::mutate(rank = dplyr::row_number()) |>
    new_primer_candidates()
}


# =============================================================================
#  4. Allele-specific primers (the KASP-specific part)
# =============================================================================

#' Plus-strand binding window of an AS primer ending at `anchor`
#' @keywords internal
#' @noRd
as_window <- function(window, anchor, length, strand) {
  iv <- primer_interval(anchor, strand, length, role = "AS")
  Biostrings::subseq(window, IRanges::start(iv), IRanges::end(iv))
}

#' DECIPHER target (= strand bound by the primer) for a binding window
#' @keywords internal
#' @noRd
as_target <- function(seg, strand) {
  if (identical(strand, "+")) Biostrings::reverseComplement(seg) else seg
}

#' Plus-strand allele at a primer's 3' terminus
#'
#' [wobble_mismatch()] reads plus-strand alleles, but a primer on the `"-"`
#' strand carries the complement of the template base at its 3' end, so both must
#' be put on one strand before the pair can be asked whether it is a weak
#' G:T / A:C mismatch.  Used for the indel junction's wobble analogue.
#' @param primer oligo(s) 5'->3'.
#' @param strand the primer's strand (`"+"`/`"-"`).
#' @return the 3'-terminal base as a plus-strand allele.
#' @keywords internal
#' @noRd
plus_3p_base <- function(primer, strand) {
  b <- substr(primer, nchar(primer), nchar(primer))
  minus <- !is.na(strand) & strand == "-"
  if (any(minus)) {
    b[minus] <- as.character(Biostrings::complement(Biostrings::DNAStringSet(b[minus])))
  }
  b
}

#' Build one allele-specific primer on a given strand
#'
#' `anchor` is the plus-strand coordinate of the primer's 3'-terminal base (see
#' [as_anchor()]).  The allele's block (1 nt for a SNP, several nt for an MNP) is
#' inserted at the 3' end of the binding window, so the primer ends on the
#' variant.  If `stab_at` is given, the base `stab_at` positions from the 3' end
#' is replaced by `stab_base` (the deliberate stabilising mismatch).
#'
#' `strand = "+"`: primer matches the plus strand, 3' base at the anchor.
#' `strand = "-"`: primer is the reverse complement, 3' base at the anchor.
#' @keywords internal
#' @noRd
make_as_primer <- function(window, anchor, length, allele, strand = "+",
                           stab_at = NULL, stab_base = NULL, variant_offset = 0L) {
  # Plain strings throughout.  The old body built and mutated a DNAString per
  # configuration (subseq, replaceAt x2, reverseComplement), and the AS grid is
  # 8 lengths x 2 strands x 3 mismatch ranks x up to 3 bases: thousands of S4
  # objects, which dominated the design pass.  The geometry is the same
  # `primer_interval()` the S4 path uses; `block_in_seg()` only differs from a
  # plain 1-based substring when the window runs off the template edge.
  #
  # The allele is folded: it is pasted into the primer as a base, and the "+"
  # path never passes through a `DNAString`, so an ALT written `c` was ordered
  # as a lower-case base while the "-" path (reverseComplement) answered upper
  # (ZV219, ADR 0162).
  allele <- toupper(as.character(allele))
  iv <- primer_interval(anchor, strand, length, role = "AS")
  s <- as.character(window)
  wlen <- nchar(s)
  blk <- block_in_seg(nchar(allele), length, strand, variant_offset)
  if (IRanges::start(iv) < 1L || IRanges::end(iv) > wlen) {
    # the edge case: let `as_window()` pad and the S4 path decide the bases
    seg <- as_window(window, anchor, length, strand)
    p <- Biostrings::replaceAt(seg, blk, allele)
    if (!identical(strand, "+")) p <- Biostrings::reverseComplement(p)
    p <- as.character(p)
  } else {
    # the block is written into the binding window at `blk`; both strands then
    # share one path (`"/"` = the block at the 3' end, `"-"` at its 5' end)
    seg <- substr(s, IRanges::start(iv), IRanges::end(iv))
    p <- paste0(
      substr(seg, 1L, IRanges::start(blk) - 1L), allele,
      substr(seg, IRanges::end(blk) + 1L, nchar(seg))
    )
    if (!identical(strand, "+")) p <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(p)))
  }
  if (!is.null(stab_at)) {
    i <- length - stab_at + 1L # 3'-relative -> 5'-index
    p <- paste0(substr(p, 1L, i - 1L), stab_base, substr(p, i + 1L, nchar(p)))
  }
  p
}

# A budget crossed inside a designer is the same class as the ARMS projection
# refusal, so the panel records `timeout` wherever it is raised: it is a clock,
# not a verdict on the chemistry.
design_budget_timeout <- function(where, budget) {
  structure(
    class = c("marker_locus_timeout", "error", "condition"),
    list(
      message = sprintf(
        "crossed max_seconds_per_locus (%.1f s) while %s.", budget, where
      ),
      call = NULL,
      budget = budget
    )
  )
}

# Fold an avoid set into the discrimination margin.
#
# The ALT arm is the one that must fire only on the target allele, so the avoid
# set is scored on the ALT arm alone: an allele the ALT arm binds better than
# its own template is a false positive the 3' model cannot see.  The REF arm
# binding another allele is not a failure - that allele is simply "not the
# target" and the REF channel is expected to report it.
#
# The score is taken on the AS-binding segment (`mk_target`) of the same
# window, because an efficiency measured on the whole template is not on the
# same scale as `alt_on`.  A variant outside the segment leaves the segment
# untouched, so its margin equals the baseline `alt_on - alt_off` and `pmin()`
# changes nothing.  Reuses `pcr_efficiency()`: no new thermodynamics.
add_avoid_margin <- function(wide, window, avoid, mk_target, temp, P, ions, BPPARAM) {
  pos <- as.integer(avoid$pos)
  alt <- as.character(avoid$alt)
  base <- as.character(window)
  n <- nchar(base)
  keep <- !is.na(pos) & !is.na(alt) & nzchar(alt) &
    pos >= 1L & pos <= n & alt != substring(base, pos, pos)
  pos <- pos[keep]
  alt <- alt[keep]
  if (!length(pos) || !nrow(wide)) {
    return(wide)
  }
  tmpl <- lapply(seq_along(pos), function(k) {
    Biostrings::replaceAt(
      Biostrings::DNAString(base),
      IRanges::IRanges(pos[[k]], pos[[k]]), alt[[k]]
    )
  })
  pairs <- tibble::tibble(
    row = rep(seq_len(nrow(wide)), each = length(tmpl)),
    primer = rep(wide$alt_primer, each = length(tmpl)),
    strand = rep(wide$strand, each = length(tmpl)),
    len = rep(wide$as_length, each = length(tmpl))
  )
  pairs$target <- vapply(seq_len(nrow(pairs)), function(i) {
    mk_target(tmpl[[(i - 1L) %% length(tmpl) + 1L]], pairs$strand[[i]], pairs$len[[i]])
  }, character(1))
  pairs$eff <- pcr_efficiency(pairs$primer, pairs$target,
    temp = temp, P = P, ions = ions, cores = marker_ncores(BPPARAM)
  )
  worst <- tapply(pairs$eff, pairs$row, max)
  wide$discrimination <- pmin(wide$discrimination, wide$alt_on - as.numeric(worst))
  wide
}

#' Grid-search allele-specific primers maximising Taq-based discrimination
#'
#' For every strand, length, secondary-mismatch position and mismatch base we
#' build the REF and ALT allele-anchored primers and predict the PCR efficiency of
#' each on both alleles (DECIPHER).  Discrimination = on-target minus off-target
#' efficiency, averaged over the two primers.  `ref`/`alt` are strings, so the
#' same engine handles SNP (`nchar == 1`) and substitution blocks / MNP (longer).
#'
#' When `alt` holds several alleles (a multi-allelic site), one physical ALT
#' primer has to bind them all: the configuration is scored against every ALT and
#' reduced conservatively - on-target efficiency is the *minimum* over the ALTs,
#' off-target the *maximum*, and the REF primer likewise sees its worst ALT
#' template.  `alt_primer` is reported as the worst-ALT member (a concrete
#' sequence, feeding the thermostability/specificity machinery) and `alt_degen`
#' as the IUPAC consensus over every ALT (the physical degenerate oligo, for
#' display and ordering).
#'
#' @param v_start plus-strand start of the variant block, as one whole position
#'   within `window` (a single base for a SNP).
#' @param ref,alt the alleles as ACGT strings of equal length.  `alt` may hold
#'   more than one allele: a multi-allelic site is then scored against every ALT
#'   and reduced conservatively (see Details).
#' @param strands which strands to consider for the AS primer; `"+"` = forward
#'   primer with the variant as its 3'-terminal block extending downstream, `"-"` =
#'   the mirror-image primer extending upstream.  Both are valid KASP layouts.
#' @examples
#' W <- Biostrings::DNAString(paste(rep("ACGT", 20L), collapse = ""))
#' \dontrun{
#' design_as_primers(W, 40L, ref = "T", alt = "A", lengths = 20:22)
#' }
#' @param window plus-strand template window.
#' @param lengths AS-primer lengths in nt to try: one or more positive whole
#'   numbers.
#' @param stab_ats positions (from the 3' end) for the stabilising mismatch,
#'   as positive whole numbers no larger than the shortest `lengths`;
#'   `NA` = none.  The decided policy ranks `ARMS_EXTRA_MISMATCH_POSITION` first
#'   and `ARMS_EXTRA_MISMATCH_FALLBACK` second (`stab_policy` records which row
#'   carries which); a position outside `stab_ats` is never invented.
#' @param linked optional two-column table (`offset` a 1-based whole position
#'   within `window`, `alt`) of co-segregating substitutions to bake into the ALT haplotype and
#'   ALT primer (makes it mismatch REF twice).
#' @param avoid optional variant table (`pos`, `alt`) of alleles the design
#'   must discriminate against; folded into the ALT arm discrimination margin.
#' @param gc_range,tm_range optional accepted windows; configurations outside
#'   them are dropped **before** the DECIPHER batch (the caller would filter them
#'   afterwards anyway).  `NULL` keeps every configuration.
#' @param temp,P,ions as in [pcr_efficiency()].
#' @param BPPARAM optional `BiocParallel` backend; the batched DECIPHER call and
#'   the 3'-stability map are run across cores (`NULL` = serial).
#' @param conditions reaction conditions for [primer_tm()] (`NULL` = the
#'   historical 50 mM Na / 37 C buffer).  Only the buffer fields of `conditions`
#'   enter the nearest-neighbour Tm.
#' @param variant_offset bases between the variant block and the primer's 3'
#'   terminus, as one non-negative whole number: `0` puts the block at the terminal base (KASP), `1` one base
#'   inside it (ASQ's penultimate placement).
#' @param max_seconds_per_locus wall-clock budget for this call, in seconds
#'   (`Inf` disables it).  It is a deadline held inside the designer - the
#'   DECIPHER batch is scored in slices and the deadline is checked between
#'   them and before the 3'-stability map - so a crossed budget stops the work
#'   and raises a `marker_locus_timeout` condition instead of returning a
#'   partial design.  `panel_design_primers()` records it as `timeout`.
#' @return a tibble, one row per primer configuration, with `strand`,
#'   `as_length`, `stab_at`, `stab_base`, `ref_primer`, `alt_primer`,
#'   `ref_on`/`ref_off`/`alt_on`/`alt_off`, `discrimination`, `tm`, `gc`,
#'   `dg_3p`, `tmpl_start`, `tmpl_end`, `stab_policy`, and `weak_terminal`
#'   (`TRUE` where the REF primer's 3' base faces a weak terminal class on an
#'   ALT template; see ADR 0155).
#' @family design
#' @export
design_as_primers <- function(window, v_start, ref, alt, strands = c("+", "-"),
                              lengths = KASP_AS_LENGTHS, stab_ats = c(NA, 2L, 3L),
                              temp = PCR_EFF$temp, P = PCR_EFF$P, ions = PCR_EFF$ions,
                              linked = NULL, avoid = NULL,
                              gc_range = NULL, tm_range = NULL, BPPARAM = NULL,
                              conditions = NULL, variant_offset = 0L,
                              max_seconds_per_locus = Inf) {
  strands <- check_strands(strands, "strands", multi = TRUE)
  budget_ok <- is.numeric(max_seconds_per_locus) && length(max_seconds_per_locus) == 1L &&
    !is.na(max_seconds_per_locus) && max_seconds_per_locus > 0
  if (!budget_ok) {
    abort_msg("`max_seconds_per_locus` must be one positive number or `Inf`.")
  }
  deadline <- proc.time()[["elapsed"]] + max_seconds_per_locus
  ref_len <- nchar(ref)
  alts <- unique(as.character(alt))
  alts <- alts[!is.na(alts) & nzchar(alts)]
  if (!length(alts)) {
    return(empty_as_primers())
  }
  if (any(nchar(alts) != ref_len)) {
    abort_msg("every `alt` allele must be as long as `ref`")
  }
  gc_range <- check_optional_window(gc_range, "gc_range", unit = c(0, 1))
  tm_range <- check_optional_window(tm_range, "tm_range")
  # IRanges truncates a fractional anchor and `as.integer()` truncates the
  # reported coordinates, so 30.9 built the primer for 30, and 1.9 moved the
  # ALT block while the anchor stayed at 1, so the reported geometry and the
  # molecule disagreed.  A bad `linked$offset` fell through to Biostrings' own
  # "off-limits" error (ADR 0059).  Name the caller's value, then cast once.
  v_start <- check_coord(v_start, "v_start")
  variant_offset <- check_scan_radius(variant_offset, "variant_offset", min = 0L)
  if (!is.null(linked) && nrow(linked) > 0L) {
    off <- suppressWarnings(as.integer(linked$offset))
    bad <- bad_position(linked$offset, min = 1L) | (!is.na(off) & off > length(window))
    if (any(bad)) {
      abort_msg(
        "`linked$offset` must name whole positions inside `window` (1..{length(window)}).",
        i = "Got {paste(format(linked$offset[bad]), collapse = ', ')}."
      )
    }
  }
  # `stab_ats` are DISTANCES from the 3' end (positive), which is what
  # `make_as_primer()` computes with: `i <- length - stab_at + 1`.  The decided
  # policy's constants (ARMS_EXTRA_MISMATCH_POSITION = -3L) are the same
  # positions written as signed 3'-relative offsets; passing one straight in
  # silently put the mismatch past the primer's 5' end.  Refuse the signed form
  # rather than place it wrongly.
  lengths <- check_nucleotide_length(lengths, "lengths", multi = TRUE)
  stab_ats <- check_stab_grid(stab_ats, lengths)
  # linked variants (substitutions and indels co-segregating with the ALT
  # haplotype) are baked into the ALT template and the ALT primer, so it
  # mismatches REF twice; REF is left untouched.  `ref`/`alt` are the template
  # alleles, so a length change (indel) shifts every coordinate downstream of it
  # - including the variant anchor when the edit is upstream of the block.
  if (is.null(linked) || nrow(linked) == 0L) {
    window_alt <- window
    v_alt <- v_start
  } else {
    # `ref` is optional: a lone `(offset, alt)` row is a 1-base substitution
    ref_w <- if ("ref" %in% names(linked)) nchar(as.character(linked$ref)) else rep(1L, nrow(linked))
    ref_w[is.na(ref_w)] <- 1L
    window_alt <- Biostrings::replaceAt(
      window,
      IRanges::IRanges(as.integer(linked$offset), width = ref_w),
      as.character(linked$alt)
    )
    delta <- nchar(as.character(linked$alt)) - ref_w
    delta[is.na(delta)] <- 0L
    before <- as.integer(linked$offset) < v_start
    v_alt <- v_start + sum(delta[before])
  }
  anchor_of <- function(strand) as_anchor(v_start, ref_len, strand, variant_offset)
  anchor_alt <- function(strand) as_anchor(v_alt, ref_len, strand, variant_offset)
  # candidate mismatch bases at `k` bases from the 3' end: any base other than
  # the one the (perfectly matching) primer already carries there.  The base is
  # READ off the window - the same geometry `make_as_primer()` uses, index
  # `L - k + 1` of the 5'->3' primer - rather than built into a whole primer and
  # then `substr()`ed, which cost one S4 object per (length, position, strand).
  mismatch_bases <- function(L, k, strand) {
    iv <- primer_interval(anchor_of(strand), strand, L, role = "AS")
    i <- L - k + 1L # 3'-relative -> 5' index of the primer
    plus_i <- if (identical(strand, "+")) {
      IRanges::start(iv) + i - 1L
    } else {
      # reverse-complementary primer: its 5' base is the window's last base
      IRanges::end(iv) - i + 1L
    }
    base <- as.character(Biostrings::subseq(window, plus_i, plus_i))
    if (!identical(strand, "+")) base <- as.character(Biostrings::complement(Biostrings::DNAString(base)))
    setdiff(BASES, base)
  }

  # enumerate configurations (strand x length x mismatch position x mismatch base)
  cfgs <- tidyr::crossing(strand = strands, as_length = lengths, stab_at = stab_ats)
  # T22: base vectors instead of dplyr::mutate(purrr::pmap(...)) on the grid
  sb <- vector("list", nrow(cfgs))
  for (i in seq_len(nrow(cfgs))) {
    k <- cfgs$stab_at[[i]]
    sb[[i]] <- if (is.na(k)) {
      NA_character_
    } else {
      mismatch_bases(cfgs$as_length[[i]], k, cfgs$strand[[i]])
    }
  }
  cfgs$stab_base <- sb
  cfgs <- tidyr::unnest_longer(cfgs, "stab_base")

  # build each configuration's REF primer ONCE, apply the caller's GC/Tm window,
  # and only then build the ALT primer and score the four targets - the caller
  # drops out-of-window rows anyway, so nothing is built or scored twice
  rp <- vapply(seq_len(nrow(cfgs)), function(i) {
    L <- cfgs$as_length[[i]]
    st <- cfgs$strand[[i]]
    k <- cfgs$stab_at[[i]]
    b <- cfgs$stab_base[[i]]
    make_as_primer(window, anchor_of(st), L, ref,
      strand = st,
      stab_at = if (is.na(k)) NULL else k, stab_base = if (is.na(b)) NULL else b,
      variant_offset = variant_offset
    )
  }, character(1))
  cfgs$ref_primer <- rp
  cfgs$tm <- primer_tm(rp, conditions = conditions)
  cfgs$gc <- gc_frac(rp)
  # the terminal class is a physical base pair: the REF primer's 3' base over
  # the ALT template's base on that strand.  A plus-strand primer carries `ref`
  # against `complement(alt)`; a minus-strand primer carries `complement(ref)`
  # against `alt`.  Weak is Kwok's `minimal` class (T:G / T:C / T:T as
  # primer:template) or the G:T / A:C wobble - the two things
  # `specificity_policy()` already flags and the -2 fallback exists to rescue
  # (ADR 0155).  A multi-allelic site is weak if ANY ALT is, because one
  # physical REF primer has to bind them all; an unnamed class stays FALSE, so
  # it keeps the measured -3 default.
  comp <- function(x) as.character(Biostrings::complement(Biostrings::DNAString(x)))
  ref_base <- as.character(ref)[1L]
  term_class <- function(p, t) {
    identical(marker_mismatch_severity(p, t), "minimal") ||
      paste(sort(c(p, t)), collapse = "") %in% c("AC", "GT")
  }
  weak_pairs <- vapply(cfgs$strand, function(st) {
    if (nchar(ref_base) != 1L) {
      return(FALSE)
    }
    primer_base <- if (identical(st, "+")) ref_base else comp(ref_base)
    template <- if (identical(st, "+")) vapply(alts, comp, character(1)) else alts
    any(vapply(seq_along(template), function(i) {
      nchar(template[[i]]) == 1L && term_class(primer_base, template[[i]])
    }, logical(1)))
  }, logical(1))
  cfgs$weak_terminal <- !is.na(cfgs$stab_at) & weak_pairs
  cfgs$weak_terminal[is.na(cfgs$weak_terminal)] <- FALSE
  # `pmap()` below sees every remaining column, so the policy flag is kept on
  # its own table and joined back by key, because `pmap()` takes its argument
  # names from the column ORDER of `cfgs`
  policy <- tibble::tibble(
    strand = cfgs[["strand"]], as_length = cfgs[["as_length"]],
    stab_at = cfgs[["stab_at"]], stab_base = cfgs[["stab_base"]],
    weak_terminal = cfgs[["weak_terminal"]]
  )
  cfgs$weak_terminal <- NULL
  if (!is.null(gc_range)) {
    keep <- !is.na(cfgs$gc) & cfgs$gc >= gc_range[1L] & cfgs$gc <= gc_range[2L]
    cfgs <- cfgs[keep, , drop = FALSE]
  }
  if (!is.null(tm_range)) {
    keep <- !is.na(cfgs$tm) & cfgs$tm >= tm_range[1L] & cfgs$tm <= tm_range[2L]
    cfgs <- cfgs[keep, , drop = FALSE]
  }
  if (nrow(cfgs) == 0L) {
    return(empty_as_primers())
  }
  cfgs$.row_key <- paste(
    cfgs[["strand"]], cfgs[["as_length"]], cfgs[["stab_at"]], cfgs[["stab_base"]],
    sep = "\r"
  )
  policy$.row_key <- paste(
    policy[["strand"]], policy[["as_length"]], policy[["stab_at"]], policy[["stab_base"]],
    sep = "\r"
  )
  # the on/off targets per configuration and per ALT allele, scored in ONE
  # batched DECIPHER call; a multi-allelic site is scored against every ALT and
  # reduced conservatively below.
  # T22: preallocate the row vectors and build one tibble at the end instead of
  # a tibble + list_rbind() per (configuration, ALT) pair (18.5% of the R
  # profile: dplyr::mutate + purrr::list_rbind + tibble::tibble).
  wt <- policy$weak_terminal[match(cfgs$.row_key, policy$.row_key)]
  n_cfg <- nrow(cfgs)
  n_alt <- length(alts)
  n_rows <- n_cfg * n_alt * 4L
  v_which <- character(n_rows)
  v_primer <- character(n_rows)
  v_target <- character(n_rows)
  v_strand <- character(n_rows)
  v_as_length <- integer(n_rows)
  v_stab_at <- cfgs$stab_at[0][rep(NA_integer_, n_rows)]
  v_stab_base <- character(n_rows)
  v_ref_primer <- character(n_rows)
  v_alt_primer <- character(n_rows)
  v_tm <- numeric(n_rows)
  v_gc <- numeric(n_rows)
  v_weak <- logical(n_rows)
  # derive the stab_at vector type from the input column (keeps NA_integer_ /
  # integer exactly as the old tibble did)
  proto <- cfgs$stab_at
  if (is.numeric(proto)) {
    v_stab_at <- proto[rep(NA_integer_, n_rows)]
  } else {
    v_stab_at <- rep(proto[NA_integer_], n_rows)
  }
  r_i <- 0L
  for (i in seq_len(n_cfg)) {
    strand <- cfgs$strand[[i]]
    L <- cfgs$as_length[[i]]
    stab_at <- cfgs$stab_at[[i]]
    stab_base <- cfgs$stab_base[[i]]
    ref_primer <- cfgs$ref_primer[[i]]
    tm <- cfgs$tm[[i]]
    gc <- cfgs$gc[[i]]
    weak_terminal <- wt[[i]]
    seg_ref <- as_window(window, anchor_of(strand), L, strand)
    t_ref <- as.character(as_target(seg_ref, strand))
    for (a in alts) {
      alt_primer <- make_as_primer(window_alt, anchor_alt(strand), L, a,
        strand = strand,
        stab_at = if (is.na(stab_at)) NULL else stab_at,
        stab_base = if (is.na(stab_base)) NULL else stab_base,
        variant_offset = variant_offset
      )
      seg_alt <- Biostrings::replaceAt(
        as_window(window_alt, anchor_alt(strand), L, strand),
        block_in_seg(ref_len, L, strand, variant_offset), a
      )
      t_alt <- as.character(as_target(seg_alt, strand))
      idx <- r_i + 1:4
      v_which[idx] <- c("ref_on", "ref_off", "alt_on", "alt_off")
      v_primer[idx] <- c(ref_primer, ref_primer, alt_primer, alt_primer)
      v_target[idx] <- c(t_ref, t_alt, t_alt, t_ref)
      v_strand[idx] <- strand
      v_as_length[idx] <- L
      v_stab_at[idx] <- stab_at
      v_stab_base[idx] <- stab_base
      v_ref_primer[idx] <- ref_primer
      v_alt_primer[idx] <- alt_primer
      v_tm[idx] <- tm
      v_gc[idx] <- gc
      v_weak[idx] <- weak_terminal
      r_i <- r_i + 4L
    }
  }
  pairs <- tibble::tibble(
    which = v_which, primer = v_primer, target = v_target,
    strand = v_strand, as_length = v_as_length, stab_at = v_stab_at,
    stab_base = v_stab_base, ref_primer = v_ref_primer,
    alt_primer = v_alt_primer, tm = v_tm, gc = v_gc,
    weak_terminal = v_weak
  )
  # the DECIPHER batch is the expensive stage, so it is scored in slices with the
  # deadline checked between them: a typical call is one slice (the batched call
  # is kept), and a crossed budget stops before the rest is paid for
  chunk <- 512L
  pairs$eff <- numeric(nrow(pairs))
  for (s in split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs)) / chunk))) {
    if (proc.time()[["elapsed"]] > deadline) {
      stop(design_budget_timeout("scoring primer efficiency", max_seconds_per_locus))
    }
    .p0 <- proc.time()[["elapsed"]]
    pairs$eff[s] <- pcr_efficiency(pairs$primer[s], pairs$target[s],
      temp = temp, P = P, ions = ions, cores = marker_ncores(BPPARAM)
    )
    perf_add("pcr_efficiency", proc.time()[["elapsed"]] - .p0, length(s))
  }

  # reduce each configuration over its ALT alleles: one physical primer must bind
  # every ALT, so take the worst on-target (min) and the worst off-target (max);
  # the REF primer likewise sees its worst ALT template.  A single-ALT site is
  # unchanged.  `alt_primer` is the worst-ALT member (a concrete sequence, for
  # the thermostability/specificity machinery); `alt_degen` is the IUPAC
  # consensus over every ALT member - the physical degenerate oligo.
  wide <- pairs |>
    tidyr::pivot_wider(
      id_cols = c(
        "strand", "as_length", "stab_at", "stab_base",
        "ref_primer", "alt_primer", "tm", "gc", "weak_terminal"
      ),
      names_from = "which", values_from = "eff"
    ) |>
    dplyr::group_by(.data$strand, .data$as_length, .data$stab_at, .data$stab_base) |>
    dplyr::summarise(
      ref_primer = dplyr::first(.data$ref_primer),
      # `alt_degen` must merge the ORIGINAL group column, so it is computed before
      # `alt_primer` is (re)assigned below - later expressions see the new column
      alt_degen = merge_iupac(.data$alt_primer),
      alt_primer = .data$alt_primer[which.min(.data$alt_on)],
      tm = dplyr::first(.data$tm),
      gc = dplyr::first(.data$gc),
      weak_terminal = dplyr::first(.data$weak_terminal),
      ref_on = dplyr::first(.data$ref_on),
      ref_off = max(.data$ref_off),
      alt_on = min(.data$alt_on),
      alt_off = max(.data$alt_off),
      .groups = "drop"
    ) |>
    dplyr::mutate(discrimination = ((.data$ref_on - .data$ref_off) + (.data$alt_on - .data$alt_off)) / 2)

  # An avoid allele is an off template like the REF one: a primer that binds it
  # as well as its own template does not discriminate, whatever the 3' mismatch
  # model says.  `discrimination` becomes the smallest margin over every off
  # template (REF, each ALT, each avoid allele); without `avoid` the number is
  # unchanged.
  if (!is.null(avoid) && nrow(avoid)) {
    # the ALT segment is the scale `alt_on` was measured on
    mk_target <- function(w, strand, L) {
      as.character(as_target(as_window(w, anchor_alt(strand), L, strand), strand))
    }
    wide <- add_avoid_margin(wide, window, avoid, mk_target, temp, P, ions, BPPARAM)
  }

  # a deadline is held before the 3'-stability map, the last paid stage
  if (proc.time()[["elapsed"]] > deadline) {
    stop(design_budget_timeout("building the 3'-stability map", max_seconds_per_locus))
  }
  # template-local footprint of the AS primer (genomic coords are added by the
  # caller, which knows the window offset)
  tmpl_iv <- lapply(seq_len(nrow(wide)), function(i) {
    primer_interval(
      anchor_of(wide$strand[[i]]), wide$strand[[i]], wide$as_length[[i]],
      role = "AS"
    )
  })
  wide$tmpl_start <- vapply(tmpl_iv, IRanges::start, integer(1))
  wide$tmpl_end <- vapply(tmpl_iv, IRanges::end, integer(1))
  wide$dg_3p <- terminal_dg(wide$ref_primer, BPPARAM = BPPARAM)
  # rank by the DECIDED position policy before discrimination: the measured
  # default (-3) ahead of the rule-of-thumb fallback (-2), then no mismatch, then
  # anything else the caller asked for.  The pool is unchanged - only the order -
  # so no primer appears or disappears by this policy.  A -2 row is the fallback
  # ONLY when the terminal mismatch is weak; otherwise it is just another
  # position the caller asked for.  Positions are compared by ABSOLUTE value:
  # on this R (4.6.1) the scalar literal `3L == -3L` is FALSE while
  # `c(3L) == -3L` is TRUE, so a signed comparison against a constant is not
  # dependable; position runs -1..-4, so abs() is unambiguous.
  rank_default <- !is.na(wide$stab_at) & abs(wide$stab_at) == abs(ARMS_EXTRA_MISMATCH_POSITION)
  rank_fallback <- !is.na(wide$stab_at) &
    abs(wide$stab_at) == abs(ARMS_EXTRA_MISMATCH_FALLBACK) &
    wide$weak_terminal
  wide$.policy_rank <- ifelse(
    rank_default, 1L,
    ifelse(rank_fallback, 2L, ifelse(is.na(wide$stab_at), 3L, 4L))
  )
  wide$stab_policy <- c("default", "fallback", "none", "other")[wide$.policy_rank]
  wide <- wide[, c(AS_PRIMER_COLS, ".policy_rank"), drop = FALSE]
  ord <- order(wide$.policy_rank, -wide$discrimination, seq_len(nrow(wide)))
  wide <- wide[ord, , drop = FALSE]
  wide$.policy_rank <- NULL
  new_primer_candidates(wide)
}

#' Validated settings for allele-specific primer design
#'
#' The settings of [design_as_primers()] as one checked list (ADR 0229, section 9), so
#' [as_design()] takes five arguments instead of eighteen.  Unknown names are
#' refused, and the geometry knobs are validated when the list is built.
#'
#' @param ... named settings: `strands`, `lengths`, `stab_ats`, `temp`, `P`,
#'   `ions`, `linked`, `avoid`, `gc_range`, `tm_range`, `BPPARAM`, `conditions`,
#'   `variant_offset`, `max_seconds_per_locus`.
#' @return a list of class `as_options`.
#' @examples
#' as_options(lengths = 20:24, stab_ats = NA)
#' @family design
#' @export
as_options <- function(...) {
  opts <- list(
    strands = c("+", "-"), lengths = KASP_AS_LENGTHS, stab_ats = c(NA, 2L, 3L),
    temp = PCR_EFF$temp, P = PCR_EFF$P, ions = PCR_EFF$ions,
    linked = NULL, avoid = NULL, gc_range = NULL, tm_range = NULL,
    BPPARAM = NULL, conditions = NULL, variant_offset = 0L,
    max_seconds_per_locus = Inf
  )
  user <- list(...)
  if (length(user)) {
    if (is.null(names(user)) || any(!nzchar(names(user)))) {
      abort_msg("Every setting passed to `as_options()` must be named.")
    }
    unknown <- setdiff(names(user), names(opts))
    if (length(unknown)) {
      abort_msg(
        "Unknown AS setting(s): {paste(unknown, collapse = ', ')}.",
        i = "Known settings: {paste(names(opts), collapse = ', ')}."
      )
    }
    opts[names(user)] <- user
  }
  opts$strands <- check_strands(opts$strands, "strands", multi = TRUE)
  opts$lengths <- check_nucleotide_length(opts$lengths, "lengths", multi = TRUE)
  opts$stab_ats <- check_stab_grid(opts$stab_ats, opts$lengths)
  opts$temp <- check_temperature(opts$temp, "temp")
  opts$P <- check_salt(opts$P, "P")
  opts$ions <- check_salt(opts$ions, "ions")
  opts$gc_range <- check_optional_window(opts$gc_range, "gc_range", unit = c(0, 1))
  opts$tm_range <- check_optional_window(opts$tm_range, "tm_range")
  opts$variant_offset <- check_scan_radius(opts$variant_offset, "variant_offset", min = 0L)
  budget <- opts$max_seconds_per_locus
  if (!(is.numeric(budget) && length(budget) == 1L && !is.na(budget) && budget > 0)) {
    abort_msg("`max_seconds_per_locus` must be one positive number or `Inf`.")
  }
  structure(opts, class = c("as_options", "list"))
}

#' Grid-search allele-specific primers from a settings list
#'
#' The five-argument entry of [design_as_primers()]: the window and the variant
#' are the target, and every knob is one [as_options()] list.
#'
#' @param window plus-strand template window.
#' @param v_start plus-strand start of the variant block within `window`.
#' @param ref,alt the alleles as ACGT strings of equal length.
#' @param options an [as_options()] list.
#' @return a `primer_candidates` tibble, as [design_as_primers()].
#' @examples
#' W <- Biostrings::DNAString(paste(rep("ACGT", 20L), collapse = ""))
#' \dontrun{
#' as_design(W, 40L, ref = "T", alt = "A", options = as_options(lengths = 20:22))
#' }
#' @family design
#' @export
as_design <- function(window, v_start, ref, alt, options = as_options()) {
  if (!inherits(options, "as_options")) {
    abort_msg("`options` must be the list returned by `as_options()`.")
  }
  design_as_primers(
    window, v_start, ref, alt,
    strands = options$strands, lengths = options$lengths, stab_ats = options$stab_ats,
    temp = options$temp, P = options$P, ions = options$ions,
    linked = options$linked, avoid = options$avoid,
    gc_range = options$gc_range, tm_range = options$tm_range, BPPARAM = options$BPPARAM,
    conditions = options$conditions, variant_offset = options$variant_offset,
    max_seconds_per_locus = options$max_seconds_per_locus
  )
}

#' Can any AS primer clear the caller's GC/Tm window at all?
#'
#' A cheap pre-gate for [design_as_primers()].  The grid is `strands x lengths x
#' mismatch positions x mismatch bases`; a configuration whose REF primer falls
#' outside `gc_range`/`tm_range` is dropped *before* the DECIPHER batch, so when
#' EVERY length fails the window the whole grid is built and discarded for
#' nothing.  This builds one ref primer per length - no stabilising mismatch,
#' which can only shift one base - and answers whether any of them can pass.
#'
#' It is a *necessary* condition, not a decision: it says nothing about whether
#' a survivor also clears the homopolymer/SSR or per-site gates.  A `TRUE` means
#' the caller must run the full engine; a `FALSE` means the full engine cannot
#' return a row, which is the case it exists to skip.
#' @param window,v_start,ref,strands,lengths as in [design_as_primers()].
#' @param gc_range,tm_range the accepted windows (`NULL` = no window).
#' @param conditions reaction conditions for [primer_tm()].
#' @return `TRUE` when at least one length could pass, else `FALSE`.
#' @keywords internal
#' @noRd
as_grid_can_pass <- function(window, v_start, ref, strands, lengths,
                             gc_range = NULL, tm_range = NULL, conditions = NULL,
                             variant_offset = 0L) {
  if (is.null(gc_range) && is.null(tm_range)) {
    return(TRUE)
  }
  ref_len <- nchar(ref)
  cfg <- tidyr::crossing(strand = strands, as_length = lengths) |>
    dplyr::mutate(
      ref_primer = purrr::pmap_chr(
        list(.data$as_length, .data$strand),
        function(L, st) {
          make_as_primer(window, as_anchor(v_start, ref_len, st, variant_offset), L, ref,
            strand = st, variant_offset = variant_offset
          )
        }
      ),
      tm = primer_tm(.data$ref_primer, conditions = conditions),
      gc = gc_frac(.data$ref_primer)
    )
  ok <- rep(TRUE, nrow(cfg))
  if (!is.null(gc_range)) ok <- ok & dplyr::between(cfg$gc, gc_range[1L], gc_range[2L])
  if (!is.null(tm_range)) ok <- ok & dplyr::between(cfg$tm, tm_range[1L], tm_range[2L])
  any(ok, na.rm = TRUE)
}

# The AS-candidate schema, one definition shared by the real table and its
# zero-row twin (so a column added here cannot drift).
AS_PRIMER_COLS <- c(
  "strand", "as_length", "stab_at", "stab_base", "ref_primer", "alt_primer", "alt_degen",
  "ref_on", "ref_off", "alt_on", "alt_off", "discrimination", "tm", "gc",
  "dg_3p", "tmpl_start", "tmpl_end", "weak_terminal", "stab_policy"
)

#' Zero-row `design_as_primers()` result, keeping the schema
#' @keywords internal
#' @noRd
empty_as_primers <- function() {
  new_primer_candidates(tibble::tibble(
    strand = character(), as_length = integer(), stab_at = integer(),
    stab_base = character(), ref_primer = character(), alt_primer = character(),
    alt_degen = character(),
    ref_on = numeric(), ref_off = numeric(), alt_on = numeric(), alt_off = numeric(),
    discrimination = numeric(), tm = numeric(), gc = numeric(), dg_3p = numeric(),
    tmpl_start = integer(), tmpl_end = integer(), weak_terminal = logical(),
    stab_policy = character()
  )[AS_PRIMER_COLS])
}

#' Mark a candidate table as such
#' @keywords internal
#' @noRd
new_primer_candidates <- function(x) {
  structure(x, class = c("primer_candidates", class(x)))
}


# =============================================================================
#  4b. Indels: allele templates + junction-scan allele-specific primers
# =============================================================================

#' Plus-strand REF and ALT allele templates for an indel
#'
#' Both templates share the left flank (up to `snp_i - 1`).  The REF template is
#' the genomic window; the ALT template replaces the REF block with the ALT
#' allele.  Coordinates left of the block are identical, and to the right they
#' differ by `delta = nchar(alt) - nchar(ref)`.
#' @param ref_tmpl plus-strand REF template.
#' @param snp_i template coordinate of the first REF base.
#' @param ref,alt alleles as ACGT strings.
#' @return a list with `ref` and `alt` (`DNAString` templates), `delta` (the
#'   length difference) and the `block_ref`/`block_alt` alleles.
#' @family design
allele_templates <- function(ref_tmpl, snp_i, ref, alt) {
  ref_len <- nchar(ref)
  left <- if (snp_i > 1L) Biostrings::subseq(ref_tmpl, 1L, snp_i - 1L) else Biostrings::DNAString("")
  right <- if (snp_i + ref_len <= length(ref_tmpl)) {
    Biostrings::subseq(ref_tmpl, snp_i + ref_len, length(ref_tmpl))
  } else {
    Biostrings::DNAString("")
  }
  list(
    ref = ref_tmpl,
    alt = Biostrings::xscat(left, Biostrings::DNAString(alt), right),
    delta = nchar(alt) - ref_len,
    block_ref = Biostrings::DNAString(ref),
    block_alt = Biostrings::DNAString(alt)
  )
}

#' Allele-specific primer candidates for an insertion/deletion (junction scan)
#'
#' For indels the two alleles differ in *length*, so a fixed-offset substitution
#' no longer applies.  Instead each primer is built from its own allele template
#' and slid along the junction: every candidate is a perfect match to its own
#' allele, and its PCR efficiency against the OTHER allele is scored with
#' DECIPHER (the same Taq-aware model used elsewhere).  The placement that
#' actually discriminates is therefore chosen by the physics, not by a hand rule.
#'
#' @param ref_tmpl plus-strand template (small design window).
#' @param snp_i template coordinate of the first REF base.
#' @param ref,alt alleles as ACGT strings with `nchar(ref) != nchar(alt)`.
#' @param lengths AS-primer lengths to try.
#' @return tidy tibble of candidates: `allele` (`ref`/`alt`), `strand`,
#'   `as_length`, `as_start`/`as_end` (this allele template's coords), `primer`,
#'   `on_eff`, `off_eff`, `discrimination`, `tm`, `gc`.
#' @param strands strands to scan.
#' @param temp,P,ions as in [pcr_efficiency()].
#' @param gc_range,tm_range optional accepted windows; candidates outside them are
#'   dropped **before** the DECIPHER calls.  `NULL` keeps every candidate.
#' @param BPPARAM optional `BiocParallel` backend for the batched DECIPHER calls.
#' @param conditions reaction conditions for [primer_tm()] (`NULL` = the
#'   historical 50 mM Na / 37 C buffer).  Only the buffer fields of `conditions`
#'   enter the nearest-neighbour Tm.
#' @family design
design_as_primers_indel <- function(ref_tmpl, snp_i, ref, alt,
                                    strands = c("+", "-"), lengths = 18:32,
                                    temp = PCR_EFF$temp, P = PCR_EFF$P, ions = PCR_EFF$ions,
                                    gc_range = NULL, tm_range = NULL, BPPARAM = NULL,
                                    conditions = NULL) {
  strands <- check_strands(strands, "strands", multi = TRUE)
  ref_len <- nchar(ref)
  alt_len <- nchar(alt)
  if (ref_len == alt_len) {
    abort_msg(
      "design_as_primers_indel() needs unequal alleles; use design_as_primers() for a substitution."
    )
  }
  at <- allele_templates(ref_tmpl, snp_i, ref, alt)
  gc_range <- check_optional_window(gc_range, "gc_range", unit = c(0, 1))
  tm_range <- check_optional_window(tm_range, "tm_range")

  # The OTHER allele's version of a window on THIS template: the window's block
  # overlap is replaced by the other allele, flanks kept.  Windows that miss the
  # block are identical on both alleles (no discrimination).
  substitute_block <- function(tmpl, other_block, block_len, s, e) {
    block_end <- snp_i + block_len - 1L
    if (s > block_end || e < snp_i) {
      return(Biostrings::subseq(tmpl, s, e))
    }
    left <- if (s < snp_i) Biostrings::subseq(tmpl, s, snp_i - 1L) else Biostrings::DNAString("")
    right <- if (e > block_end) Biostrings::subseq(tmpl, block_end + 1L, e) else Biostrings::DNAString("")
    Biostrings::xscat(left, other_block, right)
  }

  build <- function(allele, tmpl, other_block, block_len, strand, L, e) {
    if (identical(strand, "+")) {
      s <- e - L + 1L
      ee <- e
    } else {
      s <- e
      ee <- e + L - 1L
    }
    if (s < 1L || ee > length(tmpl)) {
      return(NULL)
    }
    seg <- Biostrings::subseq(tmpl, s, ee)
    primer <- if (identical(strand, "+")) {
      as.character(seg)
    } else {
      as.character(Biostrings::reverseComplement(seg))
    }
    off_seg <- substitute_block(tmpl, other_block, block_len, s, ee)
    tibble::tibble(
      allele = allele, strand = strand, as_length = L,
      as_start = s, as_end = ee, primer = primer,
      on = as.character(as_target(seg, strand)),
      off = as.character(as_target(off_seg, strand))
    )
  }

  cand <- purrr::pmap(
    tidyr::crossing(allele = c("ref", "alt"), strand = strands, as_length = lengths),
    function(allele, strand, as_length) {
      tmpl <- if (allele == "ref") at$ref else at$alt
      oblk <- if (allele == "ref") at$block_alt else at$block_ref
      blen <- if (allele == "ref") ref_len else alt_len
      # 3'-end placements: from one base before the block to one past its end
      ends <- seq.int(max(1L, snp_i - 1L), min(length(tmpl), snp_i + blen))
      purrr::map(ends, function(e) build(allele, tmpl, oblk, blen, strand, as_length, e)) |>
        purrr::list_rbind()
    }
  ) |>
    purrr::list_rbind()
  if (nrow(cand) == 0L) abort_msg("No indel AS-primer placement fit inside the design window.")

  # apply the caller's GC/Tm window before the DECIPHER calls (the caller drops
  # those rows afterwards anyway); an empty result is left for the caller
  cand$tm <- primer_tm(cand$primer, conditions = conditions)
  cand$gc <- gc_frac(cand$primer)
  if (!is.null(gc_range)) {
    cand <- dplyr::filter(cand, dplyr::between(.data$gc, gc_range[1L], gc_range[2L]))
  }
  if (!is.null(tm_range)) {
    cand <- dplyr::filter(cand, dplyr::between(.data$tm, tm_range[1L], tm_range[2L]))
  }
  if (nrow(cand) == 0L) {
    return(empty_indel_primers())
  }

  cores <- marker_ncores(BPPARAM)
  cand$on_eff <- pcr_efficiency(cand$primer, cand$on, temp = temp, P = P, ions = ions, cores = cores)
  cand$off_eff <- pcr_efficiency(cand$primer, cand$off, temp = temp, P = P, ions = ions, cores = cores)
  cand |>
    dplyr::mutate(discrimination = .data$on_eff - .data$off_eff) |>
    dplyr::select(
      "allele", "strand", "as_length", "as_start", "as_end", "primer",
      "on_eff", "off_eff", "discrimination", "tm", "gc"
    ) |>
    dplyr::arrange(dplyr::desc(.data$discrimination))
}

#' Zero-row `design_as_primers_indel()` result, keeping the schema
#' @keywords internal
#' @noRd
empty_indel_primers <- function() {
  tibble::tibble(
    allele = character(), strand = character(), as_length = integer(),
    as_start = integer(), as_end = integer(), primer = character(),
    on_eff = numeric(), off_eff = numeric(), discrimination = numeric(),
    tm = numeric(), gc = numeric()
  )
}
