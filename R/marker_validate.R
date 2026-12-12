# =============================================================================
#  marker_validate.R  --  one rule for a count argument
# =============================================================================
#  A count is a single whole number inside a range.  Four gates spelled that
#  rule out by hand (`max_markers`, `spacer_len`, `min_lines`, `min_evidence`)
#  and drifted: `marker_one_pot(max_markers = Inf)` left the `if` condition at
#  `NA` and raised base R's "missing value where TRUE/FALSE needed" instead of
#  the package message, and `min_evidence = Inf` was accepted as a count.  The
#  predicate below is the one definition (ADR 0044); a caller keeps its own
#  message and does its own `as.integer()` afterwards.
#
#  A position and a proportion are judged the same way - by the value the caller
#  gave, before any cast - and live here too: `bad_position()` (ADR 0045) and
#  `bad_proportion()` (ADR 0086, with `check_variant_weights()`).
# =============================================================================

#' Is a value a single whole number inside a range?
#'
#' `NA`, `NaN`, `Inf`, a character and a vector all answer `FALSE`, so an
#' `if (!is_whole_number(x))` gate reaches its own message instead of failing
#' on `NA`.  `is.numeric()` runs first and `&&` short-circuits, so the range
#' comparisons never see a non-number.
#' @param x the candidate value.
#' @param min smallest accepted value; `1L` for a positive count, `0L` for a
#'   non-negative one.
#' @param max largest accepted value that still fits an integer, by default.
#' @return a single logical.
#' @keywords internal
#' @noRd
is_whole_number <- function(x, min = 1L, max = .Machine$integer.max) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= min && x <= max && x == round(x)
}

#' Check a numeric window before it is used
#'
#' A Tm or GC window is a promise about the candidates the designer accepts:
#' `inner_tm = c(55, NA)`, a reversed `c(65, 55)` and a percent
#' `gc_range = c(40, 60)` all reached `mean()` and the filters as a fact, and
#' the caller saw only "no LAMP primer set passed" (ADR 0088).  The check runs
#' on the value the caller gave and returns it unchanged.
#' @param x the candidate window: one finite number, or an increasing pair.
#' @param arg the argument name for the message.
#' @param unit the accepted interval of one bound; `c(0, 1)` for a proportion
#'   window, `NULL` when any finite number is a bound.
#' @return the window, unchanged.
#' @keywords internal
#' @noRd
check_window <- function(x, arg, unit = NULL) {
  ok <- is.numeric(x) && length(x) %in% 1:2 && all(is.finite(x)) &&
    (length(x) == 1L || x[[1L]] <= x[[2L]])
  if (ok && !is.null(unit)) {
    ok <- all(x >= unit[[1L]] & x <= unit[[2L]])
  }
  if (!ok) {
    abort_msg(paste0(
      "`{arg}` must be ",
      if (is.null(unit)) {
        "one or two increasing numbers"
      } else {
        paste0("one or two increasing fractions in [", unit[[1L]], ", ", unit[[2L]], "]")
      },
      "; got [", paste(format(x), collapse = ", "), "]."
    ))
  }
  x
}

#' Check a strand selector before it places a primer
#'
#' Every strand comparison in the designers is `identical(strand, "+")`: any
#' other spelling takes the minus branch, and the returned row still carries the
#' caller's spelling.  `strand = "x"` therefore designed the reverse-strand
#' molecule and labelled it `"x"`; an empty `strands` designed nothing and looked
#' like "no candidate" (ADR 0090).
#' @param x the selector: `"+"`, `"-"`, or for `multi`, a non-empty subset.
#' @param arg the argument name for the message.
#' @param multi whether more than one strand is legal (`strands` arguments).
#' @return the selector, unchanged.
#' @keywords internal
#' @noRd
check_strands <- function(x, arg, multi = FALSE) {
  ok <- is.character(x) && length(x) >= 1L && !anyNA(x) &&
    all(x %in% c("+", "-")) && (multi || length(x) == 1L)
  if (!ok) {
    abort_msg(paste0(
      "`{arg}` must be ", if (multi) "one or more of " else "one of ",
      "\"+\" and \"-\"; got [", paste(format(x), collapse = ", "), "]."
    ))
  }
  x
}

#' Check a ranking target before it ranks
#'
#' A designer ranks its candidates by `abs(value - target)`, so a `target` that
#' is not one finite number silently removes the ranking: `NA` makes every gap
#' `NA` (the input order survives), and a pair is recycled across the column and
#' changes which candidate wins.  The check runs on the value the caller gave and
#' returns it unchanged (ADR 0089).
#' @param x the candidate target: one finite number.
#' @param arg the argument name for the message.
#' @return the target, unchanged.
#' @keywords internal
#' @noRd
check_target <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
    abort_msg(paste0(
      "`{arg}` must be one finite number; got [",
      paste(format(x), collapse = ", "), "]."
    ))
  }
  x
}

#' Check an optional window before it filters
#'
#' Several entries take `gc_range`/`tm_range` as an optional window where
#' `NULL` means "no window".  `NULL` is allowed; any other value is judged by
#' [check_window()], so a percent, `NA` or reversed window names its argument
#' instead of looking like "no candidates" (ADR 0088, ZV118).
#' @param x the window or `NULL`.
#' @param arg the argument name for the message.
#' @param unit the accepted interval of one bound; `c(0, 1)` for a proportion
#'   window, `NULL` when any finite number is a bound.
#' @return the window, unchanged, or `NULL`.
#' @keywords internal
#' @noRd
check_optional_window <- function(x, arg, unit = NULL) {
  if (is.null(x)) {
    return(NULL)
  }
  check_window(x, arg, unit = unit)
}

#' Check a window declared as two scalars
#'
#' `min_gc`/`max_gc` are one window written as two arguments: a percent bound,
#' `NA`, a reversed pair or a two-element bound reached the filter as a fact.
#' Each bound is judged by [check_window()] under its own name, then the pair is
#' required to be increasing (ADR 0088, ZV118).
#' @param lo,hi the lower and upper bound.
#' @param lo_arg,hi_arg the argument names for the message.
#' @param unit the accepted interval of one bound; see [check_window()].
#' @return a length-two numeric vector `c(lo, hi)`.
#' @keywords internal
#' @noRd
check_window_pair <- function(lo, hi, lo_arg, hi_arg, unit = NULL) {
  lo <- check_window(lo, lo_arg, unit = unit)
  hi <- check_window(hi, hi_arg, unit = unit)
  if (length(lo) != 1L || length(hi) != 1L) {
    abort_msg("`{lo_arg}` and `{hi_arg}` must each be one number; got {lo} and {hi}.")
  }
  if (lo > hi) {
    abort_msg("`{lo_arg}` must not exceed `{hi_arg}`; got {lo} and {hi}.")
  }
  c(lo, hi)
}

#' Check a whole-number search radius before the cast
#'
#' `as.integer()` truncates `1.9` to `1`, so a search silently uses a narrower
#' radius than the caller named; `-1` and `Inf` reach the engine's own error.
#' The check runs on the value the caller gave and returns the integer the
#' engine can use (ADR 0047).
#' @param x the candidate radius.
#' @param arg the argument name for the message.
#' @param min smallest accepted value; `0L` for a mismatch radius, `1L` for a
#'   seed length.
#' @return the radius as a single integer.
#' @keywords internal
#' @noRd
check_scan_radius <- function(x, arg, min = 0L) {
  if (!is_whole_number(x, min = min)) {
    abort_msg(
      "`{arg}` must be one {if (min > 0L) \"positive\" else \"non-negative\"} whole number."
    )
  }
  as.integer(x)
}

#' Check a count cap that may be switched off with `Inf`
#'
#' A cap is either a count or the explicit `Inf` for "no cap".  `NA` is not a
#' synonym for `Inf`: `is.finite(NA)` is `FALSE`, so the footprint cap of
#' `assemble_kasp_assay()` silently disappeared, and a pair reached base R's
#' `if` as "the condition has length > 1" (ADR 0101).
#' @param x the candidate cap.
#' @param arg the argument name for the message.
#' @return the cap as a single integer, or `Inf`.
#' @keywords internal
#' @noRd
check_count_cap <- function(x, arg) {
  if (identical(x, Inf)) {
    return(Inf)
  }
  if (!is_whole_number(x, min = 0L)) {
    abort_msg("`{arg}` must be one non-negative whole number or `Inf`; got {format(x)}.")
  }
  as.integer(x)
}

#' Check a search bound that may be switched off with `Inf`
#'
#' The three search knobs of the KASP design path (`specificity_candidates`,
#' `pair_screen`, `as_beam`) default to `Inf`: "no truncation", prune only what
#' arithmetic or domination proves cannot win.  A finite value is still a legal
#' caller-requested bound, so it must be judged by spelling before the cast; `NA`
#' is not `Inf` (ADR 0101).
#' @param x the bound.
#' @param arg the argument name for the message.
#' @param min the smallest legal finite value.
#' @return the bound as a single integer, or `Inf`.
#' @keywords internal
#' @noRd
check_search_cap <- function(x, arg, min = 0L) {
  if (identical(x, Inf)) {
    return(Inf)
  }
  if (!is_whole_number(x, min = min)) {
    abort_msg(
      "`{arg}` must be one {if (min > 0L) \"positive\" else \"non-negative\"} whole number or `Inf`; got {format(x)}."
    )
  }
  as.integer(x)
}

#' Check a base-pair threshold before the cast
#'
#' `as.integer()` truncates `5.9` to `5`, so a design gate silently accepts a
#' winner its caller's threshold rejects (ADR 0048).  The check runs on the
#' value the caller gave and returns the integer the designer can use.
#' @param x the candidate number of base pairs.
#' @param arg the argument name for the message.
#' @return the threshold as a single integer.
#' @keywords internal
#' @noRd
check_base_pairs <- function(x, arg) {
  if (!is_whole_number(x, min = 1L)) {
    abort_msg("`{arg}` must be one positive whole number of base pairs.")
  }
  as.integer(x)
}

#' Check one amount before the arithmetic
#'
#' A volume or a concentration is a physical quantity: one finite number, and
#' positive unless zero is a meaningful "none" (template-free control).  The
#' recipe multiplied a negative volume, `NA` or a spelling through the totals
#' and printed a plan nobody can pipette (ADR 0094).
#' @param x the candidate amount.
#' @param arg the argument name for the message.
#' @param allow_zero whether `0` is a legal amount.
#' @return the amount, unchanged.
#' @keywords internal
#' @noRd
check_amount <- function(x, arg, allow_zero = FALSE) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) &&
    (if (allow_zero) x >= 0 else x > 0)
  if (!ok) {
    abort_msg(paste0(
      "`{arg}` must be one ", if (allow_zero) "non-negative" else "positive",
      " number; got ", format(x), "."
    ))
  }
  x
}

#' Check a worker count before the cast
#'
#' `as.integer(0.5)` is `0` and `as.integer(Inf)` is `NA`, so a truncated worker
#' count stalls an external build or reaches it as a missing value (ADR 0049).
#' The check runs on the value the caller gave and returns the integer the
#' engine can use.
#' @param x the candidate number of workers.
#' @param arg the argument name for the message.
#' @return the count as a single integer.
#' @keywords internal
#' @noRd
check_worker_count <- function(x, arg) {
  if (!is_whole_number(x, min = 1L)) {
    abort_msg("`{arg}` must be one positive whole number of workers.")
  }
  as.integer(x)
}

#' Which positions are not positive whole numbers?
#'
#' The vectorised counterpart of `is_whole_number()` for a coordinate column.
#' `as.integer()` truncates, so a normaliser that casts first can never see a
#' fraction: `250.9` becomes `250` and matches a target at another locus
#' (ADR 0045).  A character `"250"` is accepted when it casts exactly; `NA`,
#' `Inf`, a negative and `250.9` are not.
#' @param x a coordinate vector.
#' @param min smallest accepted value.
#' @return a logical vector, `TRUE` where the value is not a usable position.
#' @keywords internal
#' @noRd
bad_position <- function(x, min = 1L) {
  iv <- suppressWarnings(as.integer(x))
  # `&` is not short-circuiting: a character column must not reach `round()`,
  # or the promised message is replaced by a base R error (ADR 0045 amendment).
  # A character column is judged by its spelling: as.integer("250.9") is 250
  # and as.integer("1e3") is 1000, so only the text can refuse them (ADR 0068).
  frac <- if (is.numeric(x)) {
    !is.finite(x) | x != round(x)
  } else if (is.character(x)) {
    !grepl("^ *[+-]?[0-9]+ *$", x)
  } else {
    # A factor, a logical, a complex or a list is not a spelling of a
    # position: `as.integer()` returns a factor code, a coerced 0/1 or a
    # truncated first element, so the unit is refused rather than guessed
    # (ADR 0045 amendment).
    rep(TRUE, length(x))
  }
  is.na(x) | is.na(iv) | iv < min | frac
}

#' Which values are not proportions?
#'
#' An allele frequency or a haplotype share is a proportion: one finite number
#' in `[0, 1]`.  A table in percent (`5`), a negative share and a spelling that
#' does not cast (`"5%"`) are not frequencies, yet the weight readers accepted
#' them and they changed the scores: `variant_load_in()` summed `5` for one
#' variant, a negative weight made a variant *better* than a clean site, and the
#' haplotype reader turned an unparseable share into `0`, silently removing that
#' haplotype from the population (ADR 0086).  The vectorised predicate is the one
#' definition; a caller keeps its own message.
#'
#' `NA` answers `FALSE`: a missing value is an absence, which each reader
#' resolves in its own documented way (a variant weight counts `1`, a haplotype
#' share is refused).  `NaN` is not a spelling of a frequency and answers `TRUE`,
#' like a factor, logical or complex column, whose `as.numeric()` would be a
#' code, a `0/1` or a lost imaginary part.
#' @param x a frequency vector.
#' @return a logical vector, `TRUE` where a present value is not a proportion.
#' @keywords internal
#' @noRd
bad_proportion <- function(x) {
  n <- length(x)
  if (is.factor(x) || is.logical(x) || is.complex(x) || is.list(x)) {
    return(rep(TRUE, n))
  }
  v <- if (is.character(x)) suppressWarnings(as.numeric(x)) else as.numeric(x)
  misspelled <- is.na(v) & !is.na(x)
  is.nan(x) | (!is.na(x) & (misspelled | !is.finite(v) | v < 0 | v > 1))
}

#' Check per-variant frequency weights
#'
#' `pop_freq` weights every variant's load and expected dropout, so a value
#' outside `[0, 1]` is refused before it scores anything; a missing weight is
#' the documented "count the variant once" fallback of
#' `variant_load_in()`, not a zero cost (ADR 0086).
#' @param x the weight column, or `NULL` when the table carries none.
#' @param arg the column name for the message.
#' @return the weights as a numeric vector with `NA` replaced by `1`, or `NULL`.
#' @keywords internal
#' @noRd
check_variant_weights <- function(x, arg = "pop_freq") {
  if (is.null(x)) {
    return(NULL)
  }
  bad <- bad_proportion(x)
  if (any(bad)) {
    abort_msg(
      "`{arg}` must be one frequency in [0, 1] per variant; row {which(bad)[[1L]]} is {format(x[bad][[1L]])}."
    )
  }
  w <- suppressWarnings(as.numeric(x))
  w[is.na(w)] <- 1
  w
}

#' Check one proportion argument
#'
#' A frequency floor is a proportion like a frequency is: `min_alt_freq = -1`
#' made the population check always pass, `5` made it always fail, and `NA`
#' reached base R's `if` with a message naming no argument (ADR 0086).
#' @param x the candidate proportion.
#' @param arg the argument name for the message.
#' @return the proportion as a single number.
#' @keywords internal
#' @noRd
check_proportion <- function(x, arg) {
  if (length(x) != 1L || is.na(x) || bad_proportion(x)) {
    abort_msg("`{arg}` must be one proportion in [0, 1]; got {format(x)}.")
  }
  as.numeric(x)
}

#' Check an argument is an assembled assay record
#'
#' `marker_design_checks()` and `marker_risk()` read `assay$evaluation`,
#' `assay$scheme` and `assay$limits`, so `$` on an atomic aborts in base R with
#' "$ operator is invalid for atomic vectors", naming neither the function nor
#' the argument (ADR 0151).  A data frame is a list but not a record: it was
#' graded from no evaluation at all.  An empty list stays a record with nothing
#' to grade.
#' @param assay the candidate record.
#' @param info the remedy line for the message.
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
check_assay_record <- function(assay,
                               info = "Pass the object a `design_*_marker()` call returned.") {
  if (!is.list(assay) || is.data.frame(assay)) {
    abort_msg(
      "`assay` is not an assembled assay: it is {.cls {class(assay)[1L]}}.",
      i = info
    )
  }
  invisible(NULL)
}

#' Check one coordinate before the read
#'
#' `as.integer()` truncates `2.9` to `2`, so a region read silently starts at a
#' base the caller never named; `NA` and `Inf` reach the engine's own error.
#' The check runs on the value the caller gave and returns the integer the reader
#' can use (ADR 0050).
#' @param x the candidate coordinate.
#' @param arg the argument name for the message.
#' @return the coordinate as a single integer.
#' @keywords internal
#' @noRd
check_coord <- function(x, arg) {
  if (length(x) != 1L || bad_position(x)) {
    abort_msg("`{arg}` must be one positive whole number; got {format(x)}.")
  }
  as.integer(x)
}

#' Check a chromosome selector is one name
#'
#' A chromosome selector is a name, not a set: each reader compares the
#' caller's value against one column, so a vector is recycled against the rows
#' and the answer depends on the table's length, not on the name written
#' (ADR 0072, 0113).  `NULL` means "no filter" and stays `NULL`.
#' @param chrom the selector.
#' @return `chrom`, unchanged, or `NULL`.
#' @keywords internal
#' @noRd
check_chrom_name <- function(chrom) {
  if (is.null(chrom)) {
    return(NULL)
  }
  if (length(chrom) != 1L || is.na(chrom) || !nzchar(chrom)) {
    abort_msg("`chrom` must be one chromosome name.")
  }
  chrom
}


#' Check one or more nucleotide lengths before the design grid
#'
#' `as.integer()` truncates `20.9` to `20`, so a guide or spacer is designed
#' one base shorter than the caller named — a different cut position, not a
#' cosmetic difference (ADR 0051).  The check runs on the value the caller gave
#' and returns the integer vector the designer can use.
#' @param x the candidate lengths in nucleotides.
#' @param arg the argument name for the message.
#' @param multi whether a series is accepted; a single length is the default.
#' @return the lengths as an integer vector, in the caller's order.
#' @keywords internal
#' @noRd
check_nucleotide_length <- function(x, arg, multi = FALSE) {
  if (length(x) && (multi || length(x) == 1L) && !any(bad_position(x))) {
    return(as.integer(x))
  }
  if (multi) {
    abort_msg("`{arg}` must be one or more positive whole numbers of nucleotides; got {format(x)}.")
  }
  abort_msg("`{arg}` must be one positive whole number of nucleotides; got {format(x)}.")
}

#' Check a stabilising-mismatch grid before the primer grid
#'
#' `stab_ats` are distances from the 3' end, so a signed policy constant
#' (`-3L`) or a fractional distance would place the mismatch outside the primer
#' (ADR 0054, ADR 0059).  The grid is checked once here and reused by
#' [design_as_primers()] and by the settings lists of ADR 0229 §9.
#' @param stab_ats distances from the 3' end; `NA` means no stabilising base.
#' @param lengths the primer lengths the grid is used on (already validated).
#' @return `stab_ats` as integers.
#' @keywords internal
#' @noRd
check_stab_grid <- function(stab_ats, lengths) {
  if (any(stab_ats < 0L, na.rm = TRUE)) {
    abort_msg(
      "`stab_ats` are distances from the 3' end and must be positive (or NA).",
      i = "Got {paste(unique(stab_ats[stab_ats < 0L]), collapse = ', ')}",
      i = "The signed policy constant means abs(): -3L -> 3L."
    )
  }
  bad_stab <- !is.na(stab_ats) & bad_position(stab_ats, min = 1L)
  if (any(bad_stab)) {
    abort_msg(
      "`stab_ats` are distances from the 3' end and must be positive whole numbers (or NA).",
      i = "Got {paste(format(stab_ats[bad_stab]), collapse = ', ')}."
    )
  }
  stab_ats <- as.integer(stab_ats)
  if (any(!is.na(stab_ats) & stab_ats > min(lengths))) {
    abort_msg(
      "`stab_ats` must name a base inside every primer; the shortest `lengths` is {min(lengths)}."
    )
  }
  stab_ats
}
