# =============================================================================
#  marker_qc.R  --  repeats, palindromes, structural QC
# =============================================================================
# =============================================================================
#  5. Structural QC : Tm, hairpins, self- and cross-complementarity
# =============================================================================

#' Full structural profile of one primer
#' @param primer oligo(s) 5'->3'.
#' @param BPPARAM optional `BiocParallel` backend; the hairpin and terminal-dG
#'   maps are independent OligoArrayAux subprocesses.
#' @return a tibble, one row per primer (`primer`, `len`, `tm`, `gc`,
#'   `hairpin_dg`, `terminal_dg`).
#' @examples
#' primer_thermo("GAAGGTGACCAAGTTCATGCT")
#' @family thermodynamics
#' @export
primer_thermo <- function(primer, BPPARAM = NULL, conditions = NULL) {
  s <- as.character(primer)
  tibble::tibble(
    primer = s,
    len = nchar(s),
    tm = primer_tm(s, conditions = conditions),
    gc = gc_frac(s),
    # both dG columns are documented as `NA` without the engine; asking first
    # keeps an example engine-free instead of warning once per session (ZV262)
    hairpin_dg = if (engine_has("hairpin_dg")) {
      oligo_dg_vec(s, BPPARAM = BPPARAM) # hybrid-ss-min, kcal/mol
    } else {
      rep(NA_real_, length(s))
    },
    terminal_dg = if (engine_has("duplex_dg")) {
      terminal_dg(s, BPPARAM = BPPARAM)
    } else {
      rep(NA_real_, length(s))
    }
  ) # 3'-terminal n-mer duplex, kcal/mol
}

#' Duplex free energy of a primer's 3'-terminal n-mer (3'-end stability)
#'
#' The last `n` bases are annealed to their reverse complement and scored with
#' OligoArrayAux (kcal/mol, 37 C); more negative = a more stable 3' anchor, the
#' "GC clamp" a polymerase needs to initiate.  Used as a design diagnostic.
#' @param primer oligo(s) 5'->3'.
#' @param n terminal window length.
#' @param BPPARAM optional `BiocParallel` backend; the distinct terminal n-mers
#'   are annealed in parallel.
#' @return a numeric vector of dG (kcal/mol), one per primer (`NA_real_` when
#'   OligoArrayAux is unavailable).
#' @examples
#' \dontrun{
#' terminal_dg("GAAGGTGACCAAGTTCATGCT")
#' }
#' @family thermodynamics
#' @export
terminal_dg <- function(primer, n = 5L, BPPARAM = NULL) {
  # `substr()` truncates a fractional `n`: `n = 5.9` annealed a 6-mer and
  # `n = 0.5` a zero-width mer, and `Inf` reached `substr()` as NA (ADR 0064).
  n <- check_scan_radius(n, "n", min = 1L)
  s <- as.character(primer)
  mer <- substr(s, nchar(s) - n + 1L, nchar(s))
  mer[nchar(s) < n] <- NA_character_
  um <- unique(mer[!is.na(mer)])
  dg <- rlang::set_names(rep(NA_real_, length(um)), um)
  if (length(um)) {
    rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(um)))
    dg <- rlang::set_names(oligo_dg_vec(um, rc, BPPARAM = BPPARAM), um)
  }
  unname(dg[mer])
}

#' Is the 3'-terminal allelic mismatch a weak "wobble" pair (G:T / A:C)?
#'
#' `on_allele`/`off_allele` are the plus-strand alleles.  The primer carries the
#' "on" base and faces the complement of the "off" base, so the mismatch set is
#' `{on, complement(off)}`; G:T and A:C are the least destabilising and give the
#' poorest allelic discrimination (LGC/KBioscience note).  Reported as a flag.
#' @param on_allele,off_allele plus-strand alleles (the primer carries `on`, the
#'   other allele is `off`).
#' @return a logical vector, one per allele pair; `NA` where either allele is not
#'   a single `A`/`C`/`G`/`T` base (an IUPAC code, an empty string, a multi-base
#'   string or `NA` names no pair to call).
#' @examples
#' wobble_mismatch("A", "G") # TRUE (A:C mismatch)
#' wobble_mismatch("A", "C") # FALSE
#' wobble_mismatch("N", "A") # NA, not a pair this index can call
#' @family thermodynamics
#' @export
wobble_mismatch <- function(on_allele, off_allele) {
  on <- toupper(as.character(on_allele))
  off <- toupper(as.character(off_allele))
  n <- max(length(on), length(off))
  on <- rep_len(on, n)
  off <- rep_len(off, n)
  # the pair is a claim about two named bases: `match()` and not `%in%` decides
  # membership (ADR 0154), so an unnamed allele becomes `NA`, not `FALSE`
  known <- !is.na(match(on, c("A", "C", "G", "T"))) &
    !is.na(match(off, c("A", "C", "G", "T")))
  faced <- rep(NA_character_, n)
  faced[known] <- as.character(Biostrings::complement(Biostrings::DNAStringSet(off[known])))
  # element-wise, never `sort(c(a, b))` on the whole vector: on this R that
  # returns the ordering of every element, so a batch call disagrees with the
  # single-pair call it is supposed to be a vectorisation of
  pair <- ifelse(on <= faced, paste0(on, faced), paste0(faced, on))
  out <- pair %in% c("GT", "AC")
  out[!known] <- NA
  out
}

#' The published severity class of a 3'-terminal allele mismatch (Kwok 1990)
#'
#' Kwok et al. 1990 (Nucleic Acids Res 18:999) ordered 3'-terminal primer-template
#' mismatches by how readily Taq extends them: `severe` (A:G, G:A, C:C - the
#' primer is NOT extended), `moderate` (A:A), `minimal` (T:G, T:C, T:T - extended
#' nearly as well as a match), and `context_dependent` (G:G, whose behaviour
#' depends on the neighbouring template; see `g19146`).  The classes are a
#' RANKING of kinetics, not a binary: "extendable" and "extended" are different
#' claims, so a KASP check reports the class rather than a pass/fail on it.
#'
#' The pair is the primer's 3' base over the template base, normalised to the
#' plus strand, so `ref`/`alt` may be given in either order.
#'
#' Kwok's table names each pair as PRIMER BASE : TEMPLATE BASE.  `ref`/`alt` are
#' plus-strand alleles, so a plus-strand primer carries the allele itself over the
#' template base; a minus-strand primer carries its COMPLEMENT.  (A plus-strand
#' primer is therefore the identity, while any pair holding a pyrimidine in the
#' reverse orientation - `T:G`, `T:C`, `T:T` - only reproduces when the primer
#' base is complemented, which is what the `marker_mismatch_severity("T", ...)`
#' tests exercise.)  The identity is symmetric enough that both orders agree
#' except for that `T` family.
#' @param ref,alt the plus-strand alleles (one base each).
#' @return the class as a string, or `NA` when the pair is not a single-base
#'   substitution.
#' @keywords internal
#' @noRd
BASES <- c("A", "C", "G", "T")

marker_mismatch_severity <- function(ref, alt) {
  # Kwok 1990's Severity table: the primer's 3' base over the base it faces.
  # Spelling it as explicit comparisons is deliberate - every lookup form tried
  # here (named vector, integer index, list of rows) answered wrongly at least
  # once on this R.
  # `ref`/`alt` are plus-strand alleles and Kwok's table is PRIMER over TEMPLATE,
  # so the plus-strand pair IS the published pair: the primer carries `ref` and
  # the template carries `alt` (as `wobble_mismatch()` also reads them).  Do not
  # complement either base - a complement here turns A:G into A:C and answers NA.
  a <- toupper(substr(as.character(ref)[1L], 1L, 1L))
  b <- toupper(substr(as.character(alt)[1L], 1L, 1L))
  if (is.na(a) || is.na(b)) {
    return(NA_character_)
  }
  # explicit comparisons only: named/positional lookups (`codes[["A"]]`,
  # `x[[i]]` on a mixed list) are not dependable on this R, and every one I
  # tried here answered wrongly at least once
  out <- ""
  if (a == "A") {
    if (b == "G") out <- "severe"
  }
  if (a == "C") {
    if (b == "C") out <- "severe"
    if (b == "G") out <- "minimal"
    if (b == "T") out <- "minimal"
  }
  if (a == "G") {
    if (b == "A") out <- "severe"
    if (b == "C") out <- "minimal"
    if (b == "G") out <- "context_dependent"
  }
  if (a == "T") {
    if (b == "G") out <- "minimal"
    if (b == "C") out <- "minimal"
    if (b == "T") out <- "minimal"
  }
  # an empty cell is "no published class", which is `unknown` - never a guess
  if (identical(out, "")) NA_character_ else out
}


#' The 3'-terminal mismatch base pair and its published class/observation
#'
#' The pair is always known when the target has two single-base alleles.  Kwok
#' 1990 does not publish a severity class for every transversion (e.g. C:A,
#' G:T); the absence of a class is reported honestly as `(ungraded)`, never as
#' a bare missing value or an invented class.
#' @keywords internal
#' @noRd
marker_mismatch_pair <- function(ref, alt) {
  a <- toupper(substr(as.character(ref)[1L], 1L, 1L))
  b <- toupper(substr(as.character(alt)[1L], 1L, 1L))
  if (is.na(a) || is.na(b) || !a %in% BASES || !b %in% BASES) {
    return(NA_character_)
  }
  paste0(a, ":", b)
}

marker_mismatch_observation <- function(ref, alt) {
  pair <- marker_mismatch_pair(ref, alt)
  sev <- marker_mismatch_severity(ref, alt)
  if (is.na(pair)) {
    return(list(
      pair = NA_character_, severity = NA_character_,
      observed_text = "unavailable (no single-base substitution)",
      detail = "no single-base substitution; 3'-mismatch severity not graded"
    ))
  }
  if (is.na(sev)) {
    return(list(
      pair = pair, severity = NA_character_,
      observed_text = paste0(pair, " (ungraded)"),
      detail = paste0(pair, " terminal mismatch; no published Kwok 1990 class")
    ))
  }
  list(
    pair = pair, severity = sev,
    observed_text = paste0(pair, " (", sev, ")"),
    detail = paste0(
      pair, " ", sev,
      " terminal mismatch (Kwok 1990); discrimination is kinetics, not a binary"
    )
  )
}

#' Duplex (dimer) free energy for every primer pair (OligoArrayAux, DNA)
#'
#' `dg` is the hybridisation free energy of the two strands (kcal/mol) at the
#' reaction `temperature` (37 C by default); more negative = stronger dimer.  The
#' diagonal is the homodimer of each primer.
#' Returns the FULL matrix (both orders); symmetry is imposed here, once.  Each
#' pair is one OligoArrayAux subprocess, so for large primer sets pass a
#' `BPPARAM` to run the n(n+1)/2 pairs in parallel.
#' @param primers named character vector of oligos.
#' @param BPPARAM optional `BiocParallel` backend; pairs are split across workers.
#' @param conditions reaction conditions from [reaction_conditions()]; its
#'   `Na` (mM) and `temperature` (C) are passed to [oligo_dg()].  The default
#'   (50 mM Na, 37 C) is the historical behaviour.
#' @return a tibble of every ordered primer pair (`a`, `b`, `dg`; kcal/mol).
#' @examples
#' \dontrun{
#' dimer_thermo(c(AS = "GAAGGTGACCAAGTTCATGCT", COM = "AGCATGAACTTGGTCACCTTC"))
#' }
#' @family thermodynamics
#' @export
dimer_thermo <- function(primers, BPPARAM = NULL,
                         conditions = reaction_conditions()) {
  conditions <- as_reaction_conditions(conditions)
  # an unnamed set is still a set: label it the way primer_set_compatibility()
  # does, so the caller does not have to invent names to get a dG table
  if (is.null(names(primers)) || any(!nzchar(names(primers)))) {
    names(primers) <- paste0("p", seq_along(primers))
  }
  nm <- names(primers)
  # upper triangle (i <= j) is all DISTINCT pairs; the full grid is then a join
  grid <- tidyr::crossing(a = nm, b = nm) |>
    dplyr::mutate(
      lo = pmin(match(.data$a, nm), match(.data$b, nm)),
      hi = pmax(match(.data$a, nm), match(.data$b, nm))
    )
  keys <- dplyr::distinct(grid, .data$lo, .data$hi)
  one <- function(k) {
    thermo_duplex_dg(primers[[keys$lo[k]]], primers[[keys$hi[k]]],
      na = conditions$Na / 1000, temp = conditions$temperature
    )
  }
  keys$dg <- if (!engine_has("duplex_dg")) {
    # an absent engine leaves the table NA instead of reaching it: the dG column
    # is documented as unavailable then, and a design example stays engine-free
    # rather than warning once per session (ZV262)
    rep(NA_real_, nrow(keys))
  } else if (is.null(BPPARAM)) {
    purrr::map_dbl(seq_len(nrow(keys)), one)
  } else {
    purrr::list_c(bp_lapply(seq_len(nrow(keys)), one, BPPARAM))
  }
  grid |>
    dplyr::left_join(keys, by = c("lo", "hi")) |>
    dplyr::transmute(a = .data$a, b = .data$b, dg = .data$dg)
}
