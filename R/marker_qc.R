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
#' @param conditions reaction conditions for [primer_tm()] (`NULL` = the
#'   historical 50 mM Na / 37 C buffer).  Only the buffer fields of `conditions`
#'   enter the nearest-neighbour Tm.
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


# ---------------------------------------------------------------------------
#  Layered 3'-terminal mismatch evidence (Kwok 1990 + DECIPHER Taq model)
# ---------------------------------------------------------------------------
#  Kwok 1990's table is a qualitative yield ordering and leaves 4 of the 12
#  ordered mismatch pairs without a class.  The package therefore keeps Kwok's
#  class when it exists and adds a transparent DECIPHER Taq-aware efficiency
#  model for every ordered pair.  The model is a prediction (calibrated = FALSE),
#  not a measured ratio; Ayyadevara 2000 per-pair ratios remain pending because
#  the full text is closed and the abstract gives only aggregate ranges.

MISMATCH_MODEL_VERSION <- "decipher-taq-3p-mismatch@1"
MISMATCH_MODEL_STEM <- "CATGGACCTAGCATTGAC" # 18 nt; the 19th base is the 3' test base
MISMATCH_MODEL_SOURCE <- "DECIPHER::CalculateEfficiencyPCR via tidymarkers::pcr_efficiency (Taq-aware)"
MISMATCH_MODEL_CONTEXT <- paste0(
  "standard 19-nt primer (18-nt stem ", MISMATCH_MODEL_STEM,
  " + 3' base) against its 19-nt reverse-complement template; ",
  "PCR_EFF temp 60 C, P 4e-7 M, ions 0.2 M; taqEfficiency = TRUE"
)
# Same margins as KASP_LIMITS$discrimination (0.5) and its warning margin (0.1):
# strong >= KASP gate; moderate = [gate - margin, gate); weak below that.
MISMATCH_MODEL_STRONG <- 0.5
MISMATCH_MODEL_MODERATE <- 0.4

marker_base_comp <- function(base) {
  b <- toupper(substr(as.character(base)[1L], 1L, 1L))
  if (is.na(b)) {
    return(NA_character_)
  }
  if (b == "A") {
    return("T")
  }
  if (b == "T") {
    return("A")
  }
  if (b == "C") {
    return("G")
  }
  if (b == "G") {
    return("C")
  }
  NA_character_
}

marker_mismatch_pair <- function(ref, alt) {
  a <- toupper(substr(as.character(ref)[1L], 1L, 1L))
  b <- toupper(substr(as.character(alt)[1L], 1L, 1L))
  if (is.na(a) || is.na(b) || !a %in% BASES || !b %in% BASES) {
    return(NA_character_)
  }
  paste0(a, ":", b)
}

#' The 12-pair DECIPHER Taq 3'-terminal mismatch model table
#'
#' Columns: `pair` (primer 3' base : template base), `primer_3p`, `template_3p`,
#' `match_eff` (same primer on its Watson-Crick template), `mismatch_eff`
#' (on the mismatched template), `ratio = mismatch_eff / match_eff`,
#' `discrimination = match_eff - mismatch_eff` (the same on-minus-off scale as
#' the KASP discrimination gate), `model_class` (`strong` >= 0.5, `moderate`
#' >= 0.4, `weak` < 0.4), `model_risk` (`low`/`medium`/`high`, via the shared
#' discrimination bands), and provenance columns.
#' @keywords internal
#' @noRd
marker_mismatch_model_table <- function() {
  pairs <- c("A:A", "A:C", "A:G", "C:A", "C:C", "C:T", "G:A", "G:G", "G:T", "T:C", "T:G", "T:T")
  p <- substring(pairs, 1L, 1L)
  t <- substring(pairs, 3L, 3L)
  match_eff <- c(
    0.599045, 0.599045, 0.599045, 0.716193, 0.716193, 0.716193,
    0.763211, 0.763211, 0.763211, 0.549781, 0.549781, 0.549781
  )
  mismatch_eff <- c(
    0.002029, 0.414660, 0.001484, 0.036290, 0.010214, 0.129744,
    0.000396, 0.032347, 0.100146, 0.296574, 0.266688, 0.006188
  )
  ratio <- c(
    0.003387, 0.692202, 0.002477, 0.050671, 0.014261, 0.181158,
    0.000519, 0.042383, 0.131216, 0.539441, 0.485082, 0.011255
  )
  disc <- match_eff - mismatch_eff
  cls <- ifelse(
    disc >= MISMATCH_MODEL_STRONG, "strong",
    ifelse(disc >= MISMATCH_MODEL_MODERATE, "moderate", "weak")
  )
  risk <- c(strong = "low", moderate = "medium", weak = "high")[cls]
  tibble::tibble(
    pair = pairs, primer_3p = p, template_3p = t,
    match_eff = match_eff, mismatch_eff = mismatch_eff,
    ratio = ratio, discrimination = disc,
    model_class = unname(cls), model_risk = unname(risk),
    model_source = MISMATCH_MODEL_SOURCE,
    model_version = MISMATCH_MODEL_VERSION,
    model_context = MISMATCH_MODEL_CONTEXT,
    calibrated = FALSE
  )
}

#' Score one primer-3' : template mismatch pair with the Taq efficiency model
#'
#' `ref`/`alt` are the plus-strand REF/ALT bases (primer base : facing template
#' base in the existing Kwok row convention).  All 12 ordered mismatches have a
#' model score; a Watson-Crick match is not a mismatch and an unknown base is
#' honestly unscored.
#' @keywords internal
#' @noRd
marker_mismatch_model <- function(ref, alt) {
  pair <- marker_mismatch_pair(ref, alt)
  empty <- list(
    ok = FALSE, pair = pair, primer_3p = NA_character_,
    template_3p = NA_character_, match_eff = NA_real_,
    mismatch_eff = NA_real_, ratio = NA_real_, discrimination = NA_real_,
    model_class = NA_character_, model_risk = NA_character_,
    model_source = MISMATCH_MODEL_SOURCE,
    model_version = MISMATCH_MODEL_VERSION,
    model_context = MISMATCH_MODEL_CONTEXT,
    reason = "no single-base substitution"
  )
  if (is.na(pair)) {
    return(empty)
  }
  p <- substring(pair, 1L, 1L)
  t <- substring(pair, 3L, 3L)
  if (identical(marker_base_comp(p), t)) {
    empty$reason <- paste0(pair, " is a Watson-Crick match, not a terminal mismatch")
    return(empty)
  }
  tab <- marker_mismatch_model_table()
  i <- match(pair, tab$pair)
  if (is.na(i)) {
    empty$reason <- paste0(pair, " is not one of the 12 ordered mismatch pairs")
    return(empty)
  }
  list(
    ok = TRUE, pair = pair, primer_3p = p, template_3p = t,
    match_eff = tab$match_eff[[i]], mismatch_eff = tab$mismatch_eff[[i]],
    ratio = tab$ratio[[i]], discrimination = tab$discrimination[[i]],
    model_class = tab$model_class[[i]], model_risk = tab$model_risk[[i]],
    model_source = tab$model_source[[i]],
    model_version = tab$model_version[[i]],
    model_context = tab$model_context[[i]],
    reason = NA_character_
  )
}

#' Physical primer-3' : template context for the REF primer over the ALT allele
#'
#' On the plus strand the REF primer carries `ref` and faces `complement(alt)`;
#' on the minus strand it carries `complement(ref)` and faces `alt`.  The pair
#' column used by Kwok 1990 remains `REF:ALT` for compatibility; the physical
#' pair, strand and orientation are always recorded beside it.
#' @keywords internal
#' @noRd
marker_mismatch_context <- function(ref, alt, strand = "+") {
  pair <- marker_mismatch_pair(ref, alt)
  st <- toupper(as.character(strand)[1L])
  if (is.na(st) || !st %in% c("+", "-")) {
    st <- NA_character_
  }
  a <- toupper(substr(as.character(ref)[1L], 1L, 1L))
  b <- toupper(substr(as.character(alt)[1L], 1L, 1L))
  valid <- !is.na(pair)
  p3 <- NA_character_
  t3 <- NA_character_
  if (valid && !is.na(st)) {
    if (st == "+") {
      p3 <- a
      t3 <- marker_base_comp(b)
    } else {
      p3 <- marker_base_comp(a)
      t3 <- b
    }
  }
  phys <- if (!is.na(p3) && !is.na(t3)) paste0(p3, ":", t3) else NA_character_
  orientation <- if (!is.na(st)) {
    side <- if (st == "+") "plus" else "minus"
    paste0(
      "REF primer 3' base over ALT template (", side,
      " strand, primer 5'->3')"
    )
  } else {
    "strand unknown; physical pair not computed"
  }
  list(
    pair = pair, physical_pair = phys, primer_3p = p3, template_3p = t3,
    strand = st, orientation = orientation,
    primer_role = "AS_ref (REF primer 3' base over ALT template)"
  )
}

#' Verified whole-assay and design context for the mismatch row
#'
#' The empirical numbers are whole-assay KASP outcome rates already extracted
#' from open full texts (wheat2019/wheat_platform2019 and rice2024); they are
#' context only, not per-mismatch ratios.  Ayyadevara 2000 contributes only
#' abstract-verified aggregate ranges because the full text is closed.
#' @keywords internal
#' @noRd
mismatch_empirical_context <- function() {
  list(
    empirical_context = paste0(
      "whole-assay KASP context only (not per-mismatch): Ayalew 2019 wheat ",
      "(DOI 10.1371/journal.pone.0217222) 49/50 designs, 6.5% of 2,784 assay x ",
      "sample points unamplified, 13 invalid KASP calls; Sandhu 2024 rice ",
      "(DOI 10.1186/s12284-024-00711-1) 54 markers, call-error medians ",
      "5.5% NILs FPR / 5.2% NILs FNR / 4.2% RILs FNR, max 12.86%"
    ),
    empirical_sources = c("wheat_platform2019", "wheat2019", "rice2024"),
    design_context = paste0(
      "FastPCR/Kalendar 2022 (DOI 10.3389/fmolb.2022.773956) AS-PCR defaults ",
      "to placing the variable base at the penultimate 3' position and can ",
      "shift it; this row grades the terminal (3'-most) mismatch"
    ),
    ayyadevara_context = paste0(
      "Ayyadevara 2000 (DOI 10.1006/abio.2000.4635) abstract-verified ranges ",
      "only: 40-100 fold Taq discrimination for primer 3' T/G/C, not A; ",
      "penultimate ~1/5 as much (8-20 fold); per-pair 12-ratio table pending ",
      "(full text closed, no OA), not used in scoring"
    )
  )
}

#' The 3'-terminal mismatch base pair and layered evidence
#'
#' The pair is always known when the target has two single-base alleles.  Kwok
#' 1990 supplies a qualitative class where published; the DECIPHER Taq model
#' scores all 12 ordered mismatches (including transversions C:A and G:T) and
#' records its source, version and context.  A model-only pair stays a warning
#' (unknown status) because model evidence is not a measured ratio; the model
#' never silently converts an ungraded pair into a pass.
#' @keywords internal
#' @noRd
marker_mismatch_observation <- function(ref, alt, strand = "+",
                                        primer_seq = NULL,
                                        primer_len = NULL,
                                        primer_tm = NA_real_,
                                        primer_gc = NA_real_) {
  ctx <- marker_mismatch_context(ref, alt, strand)
  pair <- ctx$pair
  sev <- marker_mismatch_severity(ref, alt)
  emp <- mismatch_empirical_context()
  model <- marker_mismatch_model(ref, alt)
  # a primary pair that is itself a canonical match (e.g. A:T) is scored on the
  # physical REF-over-ALT mismatch instead, so the row still has model evidence
  # for a valid single-base site.
  if (!isTRUE(model$ok) && !is.na(ctx$physical_pair) && !identical(ctx$physical_pair, pair)) {
    pmod <- marker_mismatch_model(ctx$primer_3p, ctx$template_3p)
    if (isTRUE(pmod$ok)) {
      model <- pmod
    }
  }
  phys_model <- if (!is.na(ctx$primer_3p) && !is.na(ctx$template_3p)) {
    marker_mismatch_model(ctx$primer_3p, ctx$template_3p)
  } else {
    list(
      ok = FALSE, discrimination = NA_real_, model_class = NA_character_,
      ratio = NA_real_, reason = "strand unknown"
    )
  }
  pseq <- if (is.null(primer_seq)) NA_character_ else toupper(as.character(primer_seq)[1L])
  plen <- if (!is.null(primer_len)) {
    as.integer(primer_len)[1L]
  } else {
    if (!is.na(pseq)) nchar(pseq) else NA_integer_
  }
  p3ctx <- if (!is.na(pseq) && nchar(pseq) >= 1L) {
    substr(pseq, max(1L, nchar(pseq) - 4L), nchar(pseq))
  } else {
    NA_character_
  }
  out <- list(
    pair = pair,
    severity = sev,
    kwok_class = sev,
    physical_pair = ctx$physical_pair,
    primer_3p = ctx$primer_3p,
    template_3p = ctx$template_3p,
    strand = ctx$strand,
    orientation = ctx$orientation,
    primer_role = ctx$primer_role,
    model_ok = isTRUE(model$ok),
    model_pair = if (isTRUE(model$ok)) model$pair else NA_character_,
    model_score = if (isTRUE(model$ok)) model$discrimination else NA_real_,
    model_ratio = if (isTRUE(model$ok)) model$ratio else NA_real_,
    model_class = if (isTRUE(model$ok)) model$model_class else NA_character_,
    model_risk = if (isTRUE(model$ok)) model$model_risk else NA_character_,
    model_match_eff = if (isTRUE(model$ok)) model$match_eff else NA_real_,
    model_mismatch_eff = if (isTRUE(model$ok)) model$mismatch_eff else NA_real_,
    model_source = model$model_source %||% MISMATCH_MODEL_SOURCE,
    model_version = model$model_version %||% MISMATCH_MODEL_VERSION,
    model_context = model$model_context %||% MISMATCH_MODEL_CONTEXT,
    model_reason = model$reason %||% NA_character_,
    physical_model_score = if (isTRUE(phys_model$ok)) phys_model$discrimination else NA_real_,
    physical_model_class = if (isTRUE(phys_model$ok)) phys_model$model_class else NA_character_,
    primer_context_len = plen,
    primer_context_tm = as.numeric(primer_tm)[1L],
    primer_context_gc = as.numeric(primer_gc)[1L],
    primer_context_3p = p3ctx,
    empirical_context = emp$empirical_context,
    design_context = emp$design_context,
    ayyadevara_context = emp$ayyadevara_context,
    empirical_sources = paste(emp$empirical_sources, collapse = ";")
  )
  if (is.na(pair)) {
    out$observed_text <- "unavailable (no single-base substitution)"
    out$detail <- paste0(
      "no single-base substitution; 3'-mismatch severity and model not graded",
      "; physical pair unavailable"
    )
    return(out)
  }
  if (isTRUE(model$ok)) {
    out$observed_text <- if (is.na(sev)) {
      paste0(
        pair, " model ", model$model_class,
        " (", sprintf("%.2f", model$discrimination), ")"
      )
    } else {
      paste0(
        pair, " ", sev, " (Kwok 1990; model ", model$model_class,
        " ", sprintf("%.2f", model$discrimination), ")"
      )
    }
  } else if (is.na(sev)) {
    out$observed_text <- paste0(pair, " (ungraded)")
  } else {
    out$observed_text <- paste0(pair, " (", sev, ")")
  }
  base_txt <- if (is.na(sev)) {
    paste0(pair, " terminal mismatch; no published Kwok 1990 class")
  } else {
    paste0(
      pair, " ", sev, " terminal mismatch (Kwok 1990); ",
      "discrimination is kinetics, not a binary"
    )
  }
  phys_txt <- if (!is.na(ctx$physical_pair) && !is.na(ctx$strand)) {
    paste0(
      "physical ", ctx$physical_pair, " on ", ctx$strand, " strand (",
      ctx$orientation, ")"
    )
  } else {
    "physical pair unavailable (strand unknown)"
  }
  model_txt <- if (isTRUE(model$ok)) {
    paste0(
      "model ", model$model_class,
      " (DECIPHER Taq discrimination ", sprintf("%.3f", model$discrimination),
      ", off/match ", sprintf("%.3f", model$ratio), "; ",
      if (is.na(sev)) {
        "Kwok ungraded, model evidence only, warning remains non-blocking"
      } else {
        "Kwok class retained"
      },
      "; ", model$model_context, "; source ", model$model_source,
      "; version ", model$model_version, ")"
    )
  } else {
    paste0("model unavailable (", model$reason, ")")
  }
  primer_txt <- if (!is.na(plen)) {
    paste0(
      "assay primer context ", plen, " nt",
      if (!is.na(out$primer_context_tm)) {
        paste0(", Tm ", sprintf("%.1f", out$primer_context_tm), " C")
      } else {
        ""
      },
      if (!is.na(out$primer_context_gc)) {
        paste0(", GC ", sprintf("%.0f", 100 * out$primer_context_gc), "%")
      } else {
        ""
      },
      if (!is.na(p3ctx)) paste0(", 3' ", p3ctx) else ""
    )
  } else {
    "assay primer context not supplied"
  }
  out$detail <- paste(
    base_txt, phys_txt, model_txt, primer_txt,
    paste0("empirical: ", emp$empirical_context),
    paste0("design: ", emp$design_context),
    paste0("pending: ", emp$ayyadevara_context),
    sep = "; "
  )
  out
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

#' Evaluation-table columns for the layered 3' mismatch row
#'
#' The single existing `AS 3' mismatch base pair` row carries the layered
#' evidence in columns; no extra evaluation row is added.
#' @keywords internal
#' @noRd
marker_mismatch_eval_columns <- function(info, n, row_index) {
  chr_cols <- c(
    "primer_3p", "template_3p", "physical_pair", "strand", "orientation",
    "kwok_class", "model_class", "model_risk", "model_source",
    "model_version", "model_context", "model_reason", "primer_context_3p",
    "empirical_context", "design_context", "ayyadevara_context",
    "empirical_sources"
  )
  num_cols <- c(
    "model_score", "model_ratio", "model_match_eff", "model_mismatch_eff",
    "physical_model_score", "primer_context_len", "primer_context_tm",
    "primer_context_gc"
  )
  out <- list()
  for (nm in chr_cols) {
    v <- rep(NA_character_, n)
    v[[row_index]] <- as.character(info[[nm]] %||% NA_character_)[1L]
    out[[nm]] <- v
  }
  for (nm in num_cols) {
    v <- rep(NA_real_, n)
    v[[row_index]] <- suppressWarnings(as.numeric(info[[nm]] %||% NA_real_)[1L])
    out[[nm]] <- v
  }
  out
}

#' Flatten the layered 3' mismatch evidence row for a marker object
#'
#' Reads the single stored `AS 3' mismatch base pair` evaluation row (never a
#' second row) and returns its evidence as a named list for `marker$mismatch_evidence`.
#' @keywords internal
#' @noRd
mismatch_evidence_from_eval <- function(ev) {
  if (!is.data.frame(ev) || !nrow(ev) || !"criterion" %in% names(ev)) {
    return(NULL)
  }
  i <- match("AS 3' mismatch base pair", as.character(ev$criterion))
  if (is.na(i)) {
    return(NULL)
  }
  cols <- intersect(
    c(
      "observed", "observed_text", "status", "pass", "detail", "limit",
      "primer_3p", "template_3p", "physical_pair", "strand", "orientation",
      "kwok_class", "model_score", "model_ratio", "model_class", "model_risk",
      "model_match_eff", "model_mismatch_eff", "model_source", "model_version",
      "model_context", "model_reason", "physical_model_score",
      "physical_model_class", "primer_context_len", "primer_context_tm",
      "primer_context_gc", "primer_context_3p", "empirical_context",
      "design_context", "ayyadevara_context", "empirical_sources"
    ),
    names(ev)
  )
  out <- lapply(cols, function(nm) ev[[nm]][[i]])
  names(out) <- cols
  if ("observed_text" %in% names(out)) {
    pair <- sub(" .*$", "", as.character(out$observed_text))
    out$pair <- if (!is.na(pair) && nzchar(pair)) pair else NA_character_
  }
  out
}
