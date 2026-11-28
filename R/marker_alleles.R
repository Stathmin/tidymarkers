# =============================================================================
#  marker_alleles.R  --  allele sets and multi-allelic KASP sites
# =============================================================================
#  A KASP assay is normally biallelic: one allele-specific primer per allele.
#  A site with more than one ALT allele is therefore not automatically
#  un-designable - it falls into one of a few well-defined classes (see
#  `marker_site_class()`).  The IUPAC consensus comes from
#  `Biostrings::IUPAC_CODE_MAP`, so no ambiguity table is reimplemented here.
# =============================================================================

#' IUPAC consensus code for a set of bases
#'
#' The single-letter IUPAC code whose members are exactly `bases`.  The lookup
#' is the inverse of `Biostrings::IUPAC_CODE_MAP` (`"AG" -> "R"`, `"CGT" -> "B"`,
#' ...), so the ambiguity alphabet is not redefined here.
#' @param bases character vector of single bases (only `A`, `C`, `G`, `T`).
#' @return a one-letter code, or `NA` when the set is empty or has no exact code
#'   (e.g. it contains `N`).
#' @keywords internal
#' @noRd
iupac_code <- function(bases) {
  bases <- sort(unique(as.character(bases)))
  bases <- bases[!is.na(bases) & nzchar(bases)]
  if (!length(bases) || !all(bases %in% c("A", "C", "G", "T"))) {
    return(NA_character_)
  }
  key <- paste(bases, collapse = "")
  hit <- names(Biostrings::IUPAC_CODE_MAP)[Biostrings::IUPAC_CODE_MAP == key]
  if (length(hit)) hit[[1L]] else NA_character_
}

#' Degenerate consensus of equal-length sequences
#'
#' Column-wise consensus, delegated to [`Biostrings::consensusString()`]: a
#' position that is constant keeps its base, a variable one becomes the IUPAC code
#' of the bases seen there.  Used to render the physical degenerate ALT primer of
#' a multi-allelic site (its 3'-terminal base is the IUPAC code over every ALT).
#' @param seqs character vector of equal-length sequences.
#' @return a single consensus string.
#' @keywords internal
#' @noRd
merge_iupac <- function(seqs) {
  seqs <- unique(as.character(seqs))
  seqs <- seqs[!is.na(seqs) & nzchar(seqs)]
  if (!length(seqs)) {
    return(NA_character_)
  }
  as.character(Biostrings::consensusString(Biostrings::DNAStringSet(seqs)))
}

#' Classify a site's allele set for KASP design
#'
#' Decides whether a variant site is designable despite its ALT roster, so a
#' multi-allelic site is not discarded just because a single ALT cannot be told
#' from the reference.  The classes are:
#' * `"biallelic"` -- a single SNP ALT (any base, including the complement: an
#'   A/T or C/G transversion mismatches the wrong template by a strong *same-base*
#'   pair, so it discriminates as well as any other SNP);
#' * `"degenerate"` -- two or more distinct SNP ALTs: one AS primer whose
#'   3'-terminal base is the IUPAC consensus `iupac_code()` of the ALT set
#'   matches all of them and mismatches REF (the degenerate-primer option);
#' * `"indel"` -- only non-SNP ALTs (handled by the indel-junction path);
#' * `"none"` -- no usable ALT.
#'
#' At a single site the ALTs differ only in the variant base, so a degenerate
#' code over them always excludes REF; the criterion therefore only bites when
#' the ALT set is not encodable or when an ALT is not a SNP.  The weak 3'
#' mismatch is the G:T / A:C *wobble* (see [wobble_mismatch()], the soft
#' `gate_wobble`) - a per-allele penalty, not a site class.
#' @param ref REF allele (a single base).  An allele is compared
#'   case-insensitively: `"a"` and `"A"` are one allele, not two.  A REF that is
#'   not one `A`/`C`/`G`/`T` base is not a SNP reference - a multi-base REF is a
#'   deletion, and an unset one names no site - so it is never reported as
#'   `"biallelic"` (ADR 0117).
#' @param alts character vector of ALT alleles at the site, compared
#'   case-insensitively.
#' @return a one-row tibble: `class`, `disc` (designable at all?), `code` (the
#'   IUPAC ALT code for `"degenerate"`, else `NA`), `n_alt`.
#' @examples
#' marker_site_class("A", "G") # biallelic (transition: a wobble on one side)
#' marker_site_class("A", "T") # biallelic (A/T is a strong same-base mismatch)
#' marker_site_class("T", c("G", "C")) # degenerate over S = C/G, T left out
#' @family design
#' @export
marker_site_class <- function(ref, alts) {
  # The REF allele is judged before the ALT roster is read (ADR 0117): the
  # variants path reports this class as the marker's `site$class`, so a
  # lowercase REF or a multi-base (deletion) REF must not come out "biallelic".
  # Alleles are compared case-insensitively, as `toupper()` on alleles does
  # throughout the package; the classification is a value, not an error, so a
  # non-SNP REF is routed to the indel bucket exactly like a non-SNP ALT.
  ref <- toupper(as.character(ref)[1L])
  ref_snp <- !is.na(ref) && nchar(ref) == 1L && grepl("^[ACGT]$", ref)
  alts <- toupper(as.character(alts))
  alts <- unique(alts[!is.na(alts) & nzchar(alts)])
  if (!is.na(ref)) {
    alts <- alts[alts != ref]
  }
  out <- function(class, disc, code = NA_character_) {
    tibble::tibble(class = class, disc = disc, code = code, n_alt = length(alts))
  }
  if (is.na(ref) || !nzchar(ref)) {
    # an unset REF names no site, so nothing can discriminate there
    return(out("none", FALSE))
  }
  if (!ref_snp) {
    # a multi-base REF is a deletion, and a single REF outside A/C/G/T is not a
    # SNP reference either; both are the junction path's business, never
    # "biallelic"
    cls <- if (length(alts)) "indel" else "none"
    return(out(cls, cls == "indel"))
  }
  snp <- unique(alts[nchar(alts) == 1L & grepl("^[ACGT]$", alts)])
  if (!length(snp)) {
    # an indel is designable by the junction path; only a ref-only site is not
    cls <- if (length(alts)) "indel" else "none"
    return(out(cls, cls == "indel"))
  }
  if (length(snp) > 1L) {
    code <- iupac_code(snp)
    return(out("degenerate", !is.na(code), code))
  }
  # a single SNP ALT is always 3'-base separable: an A/T or C/G (transversion)
  # mismatches the wrong template by a same-base pair, the strongest kind
  out("biallelic", TRUE)
}
