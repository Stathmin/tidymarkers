# =============================================================================
#  marker_risk.R  --  one experimenter-facing risk verdict over the checks
# =============================================================================
#  marker_design_checks() is a long flat table; an experimenter wants a single
#  call.  Not every failed check is equal: no allele discrimination, an
#  off-target product, a variant in the AS 3' window or a saturated footprint
#  mean the assay can fail, whereas a shorter homopolymer or a small Tm
#  drift is a nuisance.  So the verdict is tiered, not a mean of everything
#  (matching the grain of the selection policy, which also gates the grave and
#  ranks the minor).  The reasons are always returned - never a bare label.
# =============================================================================

# A failed check here means the assay can fail outright, not just underperform.
KASP_RISK_HIGH <- c(
  "discrimination", "in-silico PCR (REF 1 / ALT 0)", "off-target exact primer hits (n)",
  "AS 3' window variants (n)", "AS 3' window dropout",
  "AS footprint dropout", "COM footprint dropout",
  "target site class", "ALT alleles (n)"
)

#' A graded discrimination band from the observed efficiency margin
#'
#' Discrimination is the one number that is genuinely continuous (DECIPHER on-
#' minus off-target efficiency, in `-1, 1`), so it is graded rather than a bare
#' pass/fail: at or above `min_disc` it is `low`, within `discrimination_margin`
#' below it `medium`, further below `high`.  The bands are anchored to the design's
#' own `min_disc` and its margin - not a hand-fitted probability, which would need
#' calibration data the package does not have.
#' @keywords internal
#' @noRd
discrimination_band <- function(disc, limits = KASP_LIMITS) {
  dplyr::case_when(
    is.na(disc) ~ NA_character_,
    disc >= limits$discrimination ~ "low",
    disc >= limits$discrimination - (limits$discrimination_margin %||% 0.1) ~ "medium",
    TRUE ~ "high"
  )
}

#' An experimenter-facing risk verdict for an assay
#'
#' Collapses [marker_design_checks()] into one `low` / `medium` / `high` verdict
#' with the reasons.  A failure of a *grave* check (an off-target product, a
#' variant in the AS 3' window, a saturated footprint, an unusable site) is
#' `high`; any other failure (composition, structure, a milder footprint or PCR
#' deviation) is `medium`; all passing is `low`.  A check that was *not
#' evaluated* is neither: it is reported in `unknown` and, when nothing failed,
#' makes the verdict `unknown` rather than `low`.  *Discrimination* is treated as a
#' continuous margin, not a bare pass/fail: `disc_risk` grades it against
#' `min_disc` and its margin, so a near-miss reads as `medium`.  This is a roll-up
#' for a decision, not a calibrated probability of genotyping success.
#' @param assay result of [assemble_kasp_assay()] (or a `marker_doomed` object,
#'   whose partial `evaluation` is used when present).
#' @param limits thresholds (see [marker_design_checks()]).
#' @return a one-row tibble: `risk` (character, `low` / `medium` / `high`, or
#'   `unknown` when no check failed but some were not evaluated),
#'   `discrimination` (the observed margin), `disc_risk` (the graded band of that
#'   margin), `n_failed` and `failed` (list-column of the failed criteria), and
#'   `n_unknown` and `unknown` (list-column of the criteria with no outcome).
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' assay <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "hrm"),
#'   progress = FALSE
#' )$report$marker[[1]]
#' marker_risk(assay)
#' @family checks
#' @export
marker_risk <- function(assay, limits = KASP_LIMITS) {
  check_assay_record(assay)
  if (!is.null(assay$limits)) limits <- assay$limits
  ev <- assay$evaluation
  if (is.null(ev) || !nrow(ev)) {
    ev <- tryCatch(suppressWarnings(marker_design_checks(assay, limits)), error = function(e) NULL)
  }
  if (is.null(ev) || !nrow(ev)) {
    return(tibble::tibble(
      risk = NA_character_,
      discrimination = NA_real_,
      disc_risk = NA_character_,
      n_failed = NA_integer_, failed = list(character(0)),
      n_unknown = NA_integer_, unknown = list(character(0))
    ))
  }
  status <- evaluation_row_status(ev)
  failed <- ev$criterion[status == "fail"]
  unknown <- ev$criterion[status == "unknown"]
  # discrimination is graded from its observed margin, not a bare pass/fail; the
  # other failures stay binary (grave -> high, any -> medium)
  disc <- if ("observed" %in% names(ev)) ev$observed[match("discrimination", ev$criterion)] else NA_real_
  disc_risk <- discrimination_band(disc, limits)
  other_fail <- failed[failed != "discrimination"]
  disc_bad <- identical(disc_risk, "high") || ("discrimination" %in% failed && is.na(disc_risk))
  risk <- if (any(other_fail %in% KASP_RISK_HIGH) || disc_bad) {
    "high"
  } else if (length(other_fail) || identical(disc_risk, "medium")) {
    "medium"
  } else if (length(unknown)) {
    "unknown"
  } else {
    "low"
  }
  tibble::tibble(
    risk = risk,
    discrimination = disc,
    disc_risk = disc_risk,
    n_failed = length(failed), failed = list(failed),
    n_unknown = length(unknown), unknown = list(unknown)
  )
}
