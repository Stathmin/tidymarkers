# =============================================================================
#  marker_adverse.R  --  shared readout signal and adverse-effect layer
# =============================================================================
#  Every family exposes one readout signal and one adverse comparison; caps is
#  the first implementation (its digest fragment vector).  The evaluator reads
#  an amplicon observation and compares it with a diagnostic observation.
# =============================================================================

#' The readout observation of one amplicon
#'
#' CAPS: the sorted digest fragment vector of `amplicon` under the design's
#' enzyme (the same [caps_fragments()] the matrix and suite read). Other
#' families have no signal implementation yet and answer `NA`.
#' @param amplicon the amplicon sequence.
#' @param design the marker/design carrying `enzyme` and `site`.
#' @return a numeric vector (sorted fragments), or `NA_real_`.
#' @keywords internal
#' @noRd
readout_signal <- function(amplicon, design) {
  has_amp <- !is.null(amplicon) && length(amplicon) > 0L &&
    !is.na(amplicon[[1L]]) && nzchar(as.character(amplicon[[1L]]))
  if (!has_amp) {
    return(NA_real_)
  }
  has_design <- !is.null(design$enzyme) && !is.null(design$site) &&
    !is.null(design$site$motif) && !is.null(design$site$cut)
  if (!has_design) {
    return(NA_real_)
  }
  en <- tibble::tibble(
    enzyme = as.character(design$enzyme[[1L]]),
    site = as.character(design$site$motif[[1L]]),
    cut = as.integer(design$site$cut[[1L]])
  )
  fr <- tryCatch(
    caps_fragments(as.character(amplicon[[1L]]), en)$fragments[[1L]],
    error = function(e) NULL
  )
  if (is.null(fr) || !length(fr)) {
    return(NA_real_)
  }
  sort(as.numeric(fr))
}

#' Compare an adverse observation with a diagnostic observation
#' @param adverse_observation the adverse amplicon's observation vector.
#' @param diagnostic_observation the diagnostic (REF/ALT) observation vector.
#' @return `"no_product"`, `"collision"`, `"distinct"` or `"unknown"`.
#' @keywords internal
#' @noRd
adverse_effect <- function(adverse_observation, diagnostic_observation) {
  has_diag <- !is.null(diagnostic_observation) &&
    length(diagnostic_observation) > 0L && !all(is.na(diagnostic_observation))
  if (!has_diag) {
    return("unknown")
  }
  has_adv <- !is.null(adverse_observation) &&
    length(adverse_observation) > 0L && !all(is.na(adverse_observation))
  if (!has_adv) {
    return("no_product")
  }
  if (identical(
    as.numeric(adverse_observation), as.numeric(diagnostic_observation)
  )) {
    "collision"
  } else {
    "distinct"
  }
}
