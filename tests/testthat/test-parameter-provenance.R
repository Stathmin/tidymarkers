# =============================================================================
#  Parameter provenance  --  every threshold has a source and a value
# =============================================================================
#  `inst/extdata/parameter_sources.csv` archives the value of every parameter
#  the package takes from a paper: a threshold, a position, a composition rule.
#  Each test compares the live constant (or the rule's own output) with the
#  archived value, so editing the code without the source row - or the row
#  without the code - fails here.  A mechanism the paper states but does not
#  measure stays `calibrated = FALSE`.

param_row <- function(id) {
  p <- readr::read_csv(tm_extdata("parameter_sources.csv"),
    show_col_types = FALSE,
    na = c("", "NA")
  )
  row <- p[p$parameter == id, , drop = FALSE]
  stopifnot(nrow(row) == 1L)
  row
}

param <- function(id) param_row(id)$value[[1L]]

param_limit <- function(id, spec) {
  expect_identical(spec$limit[[match(id, spec$id)]], param(id), info = id)
}

test_that("provenance: the Kwok severity classes are the published four", {
  expect_identical(marker_mismatch_severity("A", "G"), param("KWOK_SEVERITY_AG"))
  expect_identical(marker_mismatch_severity("C", "C"), param("KWOK_SEVERITY_CC"))
  expect_identical(marker_mismatch_severity("T", "T"), param("KWOK_SEVERITY_TT"))
  expect_identical(marker_mismatch_severity("G", "G"), param("KWOK_SEVERITY_GG"))
  classes <- unique(c(
    marker_mismatch_severity("A", "G"),
    marker_mismatch_severity("C", "C"),
    marker_mismatch_severity("T", "T"),
    marker_mismatch_severity("G", "G")
  ))
  expect_equal(length(classes), as.integer(param("MISMATCH_SEVERITY_ENUMERATED")))
})

test_that("provenance: the stabilising mismatch positions are the measured ones", {
  expect_equal(ARMS_EXTRA_MISMATCH_POSITION, as.integer(param("ARMS_EXTRA_MISMATCH_POSITION")))
  expect_equal(ARMS_EXTRA_MISMATCH_FALLBACK, as.integer(param("ARMS_EXTRA_MISMATCH_FALLBACK")))
  expect_identical(arms_stab_policy(3L), "default")
  expect_identical(arms_stab_policy(2L), "fallback")
})

test_that("provenance: the thermo and Tm coordinates match their archived values", {
  expect_equal(TAQMAN_MISMATCH_DG, as.numeric(param("TAQMAN_MISMATCH_DG")))
  expect_identical(TM_SALT_METHOD, param("TM_SALT_METHOD"))
  expect_equal(PCR_COND$Mg, as.numeric(param("PCR_COND_MG")))
  expect_equal(taqman_mgb_tm_offset(), as.numeric(param("TAQMAN_MGB_TM_OFFSET")))
})

test_that("provenance: the HRM thresholds are the measured class values", {
  expect_equal(HRM_DTM_RESOLVABLE, as.numeric(param("HRM_DTM_RESOLVABLE")))
  expect_equal(
    unname(HRM_BIMORPHISM_DTM[["C/G"]][["min"]]),
    as.numeric(param("HRM_BIMORPHISM_CG_MIN"))
  )
})

test_that("provenance: the LAMP and RPA anchor windows are the published ones", {
  expect_equal(LAMP_3P_BASES, as.integer(param("LAMP_3P_BASES")))
  expect_equal(RPA_ANCHOR_NT, as.integer(param("RPA_ANCHOR_NT")))
  expect_equal(RPA_3P_WINDOW, as.integer(param("RPA_3P_WINDOW")))
})

test_that("provenance: the primer alphabet is pure ACGT", {
  expect_equal(length(BASES), as.integer(param("BASES")))
  s <- readr::read_csv(tm_extdata("soybean_est_caps_markers.csv"),
    show_col_types = FALSE,
    na = c("", "NA")
  )
  bases <- unlist(strsplit(c(s$forward, s$reverse), ""))
  expect_true(all(bases %in% BASES))
})

test_that("provenance: the snapshot and KASP bars match the archived values", {
  expect_equal(min(SNAPSHOT_EXT_TM), as.numeric(param("SNAPSHOT_EXT_TM_MIN")))
  expect_equal(max(SNAPSHOT_EXT_TM), as.numeric(param_row("SNAPSHOT_EXT_TM_MIN")$value_hi[[1L]]))
  expect_equal(KASP_LIMITS$homodimer_dg, as.numeric(param("KASP_LIMITS_HOMODIMER_DG")))
  expect_equal(KASP_LIMITS$discrimination, as.numeric(param("KASP_LIMITS_DISCRIMINATION")))
})

test_that("provenance: the criterion offsets render what the registry enforces", {
  spec <- criterion_spec()
  param_limit("dpcr:gate:gate_dpcr_primer_tm", spec)
  param_limit("ssr:gate:gate_ssr_amplicon", spec)
  param_limit("duplex:gate:gate_duplex_selfcomp", spec)
})
