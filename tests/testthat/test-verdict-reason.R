# A verdict that is not a pass names its reason, and a build warning is never
# mistaken for a failed check (T-VERDICT-REASON).  `reason_kind` is the closed
# vocabulary a report switches on; `reason` is the sentence it prints.

# Every invariant from the roadmap section, checked on one report.  A trap row
# is checked by its note: the row does not carry the hit table, so the sentence
# is the evidence the machine can read.
expect_verdict_invariants <- function(res) {
  expect_s3_class(res, "marker_batch")
  expect_true(all(
    c("verdict", "n_fail", "n_unknown", "reason", "reason_kind") %in% names(res)
  ))
  vocab <- c("checks", "unevaluated", "build_warning", "trap", "offtarget", "trap_empty")
  for (i in seq_len(nrow(res))) {
    verdict <- res$verdict[[i]]
    n_fail <- res$n_fail[[i]]
    n_unknown <- res$n_unknown[[i]]
    kind <- res$reason_kind[[i]]
    reason <- res$reason[[i]]
    expect_false(is.na(verdict))
    expect_false(is.na(n_fail))
    expect_false(is.na(n_unknown))
    if (verdict != "pass") {
      expect_false(is.na(reason))
      expect_true(nzchar(reason))
    } else {
      # a pass has nothing to explain; a stale reason here would be a lie
      expect_true(is.na(reason))
      expect_true(is.na(kind))
    }
    if (!is.na(kind)) {
      expect_true(kind %in% vocab)
    }
    if (kind %in% c("checks", "offtarget")) {
      expect_gt(n_fail, 0L)
    }
    if (identical(kind, "build_warning")) {
      expect_equal(n_fail, 0L)
    }
    if (identical(kind, "unevaluated")) {
      expect_gt(n_unknown, 0L)
    }
    if (identical(kind, "trap")) {
      expect_match(reason, "homolog trap", fixed = TRUE)
    }
  }
  invisible(res)
}

test_that("a failed check is a check reason with n_fail > 0", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  res <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  expect_equal(res$verdict, "warn")
  expect_equal(res$reason_kind, "checks")
  expect_gt(res$n_fail, 0L)
  expect_match(res$reason, "failed check:", fixed = TRUE)
  expect_verdict_invariants(res)
})

test_that("a build warning is a build_warning, not a failed check", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  # Force every acceptance check to pass and raise an assembly warning, so the
  # warning is the only thing that can move the verdict.  A real fixture that
  # warns only because an external engine failed is not deterministic across
  # machines, and the point here is the classification, not the engine.
  real_checks <- marker_design_checks
  local_mocked_bindings(
    marker_design_checks = function(a) {
      chk <- real_checks(a)
      chk$pass <- TRUE
      chk$status <- "pass"
      warn_msg("in-silico PCR failed: mocked for the test")
      chk
    },
    .package = "tidymarkers"
  )
  res <- design_kasp_markers(fx$genome, fx$snp, flank = 150L)
  expect_equal(res$verdict, "warn")
  expect_equal(res$n_fail, 0L)
  expect_equal(res$n_unknown, 0L)
  expect_equal(res$reason_kind, "build_warning")
  expect_match(res$reason, "in-silico PCR failed", fixed = TRUE)
  # the human note still carries the warning too
  expect_match(res$note, "in-silico PCR failed", fixed = TRUE)
  expect_verdict_invariants(res)
})

test_that("a trap hit is a trap reason", {
  skip_if_no_oligoarrayaux()
  # seed 6 passes every acceptance check, so the trap is the only cause
  fx <- snp_fixture(600L, 6L)
  base <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  skip_if(base$verdict[[1L]] == "error", "the fixture did not design")
  assay <- attr(base, "markers")[[1L]]
  primer <- assay$assay$com[[1L]]
  hit_base <- substr(primer, 10L, 10L)
  substr(primer, 10L, 10L) <- setdiff(c("A", "C", "G", "T"), hit_base)[[1L]]
  traps <- data.frame(
    homolog_id = "H1", chrom = "ChrX", start = 100L,
    sequence = paste0("GGGGGGGGGG", primer, "CCCCCCCCCC")
  )
  expect_gt(nrow(tidymarkers:::homolog_trap_hits(assay, traps, 1L)), 0L)
  res <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L, traps = traps, trap_policy = "reject", trap_max_mismatch = 1L
  ))
  expect_equal(res$verdict, "fail")
  expect_equal(res$reason_kind, "trap")
  expect_match(res$reason, "homolog trap", fixed = TRUE)
  expect_gt(res$n_fail, 0L)
  expect_verdict_invariants(res)
  # `"report"` only records the hit: a passing row stays a pass with no reason
  reported <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L, traps = traps, trap_policy = "report", trap_max_mismatch = 1L
  ))
  expect_equal(reported$verdict, "pass")
  expect_true(is.na(reported$reason_kind))
  expect_verdict_invariants(reported)
})

test_that("the invariants hold on every row of a mixed batch", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  # a thrown error is one unevaluated row, never an NA count
  bad <- suppressWarnings(design_kasp_markers(
    fx$genome, tibble::tibble(chrom = "Chr1", pos = 5L, ref = "A", alt = "G"),
    flank = 150L
  ))
  expect_equal(bad$verdict, "error")
  expect_verdict_invariants(bad)
  # `variants` defaults to `loci`, so the other loci change the footprint; the
  # invariants must hold whatever that cross-talk decides
  loci <- tibble::tibble(
    chrom = "Chr1",
    pos = c(300L, 321L, 5L),
    ref = c(fx$ref, "A", "A"),
    alt = c(fx$alt, "C", "G")
  )
  mixed <- suppressWarnings(design_kasp_markers(fx$genome, loci, flank = 150L))
  expect_equal(nrow(mixed), 3L)
  expect_true(all(mixed$verdict != "pass"))
  expect_verdict_invariants(mixed)
  # and a real pass carries no reason at all
  passing <- snp_fixture(600L, 6L)
  res <- suppressWarnings(design_kasp_markers(passing$genome, passing$snp, flank = 150L))
  expect_equal(res$verdict, "pass")
  expect_verdict_invariants(res)
})

test_that("marker_design_summary prints the reason, not a guess", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  res <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  summary <- marker_design_summary(res)
  expect_s3_class(summary, "tbl_df")
  expect_identical(
    names(summary),
    c(
      "marker", "verdict", "n_fail", "n_unknown",
      "trap_scope", "trap_n", "trap_hits_n", "reason_kind", "reason"
    )
  )
  expect_equal(summary$marker, paste0(fx$snp$chrom, ":", fx$snp$pos, ":", fx$snp$ref, ">", fx$snp$alt))
  expect_equal(summary$verdict, res$verdict)
  expect_equal(summary$reason_kind, res$reason_kind)
  expect_equal(summary$reason, res$reason)
  # a report table without the reason columns is rejected, not silently
  # projected to NA
  expect_error(marker_design_summary(res[, setdiff(names(res), "reason")]))
})
