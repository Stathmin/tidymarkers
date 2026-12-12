# The `design_*_marker` family is deprecated in favour of the plan grammar
# (ADR 0225).  The old entry still runs the old path, but says so; the plan path
# reaches the same engine without a deprecation warning, so internal code does
# not depend on the deprecated surface.

test_that("a per-scheme design entry warns and still designs", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  expect_warning(
    m <- design_hrm_marker(f$genome, f$snp, flank = 150L),
    "deprecated"
  )
  expect_s3_class(m, "marker_hrm")
})

test_that("the plan grammar designs the same scheme without a deprecation warning", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  expect_no_warning(
    solved <- marker_solve(
      marker_plan(f$genome) +
        marker_targets(f$snp) +
        marker_tech(schemes = "hrm"),
      progress = FALSE
    )
  )
  expect_true(solved$report$ok[[1L]])
})

test_that("the KASP batch entry is deprecated", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  expect_warning(
    design_kasp_markers(f$genome, f$snp),
    "deprecated"
  )
})

test_that("the deprecated alias still forwards to the ladder", {
  f <- snp_fixture()
  expect_warning(
    out <- design_marker(f$genome, f$snp, schemes = "primer"),
    "deprecated"
  )
  expect_true(is.list(out))
})
