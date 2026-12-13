# =============================================================================
#  Tolerances  --  our evaluation of the same calibration data
# =============================================================================
#  A bucket-5 row is a measured error or an agreement with another method.  The
#  test does not re-derive the paper's arithmetic; it runs the package on the
#  same data and states the tolerance the two are allowed to differ by.  A
#  disagreement is recorded in the test, not smoothed away.

ext <- function(name) {
  readr::read_csv(tm_extdata(name),
    show_col_types = FALSE,
    na = c("", "NA")
  )
}

test_that("tolerance: the HRM model does not call the paper's resolved loci resolvable", {
  g <- ext("hrm_gundry2008_homozygote_accuracy.csv")
  expect_equal(nrow(g), 6L)
  # five of the six loci reached >= 99.2 % correct calls after optimising; the
  # sixth (BX647987) fell to 64.3 %, so the paper does not claim it resolved
  expect_equal(sum(g$accuracy_after_pct >= 99), 5L)
  status <- vapply(seq_len(nrow(g)), function(i) {
    b <- strsplit(g$base_change[[i]], "/", fixed = TRUE)[[1L]]
    hrm_resolvability(b[[1L]], b[[2L]], product = g$product_bp[[i]])$status
  }, character(1))
  # A/T has no landed bimorphism measurement, so the answer is `unknown`, never
  # a guess; C/G's measured 0.1976 C class sits below the 0.5 C default.  The
  # tolerance is exactly this: the package may not claim resolvable, and it may
  # not invent a dTm for a class no source measured.
  expect_equal(sum(status == "unknown"), 3L)
  expect_equal(sum(status == "below_threshold"), 3L)
  expect_false(any(status == "resolvable"))
})

test_that("tolerance: the package validation report reproduces the SNaPshot counts", {
  s <- ext("snap_sanger2026_concordance.csv")
  expect_gt(nrow(s), 3L)
  markers <- paste0(s$gene, ":", s$variant_site, ":", s$population)
  calls <- list()
  truth <- list()
  expected <- numeric(nrow(s))
  for (i in seq_len(nrow(s))) {
    n <- s$n_field_samples_total[[i]]
    k <- s$n_discordant[[i]]
    ids <- paste0("S", seq_len(n))
    calls[[i]] <- data.frame(
      plate = "P1", sample = ids, marker = markers[[i]],
      call = c(rep("ALT", k), rep("REF", n - k)),
      stringsAsFactors = FALSE
    )
    truth[[i]] <- data.frame(
      sample = ids, marker = markers[[i]], genotype = "REF",
      stringsAsFactors = FALSE
    )
    expected[[i]] <- (n - k) / n
  }
  report <- marker_validation_report(
    markers,
    calls = do.call(rbind, calls),
    truth = do.call(rbind, truth)
  )
  got <- report$concordance[match(markers, report$marker)]
  expect_equal(got, expected, tolerance = 1e-12)
  expect_equal(report$wells[match(markers, report$marker)], s$n_field_samples_total)
  # any discordant call refuses `validated`; a zero-discordant site validates,
  # which is the package's own three-valued rule applied to the paper's counts
  state <- report$validation[match(markers, report$marker)]
  expect_equal(state[s$n_discordant > 0], rep("discordant", sum(s$n_discordant > 0)))
  expect_equal(state[s$n_discordant == 0], rep("validated", sum(s$n_discordant == 0)))
})
