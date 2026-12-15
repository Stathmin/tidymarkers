test_that("readout_signal digests an amplicon and adverse_effect classifies it", {
  design <- list(
    enzyme = "EcoRI",
    site = tibble::tibble(
      start = 1L, end = 6L, motif = "GAATTC", cut = 1L
    )
  )
  sig <- tidymarkers:::readout_signal("GGGAATTCGG", design)
  expect_equal(sig, c(3, 7))
  expect_identical(tidymarkers:::adverse_effect(sig, c(3, 7)), "collision")
  expect_identical(tidymarkers:::adverse_effect(sig, c(4, 3, 4)), "distinct")
  expect_identical(tidymarkers:::adverse_effect(NA_real_, c(3, 7)), "no_product")
  expect_identical(tidymarkers:::adverse_effect(sig, NA_real_), "unknown")
})
