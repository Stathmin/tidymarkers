test_that("a zygosity task reads the word, not the substring", {
  reg <- marker_schemes()
  dom <- marker_schemes_for("dominant")
  cod <- marker_schemes_for("codominant")

  # "co-dominant" must not answer a dominant query, and vice versa
  expect_false(identical(sort(dom$scheme), sort(cod$scheme)))
  expect_false(all(cod$scheme %in% dom$scheme))

  # a plain "dominant (mutant detection)" row is in the dominant set
  expect_true("castpcr" %in% dom$scheme)
  # a plain "co-dominant" row is in the codominant set
  expect_true("kasp" %in% cod$scheme)

  expect_true(all(dom$scheme %in% reg$scheme))
  expect_true(all(cod$scheme %in% reg$scheme))
  expect_equal(nrow(marker_schemes_for("any")), nrow(reg))
})
