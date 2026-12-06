test_that("the AS retry grid reaches the 5'-penultimate base, not position 12", {
  # R2-T.10: the R2-T.9 retry hard-coded 2..12. A primer whose self-complementary
  # run sits on its 5' half is clean only past that, so the grid must run to the
  # shortest primer's 5'-penultimate base; `design_as_primers()` aborts above it.
  expect_identical(as_stab_grid(18:30), c(NA, 2:17))
  expect_identical(as_stab_grid(20L), c(NA, 2:19))
  expect_false(any(diff(as_stab_grid(30L)[-1L]) != 1))
})
