test_that("is_whole_number answers alone, without an NA in the way", {
  expect_true(is_whole_number(1L))
  expect_true(is_whole_number(4))
  expect_true(is_whole_number(.Machine$integer.max))
  expect_true(is_whole_number(0, min = 0L))

  expect_false(is_whole_number(0)) # a positive count starts at one
  expect_false(is_whole_number(4.9))
  expect_false(is_whole_number(c(4, 5)))
  expect_false(is_whole_number(numeric(0)))
  expect_false(is_whole_number(NA_real_))
  expect_false(is_whole_number(NaN))
  expect_false(is_whole_number(Inf))
  expect_false(is_whole_number(-Inf))
  expect_false(is_whole_number("4"))
  expect_false(is_whole_number(TRUE))
  expect_false(is_whole_number(.Machine$integer.max + 1))
})

test_that("bad_position refuses a spelling that is not a whole number", {
  expect_false(any(bad_position(c(1L, 250, "250"))))
  expect_false(any(bad_position(c("+250", " 250 "))))

  # as.integer() truncates or parses these, so only the spelling can refuse them
  expect_true(all(bad_position(c("250.9", "1e3", "2.0", ""))))
  expect_true(all(bad_position(c(250.9, 0L, -1L, NA_real_, Inf))))
  expect_true(all(bad_position(c("abc", NA_character_))))
})

test_that("bad_position refuses a type it cannot judge by spelling", {
  # `as.integer()` would return codes, 0/1, or the first element, not the
  # coordinate the caller meant (ADR 0045 amendment).
  expect_true(all(bad_position(factor(c("250", "999")))))
  expect_true(all(bad_position(c(TRUE, FALSE))))
  expect_true(all(bad_position(1 + 1i)))
  expect_true(all(bad_position(list(250L))))
  expect_false(any(bad_position(integer(0))))
})

test_that("check_window refuses a bound it cannot use as a window", {
  expect_equal(check_window(c(55, 65), "tm_range"), c(55, 65))
  expect_equal(check_window(60L, "tm_range"), 60L)

  # `mean()` of an absent bound is NA and every filter answers NA, so the caller
  # saw only "no primer set passed" (ADR 0088)
  expect_error(check_window(c(55, NA), "inner_tm"), "`inner_tm`.*got \\[55, NA\\]")
  # a reversed window accepts nothing and names no argument
  expect_error(check_window(c(65, 55), "tm_range"), "increasing")
  expect_error(check_window(numeric(0), "tm_range"), "one or two")
  expect_error(check_window(TRUE, "tm_range"), "one or two")
  expect_error(check_window("55", "tm_range"), "one or two")
  expect_error(check_window(Inf, "tm_range"), "one or two")

  # a proportion window keeps its bounds inside [0, 1]: percent is refused,
  # not silently read as 40x the GC a primer can have
  expect_equal(check_window(c(0.4, 0.6), "gc_range", unit = c(0, 1)), c(0.4, 0.6))
  expect_error(check_window(c(40, 60), "gc_range", unit = c(0, 1)), "fractions in \\[0, 1\\]")
})
