# design_common_primers(): the geometry and its abort path.

test_that("a template with no room for a common primer aborts with the filter message", {
  # 16-base window, lengths start at 18, so no candidate row survives the
  # geometry.  The empty candidate set used to reach primer_tm(character(0)),
  # which aborted inside TmCalculator before this message could be raised.
  expect_error(
    design_common_primers(Biostrings::DNAString("ACGTACGTACGTACGT"), 8L),
    "No common primer passed the filters",
    fixed = TRUE
  )
})

test_that("the lengths, gaps and anchor are whole numbers before the grid", {
  # `lengths = 20.9` recorded `len` 20.9 and `end` 123.9 for a 20 nt primer,
  # and `snp_i = 80.9` anchored the search at 100.9 while `substring()` read
  # from 100 (ADR 0055).  The 16-base window cannot yield a candidate, so a
  # value that passes these guards reaches the documented filter message.
  w <- Biostrings::DNAString("ACGTACGTACGTACGT")
  call <- function(...) design_common_primers(w, 8L, ...)
  expect_error(call(lengths = 20.9), "positive whole numbers of nucleotides")
  expect_error(call(lengths = c(20L, 20.5)), "positive whole numbers of nucleotides")
  expect_error(call(lengths = NA_real_), "positive whole numbers of nucleotides")
  expect_error(call(gaps = 20.5), "positive whole numbers of nucleotides")
  expect_error(call(gaps = c(20L, Inf)), "positive whole numbers of nucleotides")
  expect_error(design_common_primers(w, 8.5), "positive whole number")
})

test_that("the GC and Tm windows are judged under their own names", {
  # min_gc/max_gc are one window written as two arguments: a percent bound,
  # NA, a reversed pair or a two-element bound reached the filter as a fact,
  # and the caller saw only "No common primer passed the filters" (ZV118)
  w <- Biostrings::DNAString("ACGTACGTACGTACGT")
  call <- function(...) design_common_primers(w, 8L, ...)
  expect_error(call(min_gc = 40), "`min_gc`.*fractions in \\[0, 1\\]")
  expect_error(call(max_gc = NA_real_), "`max_gc`.*fractions in \\[0, 1\\]")
  expect_error(call(min_gc = 0.6, max_gc = 0.4), "`min_gc` must not exceed `max_gc`")
  expect_error(call(min_gc = c(0.3, 0.4)), "`min_gc` and `max_gc` must each be one number")
  expect_error(call(tm_range = c(65, 55)), "`tm_range`.*increasing")
  expect_error(call(tm_range = c(57, NA)), "`tm_range`.*got \\[57, NA\\]")
})

test_that("a ranking target is one finite number before it ranks", {
  # `target_tm` is subtracted from every candidate's `com_tm`, so NA made every
  # gap NA (the input order survived as a fake ranking) and a pair was recycled
  # across the column, silently changing which primers won (ZV119)
  w <- Biostrings::DNAString("ACGTACGTACGTACGT")
  call <- function(...) design_common_primers(w, 8L, ...)
  expect_error(call(target_tm = NA_real_), "`target_tm` must be one finite number")
  expect_error(call(target_tm = c(50, 70)), "`target_tm` must be one finite number")
  expect_error(call(target_tm = Inf), "`target_tm` must be one finite number")
  expect_error(call(n = 2.5), "`n` must be one positive whole number")
  expect_error(call(n = NA_integer_), "`n` must be one positive whole number")
})

test_that("a strand is one of the two names before it places a primer", {
  # every designer branches on `identical(strand, "+")`, so any other spelling
  # built the minus-strand molecule while the row kept the caller's label
  w <- Biostrings::DNAString("ACGTACGTACGTACGT")
  for (bad in list("x", NA_character_, character(0), c("+", "-"))) {
    expect_error(
      design_common_primers(w, 8L, strand = bad),
      "`strand` must be one of \"\\+\" and \"\\-\""
    )
  }
})
