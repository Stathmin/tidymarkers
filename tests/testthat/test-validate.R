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

test_that("every designer judges its amplicon window before it filters", {
  # min_product/max_product went into `between()` (and into the ladder's
  # `min_product - floor`) unchecked: NA died inside `.PDict()` naming no
  # argument, a reversed pair survived as a degenerate window, and a pair was
  # recycled across the candidate column (ZV121, ADR 0091).  The guard runs
  # before the template is read, so a plain genome and SNP reach it.
  genome <- Biostrings::DNAStringSet(c(Chr1 = bseq(400L, 2L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 200L, ref = "A", alt = "G")
  entries <- list(
    sanger = list(design_sanger_marker_engine, "min_product", "max_product"),
    ssr = list(design_ssr_marker_engine, "min_product", "max_product"),
    hrm = list(design_hrm_marker_engine, "min_product", "max_product"),
    indel = list(design_indel_size_marker_engine, "min_product", "max_product"),
    lamp = list(design_lamp_marker_engine, "min_product", "max_product"),
    rpa = list(design_rpa_marker_engine, "min_product", "max_product"),
    crispr = list(design_crispr_marker_engine, "min_product", "max_product"),
    snapshot = list(design_snapshot_marker_engine, "min_amplicon", "max_amplicon"),
    castpcr = list(design_castpcr_marker_engine, "min_product", "max_product"),
    dpcr = list(design_dpcr_marker_engine, "min_product", "max_product"),
    taqman = list(design_taqman_marker_engine, "min_product", "max_product")
  )
  for (name in names(entries)) {
    f <- entries[[name]][[1L]]
    lo <- entries[[name]][[2L]]
    hi <- entries[[name]][[3L]]
    bad_na <- list(genome, snp)
    bad_na[[lo]] <- NA_real_
    expect_error(
      do.call(f, bad_na),
      paste0("`", lo, "` must be one or two increasing numbers"),
      info = name
    )
    bad_rev <- list(genome, snp)
    bad_rev[[lo]] <- 300L
    bad_rev[[hi]] <- 100L
    expect_error(
      do.call(f, bad_rev),
      paste0("`", lo, "` must not exceed `", hi, "`"),
      info = name
    )
    bad_vec <- list(genome, snp)
    bad_vec[[lo]] <- c(60, 150)
    expect_error(
      do.call(f, bad_vec),
      "must each be one number",
      info = name
    )
  }
})
