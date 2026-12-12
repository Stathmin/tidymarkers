# Wave 2026-12-12 #3: the silent drops reported by wave #2.
# Each item of the wave gets its own section; a section names the drop, the
# decision (represent it, or refuse it by name) and the observable.

## 1. marker_design_at() no longer drops a knob a designer does not declare ----

test_that("a designer without `...` refuses an undeclared knob by name", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 100L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 50L, ref = "A", alt = "C")
  expect_error(
    tidymarkers:::marker_design_at(genome, snp, "caps", not_a_caps_knob = 1L),
    "not_a_caps_knob",
    class = "marker_unused_knob"
  )
})

test_that("a designer with `...` receives every knob", {
  knobs <- tidymarkers:::design_knobs_for("arms", list(flank = 200L, custom = 1L))
  expect_identical(knobs$unsupported, character(0))
  expect_identical(knobs$used, list(flank = 200L, custom = 1L))
})

test_that("solve_one records a knob the scheme cannot take instead of dropping it", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 100L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = 50L, ref = "A", alt = "C") +
    marker_tech(schemes = "caps")
  cache <- new.env(parent = emptyenv())
  res <- testthat::with_mocked_bindings(
    tidymarkers:::solve_one(
      plan, plan$targets, "caps", list(not_a_caps_knob = 1L), cache
    ),
    marker_design_at = function(...) NULL,
    .package = "tidymarkers"
  )
  expect_true("unsupported" %in% names(res$attempts))
  expect_identical(res$attempts$unsupported[[1L]], "not_a_caps_knob")
})
