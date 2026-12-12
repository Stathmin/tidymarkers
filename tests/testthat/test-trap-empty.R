# T-TRAP-EMPTY: a declared trap layer with zero copies screened nothing, so it
# is `empty`, not a target/plan scope that ran and found no hit.

empty_traps <- function() {
  data.frame(
    homolog_id = character(0), chrom = character(0),
    start = integer(0), sequence = character(0),
    stringsAsFactors = FALSE
  )
}

no_hit_traps <- function() {
  data.frame(
    homolog_id = "H0", chrom = "ChrX", start = 1L,
    sequence = paste(rep("C", 200L), collapse = ""),
    stringsAsFactors = FALSE
  )
}

test_that("a declared empty trap set is unknown, not clean", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  base <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  skip_if(base$verdict[[1L]] == "error", "the fixture did not design")

  res <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L,
    traps = empty_traps(), trap_policy = "reject"
  ))
  expect_equal(res$verdict, "unknown")
  expect_equal(res$reason_kind, "trap_empty")
  expect_match(res$reason, "declared set is empty", fixed = TRUE)
  expect_equal(res$trap_scope, "empty")
  expect_equal(res$trap_n, 0L)
  expect_equal(res$trap_hits_n, 0L)

  summary <- marker_design_summary(res)
  expect_equal(summary$trap_scope, "empty")
  expect_equal(summary$trap_n, 0L)
})

test_that("a non-empty set without hits keeps a real scope and trap_n", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  base <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  skip_if(base$verdict[[1L]] == "error", "the fixture did not design")

  res <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L,
    traps = no_hit_traps(), trap_policy = "reject"
  ))
  expect_equal(res$trap_scope, "plan")
  expect_equal(res$trap_n, 1L)
  expect_equal(res$trap_hits_n, 0L)
  expect_equal(res$verdict, base$verdict)
  expect_equal(res$reason_kind, base$reason_kind)
})

test_that("no trap layer is unchecked, not clean", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  res <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  expect_equal(res$trap_scope, "unchecked")
  expect_equal(res$trap_n, 0L)
  expect_equal(res$trap_hits_n, 0L)
})

test_that("no path calls a zero-row trap set target or plan", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  base <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  skip_if(base$verdict[[1L]] == "error", "the fixture did not design")

  # batch wrapper: one global set, empty
  batch <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L,
    traps = empty_traps(), trap_policy = "reject"
  ))
  expect_false(batch$trap_scope %in% c("target", "plan"))

  # plan path: the same empty set through marker_traps()
  plan <- marker_plan(fx$genome) +
    marker_targets(fx$snp) +
    marker_tech(schemes = "kasp") +
    marker_traps(empty_traps()) +
    marker_trap_policy("reject")
  solved <- marker_solve(plan, progress = FALSE)
  expect_equal(solved$report$trap_scope, "empty")
  expect_equal(solved$report$trap_n, 0L)
  expect_equal(solved$report$trap_hits_n, 0L)
  expect_false(any(solved$report$trap_scope %in% c("target", "plan")))

  # target-scoped empty set: still empty, never target
  scoped <- marker_plan(fx$genome) +
    marker_targets(fx$snp) +
    marker_tech(schemes = "kasp") +
    marker_traps(list(lead = empty_traps())) +
    marker_trap_policy("reject")
  scoped$targets$target_id <- "lead"
  scoped$targets$label <- "lead"
  solved_scoped <- marker_solve(scoped, progress = FALSE)
  expect_equal(solved_scoped$report$trap_scope, "empty")
  expect_equal(solved_scoped$report$trap_n, 0L)
})
