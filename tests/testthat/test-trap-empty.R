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

kasp_plan <- function(genome, snp, traps = NULL, policy = "reject") {
  plan <- marker_plan(genome) + marker_targets(snp) + marker_tech(schemes = "kasp")
  if (!is.null(traps)) plan <- plan + marker_traps(traps) + marker_trap_policy(policy)
  plan
}

test_that("a declared empty trap set is unknown, not clean", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  base <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp),
    flank = 150L, progress = FALSE
  ))
  skip_if(is.null(base$report$marker[[1L]]), "the fixture did not design")

  res <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp, empty_traps()),
    flank = 150L, progress = FALSE
  ))
  expect_equal(res$report$trap_scope, "empty")
  expect_equal(res$report$trap_n, 0L)
  expect_equal(res$report$trap_hits_n, 0L)
  marker <- res$report$marker[[1L]]
  skip_if(is.null(marker), "the fixture did not design")
  expect_equal(marker$verdict, "unknown")
  expect_match(marker$trap_note, "declared set is empty", fixed = TRUE)
})

test_that("a non-empty set without hits keeps a real scope and trap_n", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  base <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp),
    flank = 150L, progress = FALSE
  ))
  skip_if(is.null(base$report$marker[[1L]]), "the fixture did not design")

  res <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp, no_hit_traps()),
    flank = 150L, progress = FALSE
  ))
  expect_equal(res$report$trap_scope, "plan")
  expect_equal(res$report$trap_n, 1L)
  expect_equal(res$report$trap_hits_n, 0L)
  expect_equal(
    res$report$marker[[1L]]$verdict,
    base$report$marker[[1L]]$verdict
  )
})

test_that("no trap layer is unchecked, not clean", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  res <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp),
    flank = 150L, progress = FALSE
  ))
  expect_equal(res$report$trap_scope, "unchecked")
  expect_equal(res$report$trap_n, 0L)
  expect_equal(res$report$trap_hits_n, 0L)
})

test_that("no path calls a zero-row trap set target or plan", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  solved <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp, empty_traps()),
    flank = 150L, progress = FALSE
  ))
  expect_equal(solved$report$trap_scope, "empty")
  expect_equal(solved$report$trap_n, 0L)
  expect_equal(solved$report$trap_hits_n, 0L)

  # target-scoped empty set: still empty, never target
  scoped <- kasp_plan(fx$genome, fx$snp, list(lead = empty_traps()))
  scoped$targets$target_id <- "lead"
  scoped$targets$label <- "lead"
  solved_scoped <- suppressWarnings(marker_solve(scoped, flank = 150L, progress = FALSE))
  expect_equal(solved_scoped$report$trap_scope, "empty")
  expect_equal(solved_scoped$report$trap_n, 0L)
})
