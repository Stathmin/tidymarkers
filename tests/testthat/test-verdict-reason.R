# A verdict that is not a pass names its reason, and a build warning is never
# mistaken for a failed check (T-VERDICT-REASON).  The plan report says whether
# a target solved and why not; the marker's own check table says which criterion
# moved its verdict.

kasp_plan <- function(genome, snp, traps = NULL, policy = "reject") {
  plan <- marker_plan(genome) + marker_targets(snp) + marker_tech(schemes = "kasp")
  if (!is.null(traps)) plan <- plan + marker_traps(traps) + marker_trap_policy(policy)
  plan
}

test_that("a solved target carries its marker's verdict, and a failed one its cause", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  solved <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp),
    flank = 150L, progress = FALSE
  ))
  expect_true(solved$report$ok[[1L]])
  expect_true(is.na(solved$attempts$cause[[1L]]))
  marker <- solved$report$marker[[1L]]
  # a verdict is never a number guessed from a count: the check table decides
  status <- evaluation_row_status(marker_design_checks(marker))
  expected <- if (any(status == "fail")) {
    "doomed"
  } else if (any(status == "unknown")) {
    "unknown"
  } else {
    "usable"
  }
  expect_equal(evaluation_verdict(marker), expected)
})

test_that("a trap hit is a named cause, not a silent doom", {
  skip_if_no_oligoarrayaux()
  # seed 6 passes every acceptance check, so the trap is the only cause
  fx <- snp_fixture(600L, 6L)
  base <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp),
    flank = 150L, progress = FALSE
  ))
  skip_if(is.null(base$report$marker[[1L]]), "the fixture did not design")
  primer <- base$report$marker[[1L]]$assay$com[[1L]]
  hit_base <- substr(primer, 10L, 10L)
  substr(primer, 10L, 10L) <- setdiff(c("A", "C", "G", "T"), hit_base)[[1L]]
  traps <- data.frame(
    homolog_id = "H1", chrom = "ChrX", start = 100L,
    sequence = paste0("GGGGGGGGGG", primer, "CCCCCCCCCC")
  )
  res <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp, traps),
    flank = 150L, progress = FALSE
  ))
  expect_false(res$report$ok[[1L]])
  expect_match(res$attempts$cause[[1L]], "homolog trap", fixed = TRUE)
  # `"report"` only records the hit: the design stands, with the hits on it
  reported <- suppressWarnings(marker_solve(
    kasp_plan(fx$genome, fx$snp, traps, "report"),
    flank = 150L, progress = FALSE
  ))
  expect_true(reported$report$ok[[1L]])
  expect_gt(nrow(reported$report$marker[[1L]]$trap_hits), 0L)
})

test_that("every unsolved row names a cause, and every solved row has a marker", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  # an out-of-range locus is refused per target, never thrown for the plan
  loci <- tibble::tibble(
    chrom = "Chr1",
    pos = c(300L, 321L, 5L),
    ref = c(fx$ref, "A", "A"),
    alt = c(fx$alt, "C", "G")
  )
  solved <- suppressWarnings(marker_solve(
    marker_plan(fx$genome) + marker_targets(loci) + marker_tech(schemes = "kasp"),
    flank = 150L, progress = FALSE
  ))
  expect_equal(nrow(solved$report), 3L)
  expect_equal(
    unname(solved$report$ok),
    !vapply(solved$report$marker, is.null, logical(1), USE.NAMES = FALSE)
  )
  failed <- solved$attempts[!solved$attempts$ok, , drop = FALSE]
  expect_gt(nrow(failed), 0L)
  expect_true(all(!is.na(failed$cause) & nzchar(failed$cause)))
})
