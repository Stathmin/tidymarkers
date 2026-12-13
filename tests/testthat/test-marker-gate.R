test_that("a gate is a named cost and predicate with three outcomes", {
  g <- marker_gate("cheap", 1, function(x) x > 0)
  expect_s3_class(g, "marker_gate")
  expect_equal(g$name, "cheap")
  expect_equal(g$cost, 1)
  expect_equal(marker_gate_status(g, 1), "pass")
  expect_equal(marker_gate_status(g, 0), "fail")
  expect_equal(marker_gate_status(marker_gate("u", 1, function(x) NA), 1), "unknown")
  expect_equal(
    marker_gate_status(marker_gate("e", 1, function(x) stop("no")), 1),
    "unknown"
  )
})

test_that("gates run cheapest first, short-circuit, and unknown is not pass", {
  seen <- character()
  gates <- list(
    marker_gate("late", 10, function(x) {
      seen <<- c(seen, "late")
      TRUE
    }),
    marker_gate("early", 1, function(x) {
      seen <<- c(seen, "early")
      FALSE
    })
  )
  out <- marker_gates_run(gates, NULL)
  expect_equal(seen, "early")
  expect_equal(out$status, "fail")
  expect_equal(out$gates$name, "early")

  unknown <- marker_gates_run(
    list(marker_gate("u", 1, function(x) NA)),
    NULL
  )
  expect_equal(unknown$status, "unknown")
  expect_false(identical(unknown$status, "pass"))
})

test_that("marker_solve asks plan gates before any designer", {
  genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
  loci <- utils::read.csv(
    system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
    colClasses = "character"
  )[1L, c("chrom", "pos", "ref", "alt")]
  loci$pos <- as.integer(loci$pos)
  plan <- marker_plan(genome) + marker_targets(loci) + marker_tech(preset = "lab")
  plan$gates <- list(
    marker_gate("late", 10, function(row) stop("must not run")),
    marker_gate("early", 1, function(row) FALSE)
  )
  solved <- marker_solve(plan, progress = FALSE)
  expect_false(solved$report$ok[[1L]])
  expect_true(any(grepl("gate `early` answered `fail`", solved$attempts$cause, fixed = TRUE)))
})

test_that("a chemistry registers only its own predicates", {
  caps <- marker_scheme_gates("caps")
  expect_true(all(c("caps_site", "caps_fragments") %in% vapply(caps, `[[`, character(1), "name")))
  hrm <- marker_scheme_gates("hrm")
  expect_true("hrm_dtm" %in% vapply(hrm, `[[`, character(1), "name"))
  arms <- marker_scheme_gates("arms")
  expect_true("arms_inner_sizes" %in% vapply(arms, `[[`, character(1), "name"))
  kasp <- marker_scheme_gates("kasp")
  kasp_names <- vapply(kasp, `[[`, character(1), "name")
  expect_true(all(c("kasp_terminal_base", "kasp_stabiliser") %in% kasp_names))
  rest <- marker_scheme_gates("taqman")
  rest_names <- vapply(rest, `[[`, character(1), "name")
  expect_true(all(c("presence", "size", "melt") %in% rest_names))
  expect_false("caps_site" %in% vapply(rest, `[[`, character(1), "name"))
})
