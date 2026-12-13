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
  shared <- c("dna_alphabet", "primer_length", "target_in_amplicon", "amplicon_window")
  names_of <- function(gates) vapply(gates, `[[`, character(1), "name")
  caps <- marker_scheme_gates("caps")
  expect_true(all(c("caps_site", "caps_site_count", "caps_fragment_delta", "caps_primer_clean") %in% names_of(caps)))
  hrm <- marker_scheme_gates("hrm")
  expect_true("hrm_dtm" %in% names_of(hrm))
  arms <- marker_scheme_gates("arms")
  expect_true("arms_inner_3p" %in% names_of(arms))
  kasp <- marker_scheme_gates("kasp")
  expect_true(all(c("kasp_3p_allele", "kasp_snp_offset", "kasp_3p_window", "kasp_tm_competition") %in% names_of(kasp)))
  rest <- marker_scheme_gates("taqman")
  expect_true(all(shared %in% names_of(rest)))
  expect_true(all(c("taqman_probe_overlap", "taqman_probe_5p_g") %in% names_of(rest)))
  expect_false("caps_site" %in% names_of(rest))
  expect_true(all(vapply(caps, `[[`, character(1), "class") == "H"))
})
