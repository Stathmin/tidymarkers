# The complete marker system (ADR 0229 section 8): the objects that entered the
# design, the arm table a tube recipe reads, and the four S3 projections.

system_fixture <- function() {
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  design_system(
    alleles,
    context = marker_plan(genome), chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
}

test_that("design_system returns the complete marker system", {
  skip_if_no_oligoarrayaux()
  sys <- system_fixture()
  expect_s3_class(sys, "marker_system")
  expect_true(all(
    c(
      "markers", "arms", "system", "allele_matrix", "compatibility",
      "uncovered", "provenance"
    ) %in% names(sys)
  ))
  expect_length(sys$markers, 1L)
  expect_s3_class(sys$markers[[1L]], "marker_assay")
  expect_named(sys$arms, c("primer", "role", "allele", "scheme", "tm", "gc", "strand"))
  expect_setequal(sys$arms$role, c("ref", "alt", "com"))
  expect_true(all(c("schemes", "limits", "avoid_source", "trap_engine") %in% names(sys$provenance)))
  expect_equal(nrow(sys$system), 2L)
  expect_true(sys$shared_com[["kasp"]])
})

test_that("print and summary of a marker system do not error", {
  skip_if_no_oligoarrayaux()
  sys <- system_fixture()
  expect_invisible(print(sys))
  expect_no_error(summary(sys))
  s <- summary(sys)
  expect_s3_class(s, "tbl_df")
  expect_true(all(
    c("allele", "role", "scheme", "verdict", "n_pass", "n_fail", "n_unknown") %in%
      names(s)
  ))
})

test_that("plot returns the allele x arm product matrix", {
  skip_if_no_oligoarrayaux()
  sys <- system_fixture()
  p <- plot(sys)
  expect_s3_class(p, "ggplot")
  expect_setequal(unique(p$data$allele), sys$system$allele)
})

test_that("system_graph is a meta-level projection of the system", {
  skip_if_no_oligoarrayaux()
  sys <- system_fixture()
  g <- system_graph(sys)
  expect_s3_class(g, "tbl_graph")
  nodes <- tidygraph::as_tibble(g)
  expect_true(all(c("allele", "chemistry", "gate") %in% unique(nodes$node_class)))
  edges <- tidygraph::as_tibble(g, "edges")
  expect_true("targets" %in% edges$kind)
  expect_true(all(edges$kind %in% c("targets", "shares_com", "blocked_by_trap", "uncovered")))
})
