test_that("design_system designs one marker per allele and reports the arms", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_s3_class(sys, "marker_system")
  expect_true(all(c("system", "markers", "ref_arm", "com", "allele_matrix", "compatibility") %in% names(sys)))
  expect_equal(nrow(sys$system), 2L)
  expect_true(is.matrix(sys$allele_matrix))
  expect_true("COM" %in% c(sys$compatibility$a, sys$compatibility$b))
})

test_that("a task narrows the ladder and an explicit conflict is refused", {
  reg <- marker_schemes_for("dominant")$scheme
  expect_true("castpcr" %in% reg)
  expect_error(marker_tech(schemes = "hrm", task = "dominant"), "No scheme")
})

test_that("the batched specificity screen fills every marker", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  spec <- sys$markers[[1L]]$specificity
  expect_equal(nrow(spec), 3L)
  expect_setequal(spec$primer, c("AS_ref", "AS_alt", "COM"))
  expect_true(all(nzchar(spec$seed)))
})

test_that("the MCP design_system tool publishes the entry", {
  skip_if_not_installed("jsonlite")
  env <- .mcp_env()
  spec <- env$mcp_tool_specs()[["design_system"]]
  expect_equal(spec$inputSchema$required, list("genome_path", "alleles"))
  expect_true(all(c("alleles", "schemes", "task", "flank") %in% names(spec$inputSchema$properties)))
  expect_equal(spec$inputSchema$properties$task$enum, list("any", "codominant", "dominant"))
})
