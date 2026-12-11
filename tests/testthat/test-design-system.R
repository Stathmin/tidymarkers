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
    chemistries = "snp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_s3_class(sys, "marker_system")
  expect_true(all(c("system", "designs", "ref_arm", "com", "allele_matrix", "compatibility") %in%
    names(sys)))
  expect_equal(nrow(sys$system), 2L)
  expect_true(is.matrix(sys$allele_matrix))
  expect_true("COM" %in% c(sys$compatibility$a, sys$compatibility$b))
})

test_that("a task narrows the ladder and an explicit conflict is refused", {
  reg <- marker_schemes_for("dominant")$scheme
  expect_true("castpcr" %in% reg)
  expect_error(marker_tech(schemes = "hrm", task = "dominant"), "No scheme")
})

test_that("the MCP tool returns the system summary", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  skip_if_not_installed("jsonlite")
  env <- .mcp_env()
  spec <- env$mcp_tool_specs()[["design_system"]]
  out <- spec$handler(list(
    genome_path = fa,
    alleles = list(
      list(allele = "ref", chrom = "Chr4", pos = 2844L, ref = "T", alt = "T"),
      list(allele = "alt", chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
    ),
    schemes = list("snp"),
    flank = 150L
  ))
  expect_named(out, c("system", "ref_arm", "com", "allele_matrix", "compatibility", "uncovered"))
  expect_equal(length(out$system$allele), 2L)
})
