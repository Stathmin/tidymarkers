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
  expect_type(sys$allele_matrix, "list")
  expect_true(is.matrix(sys$allele_matrix[["kasp"]]))
  expect_true(any(grepl("com", c(sys$compatibility$a, sys$compatibility$b))))
})

test_that("a system reports one row per allele and requested chemistry", {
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
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_equal(nrow(sys$system), nrow(alleles) * 2L)
  expect_setequal(unique(sys$system$scheme), c("kasp", "caps"))
  expect_false(anyNA(sys$system$scheme))
  expect_true("cause" %in% names(sys$system))
  expect_true(all(is.na(sys$system$cause[sys$system$ok])))
  expect_true(all(nzchar(sys$system$cause[!sys$system$ok])))
  # every usable row has a product on its own allele; the matrix is the witness
  for (sc in names(sys$allele_matrix)) {
    mm <- sys$allele_matrix[[sc]]
    rows <- sys$system[sys$system$scheme == sc & sys$system$ok, , drop = FALSE]
    for (i in seq_len(nrow(rows))) {
      if (rows$role[[i]] != "alt") next
      cell <- mm[rows$allele[[i]], paste0("ALT_", rows$allele[[i]])]
      expect_false(is.na(cell))
    }
  }
})

test_that("the allele matrix is one matrix per chemistry with that chemistry's arms", {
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
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_type(sys$allele_matrix, "list")
  expect_setequal(names(sys$allele_matrix), c("kasp", "caps"))
  expect_true(all(vapply(sys$allele_matrix, is.matrix, logical(1))))
  expect_equal(nrow(sys$allele_matrix$kasp), nrow(alleles))
  expect_equal(nrow(sys$allele_matrix$caps), nrow(alleles))
  expect_true("REF" %in% colnames(sys$allele_matrix$kasp))
  expect_false(all(is.na(sys$allele_matrix$kasp[, "REF"])))
  expect_true(all(sys$system$ok))
  expect_false("caps" %in% sys$avoid_unread)
  expect_equal(
    sys$ref_arm[["kasp"]],
    sys$arms$primer[sys$arms$scheme == "kasp" & sys$arms$role == "ref"][[1L]]
  )
  expect_equal(
    sys$com[["kasp"]],
    sys$arms$primer[sys$arms$scheme == "kasp" & sys$arms$role == "com"][[1L]]
  )
  expect_true(is.na(sys$ref_arm[["caps"]]))
  expect_true(is.na(sys$com[["caps"]]))
})

test_that("a wheat-shaped system returns alleles x schemes rows that name their scheme", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "b", "e", "p"), chrom = "Chr4",
    pos = c(2844L, 2845L, 2846L, 2847L),
    ref = "T", alt = c("T", "C", "A", "G")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_equal(nrow(sys$system), nrow(alleles) * 2L)
  expect_false(anyNA(sys$system$scheme))
  expect_setequal(unique(sys$system$scheme), c("kasp", "caps"))
  expect_setequal(sys$system$allele, alleles$allele)
  expect_true(any(!sys$system$ok))
  expect_true(all(nzchar(sys$system$cause[!sys$system$ok])))
  expect_true(all(is.na(sys$system$cause[sys$system$ok])))
  expect_true(nzchar(sys$matrix_notes[["caps"]]))
})

test_that("a named cap and the uncapped run agree on the same locus", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  run <- function(cap) {
    design_system(
      alleles,
      context = marker_plan(genome),
      chemistries = "kasp", task = "codominant",
      flank = 150L, max_footprint_variants = cap,
      cores = 1L, progress = FALSE
    )
  }
  capped <- run(1000L)
  uncapped <- run(Inf)
  expect_equal(capped$system$ok, uncapped$system$ok)
  expect_equal(capped$system$scheme, uncapped$system$scheme)
  expect_equal(capped$com[["kasp"]], uncapped$com[["kasp"]])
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
  expect_equal(sys$screen$genome_screens, 1L)
  expect_equal(sys$screen$blast_calls, 1L)
  expect_gt(sys$screen$unique_primers, 0L)
})

test_that("the MCP design_system tool publishes the entry", {
  skip_if_not_installed("jsonlite")
  env <- .mcp_env()
  spec <- env$mcp_tool_specs()[["design_system"]]
  expect_equal(spec$inputSchema$required, list("genome_path", "alleles"))
  expect_true(all(c("alleles", "schemes", "task", "flank") %in% names(spec$inputSchema$properties)))
  expect_equal(spec$inputSchema$properties$task$enum, list("any", "codominant", "dominant"))
})

test_that("every designed allele keeps its matrix column", {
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
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_setequal(
    colnames(sys$allele_matrix$kasp), c("REF", "ALT_alt")
  )
  expect_setequal(colnames(sys$allele_matrix$caps), "ALT_alt")
  expect_true(all(nzchar(sys$system$cause[!sys$system$ok])))
})

test_that("a marker the whole-primer screen rejects keeps its recorded cause", {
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
  m <- sys$designs[[1L]]
  # a 5 nt AS primer cannot pass the primer_length gate
  m$assay$as_len[] <- 5L
  screened <- tidymarkers:::screen_system(list(a = m), genome)
  expect_null(screened$markers$a)
  expect_identical(screened$rejected$a$cause, "marker_screened_out")
  expect_true(nzchar(screened$rejected$a$gate))
})

test_that("a CAPS digest shared with another allele is not a marker", {
  # a 272 bp band on every allele is not allele identity: the digest must differ
  sig <- c(Rht.B1a = "129+143", Rht.B1b = "272", Rht.B1e = "149")
  expect_true(is.na(tidymarkers:::caps_clash(sig, "Rht.B1b")))
  clash <- c(Rht.B1a = "149", Rht.B1b = "272", Rht.B1e = "149")
  expect_identical(tidymarkers:::caps_clash(clash, "Rht.B1b"), NA_character_)
  expect_identical(tidymarkers:::caps_clash(clash, "Rht.B1a"), "Rht.B1e")
})

test_that("a per-locus time budget that cuts a design is a bounded chain", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  cut <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE,
    max_seconds_per_locus = 1e-9
  )
  expect_true(cut$chain$bounded$cut)
  expect_true(any(grepl("max_seconds_per_locus", cut$chain$bounded$reasons)))

  free <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_false(free$chain$bounded$cut)
})
