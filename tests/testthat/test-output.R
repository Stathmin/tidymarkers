# Consolidated results writer: a few grouped files, order formats as subsets.

output_fixture <- function() {
  p <- c(
    AS_ref = "TGACTGCAAGTCCGATCAGTA",
    AS_alt = "TGACTGCAAGTCCGATCAGTT",
    COM = "GCTTAGCCATGGTCAATGCTA"
  )
  list(
    snp = tibble::tibble(chrom = "Chr4", pos = 269090L, ref = "G", alt = "A"),
    strand = "+",
    assay = tibble::tibble(
      rank = 1L, strand = "+", as_ref = p[["AS_ref"]], as_alt = p[["AS_alt"]],
      com = p[["COM"]], discrimination = 0.9, as_gc = 0.5, amplicon = 90L,
      as_len = 21L, as_n_var = 0L, as_n_3p = 0L, n_var = 0L, as_foot_dropout = 0
    ),
    thermo = tibble::tibble(
      name = names(p), primer = unname(p), len = 21L,
      tm = c(58, 58, 60), gc = 0.5,
      hairpin_dg = c(-1, -1, -1), terminal_dg = c(-7, -7, -8)
    ),
    specificity = tibble::tibble(primer = names(p), seed = "ACCTAGCTA", hits = 1L),
    amplicons = tibble::tibble(
      primer = c("AS_ref", "AS_alt"),
      n_products = c(1L, 0L), width = c(90L, NA_integer_)
    ),
    complementarity = tibble::tibble(
      a = rep(names(p), each = 3),
      b = rep(names(p), times = 3), dg = -3
    ),
    blast = NULL
  )
}

test_that("write_marker_results writes grouped files and order subsets", {
  assay <- output_fixture()
  dir <- withr::local_tempdir(pattern = "res")
  paths <- write_marker_results(assay, list(symbol = "FRI"), dir = dir)
  for (f in c(
    "marker_design.csv", "marker_primer_qc.csv", "marker_dimer_dg.csv",
    "marker_FRI_Chr4_269090_tidy.csv", "marker_FRI_Chr4_269090_idt.csv",
    "marker_FRI_Chr4_269090_lgc.csv"
  )) {
    expect_true(file.exists(file.path(dir, f)), info = f)
  }
  # primer QC joins thermo + specificity + in-silico PCR into one row per primer
  qc <- readr::read_csv(file.path(dir, "marker_primer_qc.csv"), show_col_types = FALSE)
  expect_equal(nrow(qc), 3L)
  expect_true(all(c("tm", "terminal_dg", "hits", "n_products") %in% names(qc)))
  # the old name is a deprecation shim over the new one
  expect_warning(
    write_kasp_results(assay, list(symbol = "FRI"), dir = dir),
    "deprecated"
  )

  # a path-like gene symbol cannot write outside `dir`
  escaped <- write_marker_results(assay, list(symbol = "../../escape"), dir = dir)
  expect_true(all(startsWith(normalizePath(escaped), normalizePath(dir))))
  expect_false(file.exists(file.path(dirname(dir), "escape_Chr4_269090_tidy.csv")))
})

test_that("the output writers refuse to write through a link", {
  assay <- output_fixture()
  gene <- list(symbol = "FRI")
  members <- c(
    "marker_design.csv", "marker_primer_qc.csv", "marker_dimer_dg.csv",
    "marker_FRI_Chr4_269090_tidy.csv", "marker_FRI_Chr4_269090_idt.csv",
    "marker_FRI_Chr4_269090_lgc.csv"
  )
  for (member in members) {
    dir <- withr::local_tempdir()
    outside <- fs::path(withr::local_tempdir(), member)
    writeLines("keep", outside)
    skip_if_not(
      file.symlink(outside, fs::path(dir, member)),
      "this filesystem cannot make a symlink"
    )
    expect_error(write_marker_results(assay, gene, dir = dir), "which is a link", info = member)
    expect_identical(readLines(outside), "keep", info = member)
  }

  # export_primers() is exported on its own, so it guards its own three names
  dir <- withr::local_tempdir()
  outside <- fs::path(withr::local_tempdir(), "marker_FRI_Chr4_269090_idt.csv")
  writeLines("keep", outside)
  skip_if_not(
    file.symlink(outside, fs::path(dir, "marker_FRI_Chr4_269090_idt.csv")),
    "this filesystem cannot make a symlink"
  )
  expect_error(export_primers(assay, gene, dir = dir), "which is a link")
  expect_identical(readLines(outside), "keep")
})

# A cache and a rendered file are declared names too (ADR 0033): the guard the
# writers share refuses a link and returns an ordinary spelling unchanged.
test_that("declared_path refuses a link and keeps an ordinary path", {
  dir <- withr::local_tempdir()
  outside <- fs::path(withr::local_tempdir(), "outside.json")
  writeLines("keep", outside)
  link <- fs::path(dir, "cache.json")
  skip_if(!file.symlink(outside, link), "this filesystem cannot make a symlink")
  expect_error(declared_path(link), "which is a link")
  expect_identical(readLines(outside), "keep")
  plain <- fs::path(dir, "plain.json")
  expect_identical(declared_path(plain), plain)
})

# A genome index is a set of declared names too (ADR 0034): the build refuses a
# link at any file it creates, and a linked file is not a finished index.
test_that("declared_index refuses a linked member and cache_present skips it", {
  dir <- withr::local_tempdir()
  outside <- fs::path(withr::local_tempdir(), "outside.ebwt")
  writeLines("keep", outside)
  prefix <- fs::path(dir, "idx")
  skip_if(
    !file.symlink(outside, paste0(prefix, ".1.ebwt")),
    "this filesystem cannot make a symlink"
  )
  expect_error(
    declared_index(prefix, c(".1.ebwt", ".2.ebwt")),
    "which is a link"
  )
  expect_identical(readLines(outside), "keep")
  expect_false(cache_present(paste0(prefix, ".1.ebwt")))
  plain <- paste0(fs::path(dir, "plain"), ".1.ebwt")
  writeLines("index", plain)
  expect_true(cache_present(plain))
})

test_that("an unnamed record is refused, not written as the text NA", {
  assay <- output_fixture()
  dir <- withr::local_tempdir(pattern = "res")

  # ADR 0134: glue() used to render a missing field as the literal "NA", so two
  # unnamed designs shared a file base and the second overwrote the first.
  expect_error(
    write_marker_results(assay, list(symbol = NA_character_), dir = dir),
    "gene\\$symbol"
  )
  expect_error(
    export_primers(assay, list(symbol = ""), dir = dir),
    "gene\\$symbol"
  )
  expect_error(
    marker_primer_table(assay, list(symbol = NULL)),
    "gene\\$symbol"
  )
  unnamed <- assay
  unnamed$snp$pos <- NA_integer_
  expect_error(
    marker_primer_table(unnamed, list(symbol = "FRI")),
    "assay\\$snp\\$pos"
  )
  expect_false(any(grepl("marker_NA", list.files(dir))))
})

test_that("a missing oligo is refused, not ordered as the sequence NA", {
  assay <- output_fixture()
  broken <- assay
  broken$assay$as_alt <- NA_character_
  expect_error(marker_primer_table(broken, list(symbol = "FRI")), "as_alt_sequence")
  # paste0() used to render it as "NA" with nchar() 2, i.e. an orderable oligo
  dir <- withr::local_tempdir(pattern = "res")
  expect_error(export_primers(broken, list(symbol = "FRI"), dir = dir), "as_alt_sequence")
})

test_that("the order sheet and the file base name one design the same way", {
  assay <- output_fixture()
  dir <- withr::local_tempdir(pattern = "res")
  tbl <- export_primers(assay, list(symbol = "FRI"), dir = dir)

  # ADR 0134 made the base name and the label two separate checks over the same
  # fields.  A lab joins the IDT sheet to the assay by that label, so the two
  # spellings must not drift apart.
  label <- unique(tbl$assay)
  expect_identical(label, "FRI_Chr4_269090_GtoA")
  expect_true(all(startsWith(list.files(dir), "marker_FRI_Chr4_269090")))
  idt <- readr::read_csv(
    fs::path(dir, paste0("marker_FRI_Chr4_269090_idt.csv")),
    show_col_types = FALSE
  )
  expect_true(all(startsWith(idt$Name, paste0(label, "_"))))
})

test_that("a record that is not one is refused by its argument name (ZV201)", {
  assay <- output_fixture()
  dir <- withr::local_tempdir(pattern = "res")

  # the symbol is what a caller has in hand; `gene$symbol` on a string aborted in
  # base R with "$ operator is invalid for atomic vectors"
  expect_error(write_marker_results(assay, "FRI", dir = dir), "`gene`", fixed = TRUE)
  expect_error(write_marker_results(assay, "FRI", dir = dir), "not a gene record", fixed = TRUE)
  expect_error(write_marker_results(assay, "FRI", dir = dir), "<character>", fixed = TRUE)
  expect_error(export_primers(assay, "FRI", dir = dir), "not a gene record", fixed = TRUE)
  expect_error(
    write_marker_results("nope", list(symbol = "FRI"), dir = dir),
    "not an assembled assay",
    fixed = TRUE
  )
})
