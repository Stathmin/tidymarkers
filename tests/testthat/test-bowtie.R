# bowtie1 genome scan (Rbowtie): the indexed path that scales to large genomes.

oracle_hits <- function(primer, genome) {
  # both strands: bowtie aligns the reverse complement as a separate hit
  rc <- Biostrings::reverseComplement(Biostrings::DNAString(primer))
  sum(vapply(genome, function(seq) {
    Biostrings::countPattern(primer, seq, fixed = TRUE) +
      Biostrings::countPattern(rc, seq, fixed = TRUE)
  }, integer(1)))
}

test_that("the registry reads the bowtie capability from its own probe", {
  # `has_bowtie()` is the documented answer; the registry answers the same
  # question, so it calls the probe instead of restating requireNamespace()
  # (ZV225, ADR 0165's copy-of-a-rule class).
  flag <- capabilities(marker_engines()$specificity, "bowtie")
  expect_type(flag, "logical")
  expect_identical(flag, has_bowtie())
})

test_that("an indexed genome screens with bowtie, not the sequence scan", {
  skip_if_not_installed("Rbowtie")
  withr::local_seed(11)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  motif <- rand(24L)
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", paste0(rand(200L), motif, rand(200L))), fa)
  genome <- marker_genome(fa)
  idx <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"), threads = 1L)
  genome$bowtie_index <- idx
  testthat::local_mocked_bindings(
    genome_seq = function(...) stop("sequence scan must not run"),
    batch_probe = function(...) stop("sequence scan must not run"),
    .package = "tidymarkers"
  )
  hits <- pattern_hits_batch(motif, genome, 0L)
  hit <- hits[[motif]][["chr1"]]
  expect_s4_class(hit, "IRanges")
  expect_equal(as.data.frame(hit)$start, 201L)
  expect_equal(as.data.frame(hit)$width, 24L)
})

test_that("without an index pattern_hits_batch still scans the sequence", {
  withr::local_seed(12)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  motif <- rand(24L)
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", paste0(rand(200L), motif, rand(200L))), fa)
  genome <- marker_genome(fa)
  hits <- pattern_hits_batch(motif, genome, 0L)
  expect_equal(as.data.frame(hits[[motif]][["chr1"]])$start, 201L)
})
test_that("a repeated motif comes back as one ascending range set per chromosome", {
  skip_if_not_installed("Rbowtie")
  withr::local_seed(21)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  # 40 planted copies: the hit count where a hit-by-hit append goes quadratic
  motif <- rand(20L)
  filler <- vapply(seq_len(40L), function(i) rand(7L), character(1))
  seqs <- Biostrings::DNAStringSet(c(
    chr1 = paste0(paste0(filler, motif, collapse = ""), rand(50L)),
    chr2 = paste0(rand(30L), motif, rand(30L))
  ))
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(seqs, fa)
  genome <- marker_genome(fa)
  idx <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"), threads = 1L)
  genome$bowtie_index <- idx
  hits <- pattern_hits_bowtie(motif, genome, 0L, max_hits = Inf)
  for (ch in c("chr1", "chr2")) {
    got <- as.data.frame(hits[[motif]][[ch]])
    want <- as.data.frame(Biostrings::matchPattern(motif, seqs[[ch]], fixed = TRUE))
    expect_equal(nrow(got), nrow(want))
    # SAM order is read-major, not ascending, and the append loop preserved it;
    # the cells carry the same starts in that same order
    expect_equal(sort(got$start), want$start)
    expect_equal(got$width, rep(nchar(motif), nrow(want)))
  }
  expect_equal(nrow(as.data.frame(hits[[motif]][["chr1"]])), 40L)
  # a pattern with no hit shares the empty range; it is still an IRanges
  none <- pattern_hits_bowtie("AAAAAAAAAAAAAAAAAAAA", genome, 0L)
  expect_s4_class(none[["AAAAAAAAAAAAAAAAAAAA"]][["chr1"]], "IRanges")
  expect_length(none[["AAAAAAAAAAAAAAAAAAAA"]][["chr1"]], 0L)
})

test_that("a bowtie build worker count is a positive whole number", {
  genome <- Biostrings::DNAStringSet(c(chr1 = "ACGTACGTACGTACGTACGT"))
  for (x in list(0.5, 0L, -1L, Inf, "4", c(4L, 8L))) {
    expect_error(
      marker_bowtie_index(genome, threads = x),
      "positive whole number of workers"
    )
  }
})

test_that("specificity_bowtie agrees with the two-strand countPattern oracle", {
  skip_if_not_full()
  skip_if_not_installed("Rbowtie")
  withr::local_seed(1)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  # non-palindromic, so the two strands cannot double-count one locus
  motif <- rand(25L)
  repeated <- rand(25L)
  genome <- Biostrings::DNAStringSet(c(
    chr1 = paste0(rand(500L), motif, rand(500L), repeated, rand(500L)),
    chr2 = paste0(rand(600L), repeated, rand(600L))
  ))
  idx <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"))
  primers <- c(UNIQUE = motif, REPEATED = repeated)
  res <- specificity_bowtie(primers, idx)
  expect_setequal(names(res), c("primer", "seed", "hits", "engine"))
  expect_equal(res$engine, rep("Rbowtie", nrow(res)))
  expect_equal(res$hits, c(oracle_hits(motif, genome), oracle_hits(repeated, genome)))
  expect_equal(res$hits[res$primer == "REPEATED"], 2L)
})

test_that("a bowtie radius is checked before the engine runs", {
  skip_if_not_installed("Rbowtie")
  # the index is never opened: the radius is refused first
  expect_error(
    specificity_bowtie("ACGTACGTACGTACGT", "no-index", max_mismatches = 1.9),
    "non-negative whole number"
  )
  expect_error(
    specificity_bowtie("ACGTACGTACGTACGT", "no-index", max_mismatches = 4L),
    "at most 3"
  )
})

test_that("the alignment cap bounds a repetitive primer without hiding it", {
  skip_if_not_full()
  skip_if_not_installed("Rbowtie")
  withr::local_seed(4)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  motif <- rand(25L)
  filler <- vapply(seq_len(30L), function(i) rand(10L), character(1))
  genome <- Biostrings::DNAStringSet(c(
    chr1 = paste0(paste0(filler, motif, collapse = ""), rand(100L))
  ))
  idx <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"))
  primers <- c(REPEATED = motif)

  capped <- specificity_bowtie(primers, idx, max_hits = 5L)
  uncapped <- specificity_bowtie(primers, idx, max_hits = Inf)
  expect_equal(capped$hits, 5L)
  expect_gt(uncapped$hits, capped$hits)
})

test_that("an absent primer reports zero hits and input order is preserved", {
  skip_if_not_full()
  skip_if_not_installed("Rbowtie")
  withr::local_seed(2)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  genome <- Biostrings::DNAStringSet(c(chr1 = rand(400L)))
  idx <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"))
  primers <- c(Z = "AAAAAAAAAAAAAAAAAAAAAAAAA", A = rand(25L))
  res <- specificity_bowtie(primers, idx)
  # unaligned reads appear in SAM with FLAG 4; counting them would report 1
  expect_equal(res$primer, names(primers))
  expect_equal(res$hits[res$primer == "Z"], 0L)
})

test_that("specificity_of routes a bowtie-index genome to specificity_bowtie", {
  skip_if_not_full()
  skip_if_not_installed("Rbowtie")
  withr::local_seed(3)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  motif <- rand(25L)
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", paste0(rand(300L), motif, rand(300L))), fa)
  genome <- marker_genome(fa)
  idx <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"))
  genome$bowtie_index <- idx
  res <- specificity_of(c(UNIQUE = motif), genome)
  expect_equal(res$hits, 1L)
  # the bowtie path scans the whole primer; a 3'-seed request must warn
  expect_equal(attr(res, "scan"), "whole-primer")
  expect_equal(res$engine, "Rbowtie")
  expect_warning(
    specificity_of(c(UNIQUE = motif), genome, k = 12L),
    "whole primer"
  )
})

test_that("an indexed genome keeps the AS 3'-seed tie-break (D1)", {
  skip_if_not_full()
  skip_if_not_installed("Rbowtie")
  withr::local_seed(4)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  ref <- rand(25L)
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", paste0(rand(300L), ref, rand(300L))), fa)
  genome <- marker_genome(fa)
  genome$bowtie_index <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"))
  as_cand <- tibble::tibble(
    ref_primer = ref, discrimination = 0.9, tm = 58, dg_3p = -1,
    wobble = FALSE, n_var = 0L, w_var = 0, n_3p = 0L
  )
  res <- marker_pick_as(as_cand, genome,
    min_disc = 0.5, specificity_candidates = 1L, BPPARAM = NULL,
    snp = list(chrom = "chr1", pos = 301L), tmpl = NULL
  )
  # the indexed path used to refuse the seed question, leaving seed_hits NA
  expect_true("seed_hits" %in% names(res$as_cand))
  expect_false(is.na(res$as_cand$seed_hits[[1L]]))
  expect_equal(res$as_cand$seed_hits[[1L]], 1L)
})

test_that("a degenerate pattern expands to variants instead of per-pattern scan", {
  skip_if_not_installed("Rbowtie")
  withr::local_seed(11)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  core <- rand(23L)
  pattern <- paste0(core, "Y")
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", paste0(rand(100L), core, "C", rand(100L), core, "T", rand(100L))), fa)
  genome <- marker_genome(fa)
  idx <- marker_bowtie_index(genome, basename = fs::path(withr::local_tempdir(), "bw"), threads = 1L)
  genome$bowtie_index <- idx
  testthat::local_mocked_bindings(
    genome_seq = function(...) stop("sequence scan must not run"),
    batch_probe = function(...) stop("per-pattern scan must not run"),
    .package = "tidymarkers"
  )
  hits <- pattern_hits_batch(pattern, genome, 0L)
  expect_equal(attr(hits, "scan"), "bowtie-iupac")
  expect_equal(sum(lengths(hits[[pattern]])), 2L)
  expect_length(iupac_variants(pattern), 2L)
  # over the expansion cap the explicit sequence fallback is the honest answer
  expect_null(iupac_variants(strrep("N", 20L)))
})

test_that("the fork pool respects the R CMD check core limit", {
  withr::local_options(tidymarkers.bowtie_workers = NULL)
  withr::local_envvar(
    TIDYMARKERS_BOWTIE_WORKERS = NA,
    `_R_CHECK_LIMIT_CORES_` = "TRUE"
  )
  # the fork pool errors above two children under the check limit
  expect_lte(bowtie_index_workers(8L), 2L)
  withr::local_envvar(`_R_CHECK_LIMIT_CORES_` = "false")
  expect_identical(
    bowtie_index_workers(8L),
    if (.Platform$OS.type == "unix") 4L else 1L
  )
})
