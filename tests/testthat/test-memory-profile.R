# =============================================================================
#  counters are measured, not declared; the hit cache is FIFO; the profile
#  carries memory next to time
# =============================================================================
#  Each test here is falsifiable against the commit that introduced it:
#
#  * blast_calls is a delta of the genome's own counter, so a second query
#    inside one screen reads 2 - a literal 1L cannot;
#  * a CAPS design inside a system defers its whole-genome confirmation to the
#    one screen, so design_screens is 0; the same design with the deferral
#    removed scans and reads > 0;
#  * the session hit cache evicts oldest-first past HIT_CACHE_SLOTS, in O(1);
#  * profile_write() writes peak_rss_bytes, mem_by_stage and session_caches.

test_that("blast_calls counts the queries the screen actually made", {
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- marker_genome(fa, build = "TEST1")
  genome$bowtie_index <- marker_bowtie_index(
    genome,
    basename = tempfile("mem-"), threads = 1L
  )
  alleles <- data.frame(
    allele = c("fixture-T", "fixture-C"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C"), role = c("ref", "alt")
  )
  sys <- suppressWarnings(design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  ))
  m <- sys$markers[[1L]]
  genome$bowtie_index <- NULL
  genome$blast_db <- "mock-db"
  # the engine goes out twice; the counter must report the two queries, not a
  # literal one
  local_mocked_bindings(
    screen_blast_hits = function(patterns, seeds, genome, ...) {
      tidymarkers:::count_genome_blast(genome)
      tidymarkers:::count_genome_blast(genome)
      NULL
    },
    .package = "tidymarkers"
  )
  screened <- suppressWarnings(tidymarkers:::screen_system(list(a = m), genome))
  expect_identical(as.integer(screened$counters$blast_calls), 2L)
})

test_that("a CAPS design inside a system makes no genome scan", {
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- marker_genome(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- suppressWarnings(design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "caps", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  ))
  expect_identical(as.integer(sys$screen$design_screens), 0L)

  # the same design with the deferral removed pays its own scans: the knob is
  # not a no-op.  The example's first caps target needs the genome confirm,
  # which is exactly the pass the deferral removes.
  locus <- tibble::tibble(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
  before <- tidymarkers:::genome_screen_count(genome)
  suppressWarnings(tidymarkers:::design_caps_marker_engine(
    genome, locus,
    flank = 150L, defer_specificity = FALSE
  ))
  expect_gt(tidymarkers:::genome_screen_count(genome) - before, 0L)
})

test_that("the hit cache evicts oldest-first past its slot bound", {
  slots <- as.integer(tidymarkers:::HIT_CACHE_SLOTS)
  cache <- new.env(parent = emptyenv())
  order <- new.env(parent = emptyenv())
  order$v <- character()
  keys <- paste0("k", seq_len(slots + 10L))
  for (k in keys) {
    tidymarkers:::cache_put(cache, order, k, 1L, slots)
  }
  expect_lte(length(order$v), slots)
  expect_identical(length(ls(cache)), length(order$v))
  # the oldest half went first; the newest key is still there
  expect_false(keys[[1L]] %in% ls(cache))
  expect_true(keys[[length(keys)]] %in% ls(cache))
  expect_identical(order$v[[length(order$v)]], keys[[length(keys)]])
})

test_that("profile_write carries memory next to time", {
  src <- testthat::test_path("..", "..", "dev", "profile-record.R")
  skip_if_not(file.exists(src), "dev/ is not shipped in the installed package")
  root <- withr::local_tempdir()
  source(src, local = TRUE)
  state <- profile_begin("mem-test", root = root)
  profile_stage(state, "one", {
    x <- numeric(1e5)
    invisible(x)
  })
  dir <- profile_end(state)
  rec <- jsonlite::read_json(file.path(dir, "counters.json"), simplifyVector = FALSE)
  expect_true(is.numeric(rec$peak_rss_bytes) && rec$peak_rss_bytes > 0)
  expect_type(rec$mem_by_stage, "list")
  expect_true(length(rec$mem_by_stage) >= 1L)
  expect_true(all(c("stage", "mem_before", "mem_after") %in% names(rec$mem_by_stage[[1L]])))
  expect_type(rec$session_caches, "list")
})
