fake_marker <- function(f, r, scheme = "taqman") {
  structure(
    list(scheme = scheme, primers = list(forward = f, reverse = r)),
    class = c("marker_fake", "marker")
  )
}

test_that("screen_system scans unique primers once after the cheap gates", {
  f <- "GAAGGTGACCAAGTTCATGCT"
  r <- "AGCATGAACTTGGTCACCTTC"
  genome <- Biostrings::DNAStringSet(c(
    chr1 = paste0(f, strrep("A", 80), as.character(Biostrings::reverseComplement(Biostrings::DNAString(r))))
  ))
  good <- fake_marker(f, r)
  duplicate <- fake_marker(f, r)
  bad <- fake_marker("", r)
  markers <- list(good = good, duplicate = duplicate, bad = bad)

  captured <- new.env(parent = emptyenv())
  captured$calls <- 0L
  real <- tidymarkers:::pattern_hits_batch
  testthat::local_mocked_bindings(
    pattern_hits_batch = function(patterns, ...) {
      captured$calls <- captured$calls + 1L
      captured$patterns <- patterns
      real(patterns, ...)
    },
    .package = "tidymarkers"
  )

  out <- tidymarkers:::screen_system(markers, genome)

  expect_equal(captured$calls, 1L)
  expect_equal(out$counters$genome_screens, 1L)
  expect_equal(out$counters$blast_calls, 1L)
  expect_equal(out$counters$dropped, 1L)
  expect_equal(sum(captured$patterns == f), 1L)
  expect_false("" %in% captured$patterns)
  expect_false(is.null(out$markers$good$products))
  expect_false(is.null(out$markers$good$off_targets))
  expect_null(out$markers$bad)
})

test_that("every scheme screens a duplicate primer once and gates first", {
  f <- "GAAGGTGACCAAGTTCATGCT"
  r <- "AGCATGAACTTGGTCACCTTC"
  genome <- Biostrings::DNAStringSet(c(chr1 = paste0(f, strrep("A", 40), r)))
  real <- tidymarkers:::pattern_hits_batch

  for (sc in marker_schemes()$scheme) {
    base <- tidymarkers:::scheme_base(sc)
    fake <- function(fwd = f, rev = r) {
      m <- fake_marker(fwd, rev, scheme = sc)
      if (base == "caps") {
        m$enzyme <- "EcoRI"
        m$fragments_ref <- c(120L, 80L)
        m$fragments_alt <- c(200L)
      } else if (base == "arms") {
        m$inner <- list(ref = list(primer = f), alt = list(primer = r))
      } else if (base == "kasp") {
        m$assay <- tibble::tibble(
          as_ref = paste0(substr(f, 1L, 19L), "A"),
          as_alt = paste0(substr(f, 1L, 19L), "C"),
          as_len = 20L, com = r, strand = "+"
        )
      }
      m
    }
    captured <- new.env(parent = emptyenv())
    captured$patterns <- NULL
    testthat::local_mocked_bindings(
      pattern_hits_batch = function(patterns, ...) {
        captured$patterns <- patterns
        real(patterns, ...)
      },
      .package = "tidymarkers"
    )
    out <- tidymarkers:::screen_system(
      list(a = fake(), b = fake(), bad = fake("", r)), genome
    )
    expect_equal(sum(captured$patterns == f), 1L, info = sc)
    expect_false("" %in% captured$patterns, info = sc)
    expect_equal(out$counters$dropped, 1L, info = sc)
    expect_equal(out$counters$unique_primers, 2L, info = sc)
  }
})

test_that("one blast table keeps a primer's plus hits and a seed's both strands", {
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- marker_genome(fa, build = "TEST1")
  genome$blast_db <- tempfile()
  file.create(genome$blast_db)
  full <- "GAAGGTGACCAAGTTCATGCT"
  rc <- tidymarkers:::screen_rc(full)
  seed <- substr(full, 6L, 20L)
  blast <- tibble::tibble(
    qseqid = c("p1", "p1", "p2", "p3", "p3"),
    sseqid = "Chr4",
    length = c(21L, 21L, 21L, 15L, 15L),
    mismatch = 0L, gapopen = 0L,
    qstart = c(1L, 1L, 1L, 1L, 1L),
    qend = c(21L, 21L, 21L, 15L, 15L),
    sstart = c(100L, 300L, 200L, 400L, 500L),
    send = c(119L, 281L, 219L, 414L, 514L)
  )
  testthat::local_mocked_bindings(
    screen_blast_query = function(patterns, ids, db) blast,
    .package = "tidymarkers"
  )
  hits <- tidymarkers:::screen_blast_hits(c(full, rc, seed), seed, genome)
  expect_equal(length(hits[[full]][["Chr4"]]), 1L)
  expect_equal(length(hits[[rc]][["Chr4"]]), 1L)
  expect_equal(length(hits[[seed]][["Chr4"]]), 2L)
})

test_that("a marker failing a cheap gate never reaches the genome batch", {
  f <- "GAAGGTGACCAAGTTCATGCT"
  r <- "AGCATGAACTTGGTCACCTTC"
  genome <- Biostrings::DNAStringSet(c(chr1 = paste0(f, strrep("A", 40), r)))
  bad <- fake_marker("ACGT", r) # below the cheapest size gate

  captured <- new.env(parent = emptyenv())
  captured$patterns <- NULL
  real <- tidymarkers:::pattern_hits_batch
  testthat::local_mocked_bindings(
    pattern_hits_batch = function(patterns, ...) {
      captured$patterns <- patterns
      real(patterns, ...)
    },
    .package = "tidymarkers"
  )

  out <- tidymarkers:::screen_system(list(bad = bad), genome)
  expect_null(captured$patterns)
  expect_equal(out$counters$dropped, 1L)
  expect_equal(out$counters$unique_primers, 0L)
})
