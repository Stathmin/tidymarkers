test_that("the registry names the soybean and Arabidopsis builds", {
  src <- marker_genome_source()
  expect_true(all(c("Wm82.a2.v1", "Wm82.a4.v1", "TAIR10") %in% src$build))
  expect_equal(nrow(marker_genome_source("soybean")), 2L)
  expect_equal(marker_genome_source("soybean", "Wm82.a4.v1")$provider, "SoyBase / Legume Information System")
  expect_error(marker_genome_source("maize"), NA)
  expect_equal(nrow(marker_genome_source("maize")), 0L)
})

test_that("fetch verifies, caches offline and writes provenance", {
  cache <- withr::local_tempdir()
  body <- charToRaw(">Gm01\nACGTACGTACGT\n")
  sha <- digest::digest(body, algo = "sha256", serialize = FALSE)
  src <- tibble::tibble(
    crop = "testcrop", build = "b1", assembly = "asm",
    url = "https://example.invalid/genome.fa.gz", sha256 = sha,
    size = length(body), licence = "test", provider = "mock"
  )
  calls <- 0L
  local_mocked_bindings(
    marker_genome_source = function(crop = NULL, build = NULL) src,
    genome_download = function(url, part) {
      calls <<- calls + 1L
      writeBin(body, part)
      part
    },
    .package = "tidymarkers"
  )

  fa <- marker_genome_fetch("testcrop", "b1", cache_dir = cache)
  expect_equal(calls, 1L)
  expect_equal(hash_file(fa), sha)
  manifest <- jsonlite::read_json(fs::path(dirname(fa), "manifest.json"))
  expect_equal(manifest$sha256, sha)
  expect_true(manifest$verified)
  expect_equal(manifest$provider, "mock")

  # a second call is a cache hit and does not download
  fa2 <- marker_genome_fetch("testcrop", "b1", cache_dir = cache)
  expect_equal(fa2, fa)
  expect_equal(calls, 1L)
})

test_that("fetch refuses a file whose sha256 does not match", {
  cache <- withr::local_tempdir()
  src <- tibble::tibble(
    crop = "testcrop", build = "b1", assembly = "asm",
    url = "https://example.invalid/genome.fa.gz",
    sha256 = "0000000000000000000000000000000000000000000000000000000000000000",
    size = 9L, licence = "test", provider = "mock"
  )
  local_mocked_bindings(
    marker_genome_source = function(crop = NULL, build = NULL) src,
    genome_download = function(url, part) {
      writeBin(charToRaw("bad bytes"), part)
      part
    },
    .package = "tidymarkers"
  )
  expect_error(
    marker_genome_fetch("testcrop", "b1", cache_dir = cache),
    "Checksum mismatch"
  )
  dir <- fs::path(cache, "testcrop", "b1")
  expect_false(fs::file_exists(fs::path(dir, "genome.fa.gz")))
  expect_false(fs::file_exists(fs::path(dir, "genome.fa.gz.part")))
})

test_that("a corrupt cache is refetched once", {
  cache <- withr::local_tempdir()
  body <- charToRaw(">Gm01\nACGTACGTACGT\n")
  sha <- digest::digest(body, algo = "sha256", serialize = FALSE)
  src <- tibble::tibble(
    crop = "testcrop", build = "b1", assembly = "asm",
    url = "https://example.invalid/genome.fa.gz", sha256 = sha,
    size = length(body), licence = "test", provider = "mock"
  )
  calls <- 0L
  local_mocked_bindings(
    marker_genome_source = function(crop = NULL, build = NULL) src,
    genome_download = function(url, part) {
      calls <<- calls + 1L
      writeBin(body, part)
      part
    },
    .package = "tidymarkers"
  )
  fa <- marker_genome_fetch("testcrop", "b1", cache_dir = cache)
  writeBin(charToRaw("corrupt"), fa)
  fa <- marker_genome_fetch("testcrop", "b1", cache_dir = cache)
  expect_equal(calls, 2L)
  expect_equal(hash_file(fa), sha)
})

test_that("marker_genome_index wraps fetch and genome_index", {
  cache <- withr::local_tempdir()
  fa <- fs::path(cache, "tiny.fa")
  writeLines(c(">Gm01", strrep("ACGT", 50)), fa)
  local_mocked_bindings(
    marker_genome_fetch = function(...) fa,
    .package = "tidymarkers"
  )
  idx <- marker_genome_index("testcrop", "b1", "bowtie", cache_dir = cache)
  expect_s3_class(idx, "genome_index")
  expect_equal(idx$strategy, "bowtie")
  expect_equal(idx$dir, fs::path(cache, "index"))
})
