# =============================================================================
#  ath_genome() cannot be poisoned by a truncated cache
# =============================================================================
#  A half-written FASTA makes `file_exists()` stay TRUE forever, so the old
#  code failed on every later call with no way out but a manual delete.  The
#  refetch-once branch is the fix.  Both tests mock the download: nothing here
#  touches the network or the real ~35 MB file.

tair10_fake <- function(path, chromosomes = c("1", "2", "3", "4", "5", "Mt", "Pt")) {
  lines <- unlist(lapply(
    chromosomes,
    function(ch) c(paste0(">", ch, " dna:chromosome"), "ACGTACGTACGTACGT")
  ))
  con <- gzfile(path, "w")
  on.exit(close(con))
  writeLines(lines, con)
  path
}

tair10_cache_path <- function(cache) {
  fs::path(cache, "Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz")
}

test_that("a truncated cache is deleted, refetched once and the genome returned", {
  cache <- withr::local_tempdir()
  writeBin(charToRaw("not a gzip stream at all"), tair10_cache_path(cache))

  calls <- 0L
  local_mocked_bindings(
    tair10_download = function(file, release) {
      calls <<- calls + 1L
      tair10_fake(file)
    },
    .package = "tidymarkers"
  )

  g <- ath_genome(cache = cache)
  expect_equal(calls, 1L)
  expect_s4_class(g, "DNAStringSet")
  expect_setequal(names(g), c(paste0("Chr", 1:5), "ChrM", "ChrC"))
})

test_that("a readable cache is used and the download is never called", {
  cache <- withr::local_tempdir()
  tair10_fake(tair10_cache_path(cache))

  local_mocked_bindings(
    tair10_download = function(...) stop("cache hit must not download"),
    .package = "tidymarkers"
  )

  g <- ath_genome(cache = cache)
  expect_equal(length(g), 7L)
})

test_that("a cache with a base outside the alphabet is refused, not refetched", {
  cache <- withr::local_tempdir()
  con <- gzfile(tair10_cache_path(cache), "w")
  writeLines(c(">1 dna:chromosome", "ACGTXCGT"), con)
  close(con)

  local_mocked_bindings(
    tair10_download = function(...) stop("a bad base must not trigger a download"),
    .package = "tidymarkers"
  )

  expect_error(
    ath_genome(cache = cache),
    "outside the DNA/IUPAC alphabet"
  )
})

# The normaliser is the one place a chromosome name is decided (ZV158), so it
# must name only what it was given: a missing or blank name has no chromosome,
# and an alias is read the way a caller writes it, not only as it is spelled in
# the map (ADR 0113, 0121).
test_that("the chromosome normaliser names only what it is given", {
  expect_identical(ath_chrom(c("1", "4", "Chr4", "chr4", "chromosome4")), c("Chr1", rep("Chr4", 4)))
  expect_identical(ath_chrom(c("Mt", "mt", "MT", "ChrMt", "chromosomeM")), rep("ChrM", 5))
  expect_identical(ath_chrom(c("Pt", "pt", "PT", "ChrPt")), rep("ChrC", 4))
  # an unknown name keeps its spelling, only the "Chr" prefix is added
  expect_identical(ath_chrom(c("6", "ChrUn")), c("Chr6", "ChrUn"))
  # a name that was never given is not invented: no "ChrNA", no bare "Chr"
  expect_true(is.na(ath_chrom(NA_character_)))
  expect_true(is.na(ath_chrom("")))
  expect_true(is.na(ath_chrom("   ")))
  # surrounding whitespace is not part of the name
  expect_identical(ath_chrom(" Chr4 "), "Chr4")
  # normalising is idempotent: a second pass changes nothing
  once <- ath_chrom(c("1", "4", "chr5", "Mt", "Pt", "6", NA))
  expect_identical(ath_chrom(once), once)
})

test_that("a link at the cache name is refused, not read as the genome", {
  cache <- withr::local_tempdir()
  outside <- withr::local_tempfile(fileext = ".fa.gz")
  tair10_fake(outside)
  before <- readBin(outside, "raw", file.size(outside))
  skip_if(
    !file.symlink(outside, tair10_cache_path(cache)),
    "this filesystem cannot make a symlink"
  )
  local_mocked_bindings(
    tair10_download = function(...) stop("a link must not trigger a download"),
    .package = "tidymarkers"
  )

  expect_error(ath_genome(cache = cache), "which is a link")
  expect_equal(readBin(outside, "raw", file.size(outside)), before)
})
