# Depth weighting (roadmap Y5.3): DP/AD -> weight/confident, and the solver gate.

test_that("a low-depth homozygote is not confident, a deep one is", {
  low <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1L, depth = 1L, alt_depth = 0L, genotype = "0/0"
  ))
  expect_false(low$confident)
  expect_lt(low$weight, 0.5)

  deep <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1L, depth = 10L, alt_depth = 0L, genotype = "0/0"
  ))
  expect_true(deep$confident)
})

test_that("weight is strictly increasing in depth for a homozygote", {
  x <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1L, depth = c(1, 2, 3, 5, 10, 20), alt_depth = 0L
  ))
  expect_true(all(diff(x$weight) > 0))
})

test_that("the heterozygote balance term down-weights an imbalanced call", {
  balanced <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1L, depth = 20L, alt_depth = 10L, genotype = "0/1"
  ))
  imbalanced <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1L, depth = 20L, alt_depth = 18L, genotype = "0/1"
  ))
  expect_true(balanced$confident)
  expect_lt(imbalanced$weight, balanced$weight)
  expect_false(imbalanced$confident)
})

test_that("read_variant_depth() reads DP/AD/GT and falls back to INFO/DP", {
  vcf <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    "1\t100\t.\tA\tG\t.\t.\t.\tGT:AD:DP\t0/0:10,0:10",
    "1\t200\t.\tC\tT\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10"
  ), vcf)
  d <- read_variant_depth(vcf)
  expect_equal(nrow(d), 2L)
  expect_equal(d$chrom, c("Chr1", "Chr1"))
  expect_equal(d$pos, c(100L, 200L))
  expect_equal(d$depth, c(10, 10))
  expect_equal(d$alt_depth, c(0, 5))
  expect_equal(d$genotype, c("0/0", "0/1"))

  sites <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t300\t.\tA\tG\t.\t.\tDP=7"
  ), sites)
  s <- read_variant_depth(sites)
  expect_equal(s$depth, 7)
  expect_true(is.na(s$alt_depth))
  expect_true(is.na(s$genotype))
})

test_that("the depth gate keeps confident and unknown targets, drops low ones", {
  fx <- snp_fixture()
  region <- tibble::tibble(chrom = "Chr1", start = 1L, end = 300L)
  v <- tibble::tibble(
    chrom = "Chr1", pos = c(100L, 200L, 250L), ref = "A", alt = "G"
  )
  d <- tibble::tibble(
    chrom = "Chr1", pos = c(100L, 200L),
    depth = c(1L, 20L), alt_depth = c(0L, 0L), genotype = c("0/0", "0/0")
  )
  p <- marker_plan(fx$genome, region = region) + marker_context(variants = v, depth = d)
  tg <- region_targets(p)
  expect_true(all(c(100L, 200L, 250L) %in% tg$pos))
  kept <- filter_targets_by_depth(tg, p$depth)
  expect_equal(sort(kept$pos), c(200L, 250L))
})

test_that("the solver rejects a plan whose every target is low-confidence", {
  fx <- snp_fixture()
  region <- tibble::tibble(chrom = "Chr1", start = 1L, end = 300L)
  v <- tibble::tibble(chrom = "Chr1", pos = 100L, ref = "A", alt = "G")
  d <- tibble::tibble(
    chrom = "Chr1", pos = 100L, depth = 1L, alt_depth = 0L, genotype = "0/0"
  )
  p <- marker_plan(fx$genome, region = region) + marker_context(variants = v, depth = d)
  expect_error(marker_solve(p, cores = 1L, progress = FALSE), "depth gate")
})

test_that("variant_confidence() normalises chrom so a '1' depth table gates Chr1 targets", {
  d1 <- variant_confidence(tibble::tibble(
    chrom = "1", pos = 100L, depth = 1L, alt_depth = 0L, genotype = "0/0"
  ))
  d2 <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 100L, depth = 1L, alt_depth = 0L, genotype = "0/0"
  ))
  expect_equal(d1$chrom, "Chr1")
  targets <- tibble::tibble(chrom = "Chr1", pos = 100L, ref = "A", alt = "G")
  expect_error(filter_targets_by_depth(targets, d1), "depth gate")
  expect_error(filter_targets_by_depth(targets, d2), "depth gate")
})

test_that("filter_targets_by_depth() normalises the target chrom against a normalised depth table", {
  d <- variant_confidence(tibble::tibble(
    chrom = "1", pos = 100L, depth = 1L, alt_depth = 0L, genotype = "0/0"
  ))
  targets <- tibble::tibble(chrom = "1", pos = 100L, ref = "A", alt = "G")
  expect_error(filter_targets_by_depth(targets, d), "depth gate")
})

test_that("an empty plan aborts with 'no targets', not the depth gate", {
  fx <- snp_fixture()
  d <- tibble::tibble(
    chrom = "Chr1", pos = 100L, depth = 1L, alt_depth = 0L, genotype = "0/0"
  )
  p <- marker_plan(fx$genome) + marker_context(depth = d)
  expect_error(marker_solve(p, cores = 1L, progress = FALSE), "no targets")
})

test_that("the depth reader names a path that is not one existing file", {
  skip_if_not_installed("vroom")
  # the same contract as read_variants_vcf() and read_variant_genotypes():
  # `file_exists(NULL)` is a base R error, and a directory passes it
  expect_error(read_variant_depth(NULL), "must be one", class = "rlang_error")
  expect_error(read_variant_depth(character()), "must be one", class = "rlang_error")
  expect_error(read_variant_depth(tempdir()), "names a directory", class = "rlang_error")
})

test_that("a depth VCF POS outside integer range is refused, not NA", {
  with_sample <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    "Chr1\t3000000000\t.\tA\tG\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10"
  ), with_sample)
  expect_error(suppressWarnings(read_variant_depth(with_sample)), "positive integer range")

  sites <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "Chr1\t3000000000\t.\tA\tG\t.\t.\tDP=5"
  ), sites)
  expect_error(suppressWarnings(read_variant_depth(sites)), "positive integer range")
})

test_that("the depth reader admits the same alleles as the variant reader", {
  vcf <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    "1\t100\t.\tA\t<DEL>\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10",
    "1\t200\t.\tA\t*\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10",
    "1\t300\t.\ta\tg\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10",
    "1\t400\t.\tA\tR\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10"
  ), vcf)

  # one file, one admitted allele set: (chrom, pos, ref, alt) must agree
  v <- suppressMessages(read_variants_vcf(vcf))
  d <- suppressMessages(read_variant_depth(vcf))
  expect_equal(
    d[, c("chrom", "pos", "ref", "alt")],
    v[, c("chrom", "pos", "ref", "alt")]
  )
  expect_equal(d$alt, c("G", "N")) # lowercase normalised, IUPAC folded

  expect_message(
    read_variant_depth(vcf),
    "2 VCF records with a symbolic or absent ALT"
  )

  # the sites/INFO path applies the same rule
  sites <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t100\t.\tA\t<DEL>\t.\t.\tDP=5",
    "1\t300\t.\tA\tg\t.\t.\tDP=5"
  ), sites)
  s <- suppressMessages(read_variant_depth(sites))
  expect_equal(s$pos, 300L)
  expect_equal(s$alt, "G")
})

test_that("a depth VCF record with no chromosome is refused", {
  with_sample <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    "\t10\t.\tA\tG\t.\t.\t.\tGT:AD:DP\t0/1:5,5:10"
  ), with_sample)
  expect_error(read_variant_depth(with_sample), "record 1 has no chromosome")

  sites <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "\t10\t.\tA\tG\t.\t.\tDP=5"
  ), sites)
  expect_error(read_variant_depth(sites), "record 1 has no chromosome")
})

test_that("a confidence threshold is a real number in its range", {
  d <- tibble::tibble(chrom = "Chr1", pos = 10L, depth = 10L)
  expect_error(variant_confidence(d, min_depth = Inf), "positive number")
  expect_error(variant_confidence(d, min_weight = 1.5), "\\[0, 1\\]")
  expect_error(variant_confidence(d, min_weight = NA_real_), "\\[0, 1\\]")
  expect_error(variant_confidence(d, min_weight = "high"), "\\[0, 1\\]")
  expect_equal(nrow(variant_confidence(d, min_weight = 1)), 1L)
})

test_that("a negative depth weighs nothing, not less than nothing", {
  # a DP below zero is not evidence; the depth term must not leave [0, 1]
  d <- tibble::tibble(
    chrom = c("Chr1", "Chr1", "Chr1", "Chr1"),
    pos = 1:4,
    depth = c(-5, -5, 0, 3),
    genotype = c("0/0", "0/1", "0/0", "0/0")
  )
  v <- variant_confidence(d)
  expect_true(all(v$weight >= 0 & v$weight <= 1))
  expect_equal(v$weight[1:3], c(0, 0, 0))
  expect_false(any(v$confident[1:3]))
  expect_equal(v$weight[[4L]], 1 - exp(-1), tolerance = 1e-12)
  expect_true(v$confident[[4L]])
})

test_that("a genotype's class does not depend on allele order or phase", {
  v <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1:4, depth = 10L, alt_depth = 1L,
    genotype = c("0/1", "1/0", "0|1", "1|0")
  ))
  expect_equal(v$genotype_class, rep("het", 4L))
  expect_equal(v$weight, rep(v$weight[[1L]], 4L))
  # the imbalanced het was confident when `1/0` read as "unknown"
  expect_false(any(v$confident))

  hom <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1:4, depth = 10L, alt_depth = 0L,
    genotype = c("0/0", "1/1", "0/0", "1/1")
  ))
  expect_equal(hom$genotype_class, c("hom_ref", "hom_alt", "hom_ref", "hom_alt"))

  bad <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1:3, depth = 10L, alt_depth = 1L,
    genotype = c("0/2", "2/2", "1")
  ))
  expect_equal(bad$genotype_class, rep("unknown", 3L))
})

test_that("read_variant_depth() keeps a 1/0 call as a het", {
  vcf <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    "1\t100\t.\tA\tG\t.\t.\t.\tGT:AD:DP\t1/0:1,9:10"
  ), vcf)
  v <- variant_confidence(read_variant_depth(vcf))
  expect_equal(v$genotype_class, "het")
  expect_false(v$confident)
})

test_that("read_variant_depth refuses a sample index it would have truncated", {
  skip_if_not_installed("vroom")
  two <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
    "1\t100\t.\tA\tG\t.\t.\t.\tGT:AD:DP\t0/0:10,0:10\t0/1:4,6:20"
  ), two)
  # 1.9 used to read S1 (the cast to 1), so the caller got another sample
  for (bad in list(1.9, 2.5, 0L, -1L, Inf, c(1L, 2L))) {
    expect_error(read_variant_depth(two, sample = bad), "sample index", class = "rlang_error")
  }
  expect_equal(read_variant_depth(two, sample = 2L)$depth, 20)
  expect_equal(read_variant_depth(two, sample = "S2")$depth, 20)
})

test_that("a VCF with no records still returns every documented column", {
  skip_if_not_installed("vroom")
  # `unlist(list())` is NULL, so the `alt` column vanished on a 0-record file:
  # the reader warned "Unknown or uninitialised column: `alt`" twice and the
  # column was re-added last (ADR 0136)
  want <- c("chrom", "pos", "ref", "alt", "depth", "alt_depth", "genotype")
  sample <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
  ), sample)
  expect_no_warning(x <- read_variant_depth(sample))
  expect_identical(names(x), want)
  expect_identical(nrow(x), 0L)

  sites <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
  ), sites)
  expect_no_warning(y <- read_variant_depth(sites))
  expect_identical(names(y), want)
  expect_identical(nrow(y), 0L)
})

test_that("an impossible read count is not evidence", {
  # AD above DP, a negative AD and an infinite DP all used to divide into a
  # "fraction" and keep the full depth weight, so a homozygote read as
  # confident from input that cannot exist (ADR 0096)
  bad <- tibble::tibble(
    chrom = "Chr1", pos = 1:4, depth = c(10, 10, Inf, 10),
    alt_depth = c(20, -5, 0, Inf), genotype = c("0/0", "0/0", "0/0", "0/0")
  )
  v <- variant_confidence(bad)
  expect_true(all(is.na(v$alt_fraction)))
  expect_true(all(is.na(v$weight)))
  expect_false(any(v$confident))
  # the same pairs without a GT still carry no evidence
  v2 <- variant_confidence(bad[, c("chrom", "pos", "depth", "alt_depth")])
  expect_true(all(is.na(v2$weight)))
  expect_false(any(v2$confident))
  # a legal pair and an absent AD keep their weights
  ok <- variant_confidence(tibble::tibble(
    chrom = "Chr1", pos = 1:3, depth = c(10, 10, 10),
    alt_depth = c(10, 0, NA), genotype = c("1/1", "0/0", "0/0")
  ))
  expect_true(all(ok$confident))
  expect_equal(ok$alt_fraction[1:2], c(1, 0))
  expect_true(is.na(ok$alt_fraction[3]))
})
