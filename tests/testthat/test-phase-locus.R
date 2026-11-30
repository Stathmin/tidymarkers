phase_vcf <- function() {
  lines <- c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4",
    "1\t100\t.\tA\tG\t.\t.\t.\tGT\t0|1\t0|1\t1|0\t0|1",
    "1\t200\t.\tA\tG\t.\t.\t.\tGT\t1|1\t0|1\t1|1\t0|0",
    "1\t300\t.\tC\tT\t.\t.\t.\tGT\t0|0\t1|1\t0|1\t0|0",
    "1\t400\t.\tG\tA\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t1|1"
  )
  path <- tempfile(fileext = ".vcf")
  writeLines(lines, path)
  path
}

test_that("phased genotypes become distinct local haplotypes", {
  vcf <- phase_vcf()
  phased <- tidymarkers:::phase_read_vcf(vcf)
  lead <- list(chrom = "1", pos = 200L, ref = "A", alt = "G")
  out <- tidymarkers:::phase_haplotypes(
    phased, lead,
    window = 150L, maf = 0, flank = 1000L, jar = NA_character_
  )
  expect_equal(out$phasing$phaser, "beagle")
  expect_equal(out$phasing$n_samples, 4L)
  expect_equal(out$phasing$n_variants, 3L) # pos 400 is outside the window
  expect_true(all(out$haplotypes$pos %in% c(100L, 200L, 300L)))
  expect_true(out$phasing$r2 <= 1)
  freq <- out$haplotypes |>
    dplyr::distinct(.data$haplotype, .data$freq)
  expect_true(sum(freq$freq) <= 1 + 1e-8)
  # the lead SNP itself is one of the returned variant rows and r2 = 1
  expect_equal(out$variants$r2[out$variants$pos == 200L], 1)
})

test_that("haplotypes from two loci do not collide when bound", {
  phased <- tidymarkers:::phase_read_vcf(phase_vcf())
  one <- tidymarkers:::phase_haplotypes(
    phased, list(chrom = "1", pos = 100L, ref = "A", alt = "G"),
    window = 50L, maf = 0, flank = 1000L, jar = NA_character_
  )
  two <- tidymarkers:::phase_haplotypes(
    phased, list(chrom = "1", pos = 200L, ref = "A", alt = "G"),
    window = 50L, maf = 0, flank = 1000L, jar = NA_character_
  )
  expect_false(any(one$haplotypes$haplotype %in% two$haplotypes$haplotype))
  expect_silent(
    tidymarkers:::normalise_haplotypes(rbind(one$haplotypes, two$haplotypes))
  )
})

test_that("missing Beagle falls back to LD tags without haplotypes", {
  vcf <- phase_vcf()
  local_mocked_bindings(
    phase_slice_vcf = function(...) vcf,
    marker_beagle_jar = function(...) stop("no jar here"),
    .package = "tidymarkers"
  )
  out <- marker_phase_locus(
    vcf, data.frame(chrom = "1", pos = 200, ref = "A", alt = "G"),
    flank = 1000, fallback = TRUE
  )
  expect_equal(nrow(out$haplotypes), 0L)
  expect_equal(out$phasing$fallback, "ld_tags")
  expect_match(out$phasing$loss, "no phased haplotypes")
})

test_that("the local phasing path returns the parsed haplotype table", {
  vcf <- phase_vcf()
  local_mocked_bindings(
    phase_slice_vcf = function(...) vcf,
    beagle_phase = function(...) vcf,
    marker_beagle_jar = function(...) "beagle.jar",
    .package = "tidymarkers"
  )
  out <- marker_phase_locus(
    vcf, data.frame(chrom = "1", pos = 200, ref = "A", alt = "G"),
    flank = 1000, window = 150, maf = 0
  )
  expect_s3_class(out$haplotypes, "tbl_df")
  expect_true(nrow(out$haplotypes) > 0L)
  expect_equal(out$phasing$method, "targeted_local")
  expect_equal(out$phasing$flank, 1000L)
})

test_that("the VCF contig is resolved from a caller chromosome name", {
  local_mocked_bindings(
    run = function(...) {
      list(
        status = 0L,
        stdout = "glyma.Wm82.gnm2.Gm01\t56831624\nglyma.Wm82.gnm2.Gm06\t50000000\n"
      )
    },
    .package = "processx"
  )
  expect_identical(
    phase_contig("x.vcf.gz", "Gm06"),
    "glyma.Wm82.gnm2.Gm06"
  )
  expect_identical(phase_contig("x.vcf.gz", "Gm07"), "Gm07")
})

test_that("phased haplotypes carry the caller's chromosome name", {
  vcf <- phase_vcf()
  local_mocked_bindings(
    phase_slice_vcf = function(...) vcf,
    beagle_phase = function(...) vcf,
    marker_beagle_jar = function(...) "beagle.jar",
    .package = "tidymarkers"
  )
  out <- marker_phase_locus(
    vcf, data.frame(chrom = "Gm06", pos = 200, ref = "A", alt = "G"),
    flank = 1000, window = 150, maf = 0
  )
  expect_equal(unique(out$haplotypes$chrom), "Gm06")
})
