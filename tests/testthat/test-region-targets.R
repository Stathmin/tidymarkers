# The system layer searches the whole declared region and every chromosome it
# names.  A region may hold several intervals (a homoeolog set is 4A/4B/4D), a
# reference-allele row is skipped rather than becoming a target, and an empty
# region is refused by name (ADR 0230).

test_that("several ranges over several chromosomes yield targets from every range", {
  genome <- Biostrings::DNAStringSet(c(
    chr1 = strrep("ACGT", 40L),
    chr2 = strrep("ACGT", 40L),
    chr3 = strrep("ACGT", 40L)
  ))
  haps <- tibble::tibble(
    haplotype = c("H1", "H1", "H2", "H2", "H3", "H3"),
    freq = c(0.5, 0.5, 0.3, 0.3, 0.2, 0.2),
    chrom = c("chr1", "chr1", "chr2", "chr2", "chr3", "chr3"),
    pos = c(20L, 40L, 20L, 40L, 20L, 40L),
    ref = c("A", "C", "G", "T", "C", "A"),
    # the first row of every pair is the reference allele: ref == alt
    alt = c("A", "G", "G", "A", "C", "T")
  )
  region <- data.frame(
    chrom = c("chr1", "chr2", "chr3"),
    start = c(10L, 10L, 10L),
    end = c(60L, 60L, 60L),
    stringsAsFactors = FALSE
  )
  plan <- marker_plan(genome, region = region) +
    marker_context(haplotypes = haps) +
    marker_tech(schemes = "kasp")

  reg <- plan$region
  expect_equal(nrow(reg), 3L)
  expect_setequal(reg$chrom, c("chr1", "chr2", "chr3"))
  expect_output(print(plan), "region: chr1:10-60, chr2:10-60, chr3:10-60")

  tg <- region_targets(plan)
  # one non-reference target per chromosome: the ref == alt row is not a target
  expect_equal(nrow(tg), 3L)
  expect_setequal(tg$chrom, c("chr1", "chr2", "chr3"))
  expect_setequal(tg$pos, 40L)
  expect_true(all(tg$type == "region"))
  expect_false(any(tg$ref == tg$alt))

  # marker_solve sweeps every range, not the first chromosome only
  cache <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(tg))) {
    assign(
      paste(target_key(tg[i, , drop = FALSE]), "kasp", "", sep = "||"),
      marker_doomed("test", "as", tg[i, , drop = FALSE], NULL),
      envir = cache
    )
  }
  solved <- marker_solve(plan, cache = cache, progress = FALSE)
  expect_setequal(solved$report$chrom, c("chr1", "chr2", "chr3"))
})

test_that("a region with no variant aborts with a named reason", {
  genome <- Biostrings::DNAStringSet(c(chr1 = strrep("ACGT", 40L)))
  variants <- tibble::tibble(
    chrom = "chr1", pos = 20L, ref = "A", alt = "G"
  )
  plan <- marker_plan(
    genome,
    region = data.frame(chrom = "chr1", start = 100L, end = 120L)
  ) + marker_context(variants = variants)
  expect_error(
    region_targets(plan),
    class = "marker_region_empty"
  )
  expect_error(region_targets(plan), "No variant")
})

test_that("design_system builds a target per allele across chr4A/chr4B/chr4D", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  seq <- Biostrings::readDNAStringSet(fa)[[1L]]
  genome <- Biostrings::DNAStringSet(list(chr4A = seq, chr4B = seq, chr4D = seq))
  alleles <- tibble::tibble(
    allele = c("ref", "a", "b", "d"),
    chrom = c("chr4A", "chr4A", "chr4B", "chr4D"),
    pos = c(2844L, 2844L, 2844L, 2844L),
    ref = c("T", "T", "T", "T"),
    alt = c("T", "C", "G", "A")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_s3_class(sys, "marker_system")
  expect_equal(nrow(sys$system), 4L)
  expect_equal(sum(sys$system$role == "alt"), 3L)
  expect_setequal(
    sys$system$chrom[sys$system$role == "alt"],
    c("chr4A", "chr4B", "chr4D")
  )
  expect_setequal(names(sys$markers), paste0(c("a", "b", "d"), "|kasp"))
  # the alleles on another chromosome cannot be an offset in a target's own
  # window; they are recorded, not silently turned into wrong offsets
  expect_true(nrow(sys$avoid_skipped) > 0L)
  expect_true(all(c("chr4B", "chr4D") %in% sys$avoid_skipped$chrom))
})

test_that("design_system passes the region into the solve plan", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  # the allele sites plus one extra variant inside the same declared region
  haps <- tibble::tibble(
    haplotype = c("ref", "alt", "extra"),
    freq = c(0.5, 0.3, 0.2),
    chrom = "Chr4",
    pos = c(2844L, 2844L, 2850L),
    ref = c("T", "T", "A"),
    alt = c("T", "C", "G")
  )
  alleles <- tibble::tibble(
    allele = c("ref", "alt"),
    chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  region <- data.frame(chrom = "Chr4", start = 2800L, end = 2900L)
  plan <- marker_plan(genome, region = region) +
    marker_context(haplotypes = haps)
  sys <- design_system(
    alleles,
    context = plan,
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  # the allele sites are a subset of the region's candidates: the extra variant
  # is designed too, and reported, not dropped
  expect_equal(nrow(sys$region_results), 1L)
  expect_equal(sys$region_results$pos, 2850L)
})
