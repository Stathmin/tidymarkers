test_that("chromosome names sort naturally, not by locale or ASCII", {
  chroms <- c(
    "20", "1", "10", "2",
    paste0("Chr", c(10, 2, 1, 3, 4, 5, 6, 7, 8, 9)),
    "X", "ChrM", "ChrC", "NW_10", "NW_2", "scaffold10", "scaffold2"
  )
  expected <- c(
    "1", "2", "10", "20",
    paste0("Chr", 1:10),
    "ChrC", "ChrM", "X",
    "NW_2", "NW_10", "scaffold2", "scaffold10"
  )
  expect_identical(tidymarkers:::chromosome_levels(chroms), expected)
  expect_identical(levels(tidymarkers:::chromosome_factor(chroms)), expected)
  expect_identical(
    tidymarkers:::chromosome_levels(c("Chr3", "chr1", "Chr10", "Chr2")),
    c("chr1", "Chr2", "Chr3", "Chr10")
  )
  expect_identical(
    tidymarkers:::chromosome_levels(c("chr3", "Chr3")),
    c("Chr3", "chr3")
  )
  expect_identical(
    tidymarkers:::chromosome_levels(c("chrUn", "chr2A", "chr1D", "chr1A", "chr1B")),
    c("chr1A", "chr1B", "chr1D", "chr2A", "chrUn")
  )
  expect_identical(
    tidymarkers:::chromosome_order(c("10", "2", "1")), c(3L, 2L, 1L)
  )
})

test_that("ideogram facets use natural chromosome order", {
  chroms <- c("20", "1", "10", "2", paste0("Chr", 1:10), "X", "ChrM", "ChrC")
  bars <- tibble::tibble(
    chrom = rev(chroms),
    length = rep(1000, length(chroms))
  )
  dat <- list(
    bars = bars,
    hits = tibble::tibble(
      primer = "COM", chrom = "1", pos = 400L, signal = "COM"
    ),
    products = tibble::tibble(
      start = integer(), end = integer(), signal = character(),
      chrom = character()
    )
  )
  assay <- list(
    ideogram = dat,
    snp = tibble::tibble(chrom = "1", pos = 400L, ref = "A", alt = "G")
  )
  p <- tidymarkers:::assay_ideogram(assay, assay$snp)
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_identical(
    as.character(built$layout$layout$chrom),
    tidymarkers:::chromosome_levels(chroms)
  )

  marker <- list(snp = tibble::tibble(chrom = "1", pos = 400L))
  hits <- tibble::tibble(chrom = c("20", "2", "10"), pos = c(10, 20, 30))
  products <- tibble::tibble(
    chrom = c("Chr10", "Chr2"), start = c(1, 2), end = c(5, 6)
  )
  derived <- tidymarkers:::marker_derived_ideogram_bars(marker, hits, products)
  expect_identical(
    derived$chrom,
    c("1", "2", "10", "20", "Chr2", "Chr10")
  )
})
