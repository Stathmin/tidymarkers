# ADR 0231 / wave 2026-12-13 item 3: the range reader must answer one genome the
# same way whatever chunk size it is given.  A single chromosome is not the
# claim: every chromosome, every boundary, the off-target hit set and the
# in-silico PCR product table, compared byte for byte.

# A genome wider than the smallest chunk on every chromosome it can split, so a
# 1 Mb read really crosses a boundary; 5 Mb and 50 Mb are single-pass controls.
range_fixture <- function() {
  withr::local_seed(20261213)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
  # fixed, non-degenerate primers: one perfect site, one off-target copy and one
  # site whose forward hit straddles the 1 Mb window boundary
  f <- "ACGTTGCAAGTCCTGACTGA"
  r <- "TGCAGATCGTTAGCAGTCCA"
  r_hit <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(r)))
  place <- function(x, at, what) {
    substr(x, at, at + nchar(what) - 1L) <- what
    x
  }
  chr1 <- rand(1200000L)
  chr1 <- place(chr1, 100000L, f)
  chr1 <- place(chr1, 100180L, r_hit)
  chr1 <- place(chr1, 999990L, f) # forward hit crosses 1,000,000
  chr1 <- place(chr1, 1000180L, r_hit)
  chr2 <- rand(700000L)
  chr2 <- place(chr2, 500000L, f) # off-target product on a second chromosome
  chr2 <- place(chr2, 500400L, r_hit)
  chr3 <- rand(2500000L)
  chr3 <- place(chr3, 1500000L, f)
  list(
    genome = Biostrings::DNAStringSet(c(Chr1 = chr1, Chr2 = chr2, Chr3 = chr3)),
    f = f, r = r
  )
}

test_that("range reads answer the whole genome identically at 1, 5 and 50 Mb", {
  fx <- range_fixture()
  run <- function(chunk) {
    withr::local_options(tidymarkers.genome_scan_chunk = chunk)
    raw <- tidymarkers:::pattern_hits_batch(fx$f, fx$genome, 0L)[[fx$f]]
    hits <- do.call(rbind, lapply(names(raw), function(nm) {
      d <- as.data.frame(raw[[nm]])
      if (!nrow(d)) {
        return(NULL)
      }
      data.frame(chrom = nm, start = d$start, width = d$width)
    }))
    products <- in_silico_pcr(fx$f, fx$r, fx$genome)
    list(
      hits = hits[order(hits$chrom, hits$start), , drop = FALSE],
      products = as.data.frame(products[order(
        products$chrom, products$start, products$end
      ), , drop = FALSE])
    )
  }
  one <- run(1e6L)
  five <- run(5e6L)
  fifty <- run(5e7L)

  # byte for byte, not "same rows": the serialised answers must be identical
  expect_identical(serialize(one$hits, NULL), serialize(five$hits, NULL))
  expect_identical(serialize(one$hits, NULL), serialize(fifty$hits, NULL))
  expect_identical(serialize(one$products, NULL), serialize(five$products, NULL))
  expect_identical(serialize(one$products, NULL), serialize(fifty$products, NULL))

  # the fixture is not vacuous: every chromosome answers, and the boundary hit
  # is present at every chunk size
  for (got in list(one, five, fifty)) {
    expect_setequal(unique(got$hits$chrom), c("Chr1", "Chr2", "Chr3"))
    expect_true(any(got$hits$chrom == "Chr1" & got$hits$start == 999990L))
    expect_equal(nrow(got$products), 4L)
  }
})
