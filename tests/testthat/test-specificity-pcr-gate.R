# The selection gate is mismatch-tolerant and indexed, not an exact-only count.
# A middle mismatch can still amplify, so a pair with a second tolerated product
# must fail even when both primer sites are exact in the target.

gate_f <- "ACGTTGCAAGTCCTAGGATC"
gate_r <- "TGGCATCCGATTCAGGTAGC"
gate_rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(gate_r)))

# one amplicon of 20 + 40 + 20 = 80 bp, inside the 50-150 KASP window
gate_chr <- function(f_site = gate_f, middle = strrep("T", 40L)) {
  paste0(strrep("A", 30L), f_site, middle, gate_rc, strrep("C", 30L))
}

gate_sub <- function(primer, pos, base) {
  out <- primer
  substr(out, pos, pos) <- base
  out
}

test_that("pcr_gate passes one tolerated in-window product covering the target", {
  genome <- Biostrings::DNAStringSet(c(chr1 = gate_chr()))
  gate <- pcr_gate(gate_f, gate_r, genome, target = list(chrom = "chr1", pos = 50L))
  expect_true(gate$passed)
  expect_equal(gate$n_tolerated, 1L)
  expect_equal(gate$n_near_off, 0L)
  expect_equal(gate$on_chrom, "chr1")
  expect_equal(gate$on_start, 31L)
  expect_equal(gate$on_end, 110L)
  expect_equal(gate$on_score, 0)
  expect_equal(gate$off_score, Inf)
  expect_equal(gate$margin, Inf)
})

test_that("pcr_gate rejects a second tolerated product from a middle mismatch", {
  # one middle mismatch (position 10, outside seed and 3' window) still amplifies
  f_mm <- gate_sub(gate_f, 10L, "A")
  genome <- Biostrings::DNAStringSet(c(chr1 = gate_chr(), chr2 = gate_chr(f_mm)))
  gate <- pcr_gate(gate_f, gate_r, genome, target = list(chrom = "chr1", pos = 50L))
  expect_false(gate$passed)
  expect_equal(gate$reason, "a second tolerated product is in the amplicon window")
  expect_equal(gate$n_tolerated, 2L)
  expect_equal(gate$n_near_off, 0L)
  expect_gt(gate$off_score, gate$on_score)
  # the old exact-only gate saw one product and passed this pair
  expect_false(pair_screen_ok(genome, gate_f, gate_r, target = list(chrom = "chr1", pos = 50L)))
  expect_true(pair_screen_ok(Biostrings::DNAStringSet(c(chr1 = gate_chr())), gate_f, gate_r))
})

test_that("pcr_gate reports a radius-2 double mismatch as near, not tolerated", {
  # positions 8 and 12: two mismatches exceed the pcr cap of one
  f_mm2 <- gate_sub(gate_sub(gate_f, 8L, "T"), 12L, "A")
  genome <- Biostrings::DNAStringSet(c(chr1 = gate_chr(), chr2 = gate_chr(f_mm2)))
  target <- list(chrom = "chr1", pos = 50L)
  at1 <- pcr_gate(gate_f, gate_r, genome, radius = 1L, target = target)
  at2 <- pcr_gate(gate_f, gate_r, genome, radius = 2L, target = target)
  expect_true(at1$passed)
  expect_equal(at1$n_near_off, 0L)
  expect_true(at2$passed)
  expect_equal(at2$n_tolerated, 1L)
  expect_equal(at2$n_near_off, 1L)
  expect_true(is.finite(at2$off_score))
  expect_gt(at2$margin, 0)
})

test_that("pcr_gate fails on a 3'-terminal mismatch in the target product", {
  f_term <- gate_sub(gate_f, nchar(gate_f), "A")
  genome <- Biostrings::DNAStringSet(c(chr1 = gate_chr(f_term)))
  gate <- pcr_gate(gate_f, gate_r, genome, target = list(chrom = "chr1", pos = 50L))
  expect_false(gate$passed)
  expect_equal(gate$reason, "no tolerated product covers the target")
})

test_that("pcr_gate ignores products outside the amplicon window", {
  genome <- Biostrings::DNAStringSet(c(chr1 = gate_chr(middle = "")))
  gate <- pcr_gate(gate_f, gate_r, genome, target = list(chrom = "chr1", pos = 45L))
  expect_false(gate$passed)
  expect_equal(gate$reason, "no product in the amplicon window")
  expect_equal(gate$n_products, 1L)
  expect_equal(gate$n_in_range, 0L)
})

test_that("pcr_gate refuses a radius outside the indexed gate range", {
  genome <- Biostrings::DNAStringSet(c(chr1 = gate_chr()))
  expect_error(pcr_gate(gate_f, gate_r, genome, radius = 0L), "radius")
  expect_error(pcr_gate(gate_f, gate_r, genome, radius = 3L), "radius 1-2")
})

test_that("a pooled scan drops products wider than `product_range` and nothing else", {
  # three tandem copies put the forward and reverse sites on both strands 80 bp
  # apart and 240 bp apart; the wide pairing is never an amplicon
  genome <- Biostrings::DNAStringSet(c(chr1 = paste(rep(gate_chr(), 3L), collapse = "")))
  pair <- list(P = c(F = gate_f, R = gate_r))
  wide <- in_silico_pcr_pool(pair, genome)[[1L]]
  narrow <- in_silico_pcr_pool(pair, genome, product_range = c(50L, 150L))[[1L]]
  expect_gt(nrow(wide), nrow(narrow))
  expect_true(all(narrow$width <= 150L))
  expect_equal(
    narrow[c("chrom", "start", "end", "width")],
    wide[wide$width <= 150L, c("chrom", "start", "end", "width")]
  )
})

test_that("a hit-capped pool answers off-target before building products", {
  skip_if_not_installed("Rbowtie")
  # three tandem copies: both primers have more hits on chr1 than the cap
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", paste(rep(gate_chr(), 3L), collapse = "")), fa)
  genome <- marker_genome(fa)
  genome$bowtie_index <- marker_bowtie_index(
    genome,
    basename = fs::path(withr::local_tempdir(), "bw"), threads = 1L
  )
  pair <- list(P = c(F = gate_f, R = gate_r))
  uncapped <- in_silico_pcr_pool(pair, genome)[[1L]]
  capped <- in_silico_pcr_pool(pair, genome, max_hits = 2L)[[1L]]
  expect_false(isTRUE(attr(uncapped, "capped")))
  expect_gt(nrow(uncapped), 0L)
  expect_true(isTRUE(attr(capped, "capped")))
  expect_equal(nrow(capped), 0L)
  # the sequence path reports every hit, so a cap cannot be honoured there
  expect_error(
    in_silico_pcr_pool(
      pair, Biostrings::DNAStringSet(c(chr1 = gate_chr())),
      max_hits = 2L
    ),
    "bowtie index"
  )
})
