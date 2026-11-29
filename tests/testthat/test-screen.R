# The cheap target screen: promising / doomed, and the linked-variant forgiveness.

clean_genome <- function(seed = 1L, n = 400L) {
  withr::with_seed(seed, {
    w <- paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
    Biostrings::DNAStringSet(c(Chr1 = w))
  })
}

test_that("screen_snp_targets returns the canonical placement score", {
  genome <- clean_genome()
  s <- as.character(genome[["Chr1"]])
  ref <- substr(s, 200L, 200L)
  vt <- tibble::tibble(chrom = "Chr1", pos = 200L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L])
  sc <- screen_snp_targets(vt, genome, lengths = 20:27, strands = c("+", "-"))
  expect_equal(nrow(sc), 1L)
  expect_equal(sc$n_tried, 16L)
  expect_match(sc$score, "^[0-9]+/16$")
  expect_true(sc$verdict %in% c("promising", "doomed"))
  expect_s3_class(plot_snp_screen(sc), "ggplot")
})

test_that("a GC desert (AT-only) is doomed", {
  s <- paste(rep(c("A", "T"), 200L), collapse = "")
  genome <- Biostrings::DNAStringSet(c(Chr1 = s))
  vt <- tibble::tibble(chrom = "Chr1", pos = 200L, ref = substr(s, 200L, 200L), alt = "C")
  sc <- screen_snp_targets(vt, genome)
  expect_equal(sc$verdict, "doomed")
  expect_equal(sc$n_ok, 0L)
})

test_that("a linked 3' variant is forgiven, an unlinked one is not", {
  genome <- clean_genome(seed = 5L)
  s <- as.character(genome[["Chr1"]])
  at <- function(p) {
    b <- substr(s, p, p)
    setdiff(c("A", "C", "G", "T"), b)[1L]
  }
  vt <- tibble::tibble(
    chrom = "Chr1", pos = c(200L, 199L, 201L),
    ref = c(substr(s, 200L, 200L), substr(s, 199L, 199L), substr(s, 201L, 201L)),
    alt = c(at(200L), at(199L), at(201L))
  )
  hard <- screen_snp_targets(vt, genome)
  hard_t <- hard[hard$pos == 200L, ]
  # neighbours sit in both strands' 3' windows -> some placements fail on var_3p
  expect_match(hard_t$reasons, "var_3p")

  linked <- tibble::tibble(target = 200L, linked = c(199L, 201L))
  soft <- screen_snp_targets(vt, genome, linked = linked)
  soft_t <- soft[soft$pos == 200L, ]
  expect_false(grepl("var_3p", soft_t$reasons))
  expect_gte(soft_t$n_ok, hard_t$n_ok)
})

test_that("an A/T (complementary) SNP is designable, not skipped", {
  genome <- clean_genome(seed = 9L)
  s <- as.character(genome[["Chr1"]])
  ref <- substr(s, 100L, 100L)
  comp <- as.character(Biostrings::complement(Biostrings::DNAString(ref))) # A<->T, C<->G
  vt <- tibble::tibble(chrom = "Chr1", pos = 100L, ref = ref, alt = comp)
  sc <- screen_snp_targets(vt, genome)
  # a 3' base separates A/T (the wrong-template mismatch is a strong same-base
  # pair), so the site gets the full placement set - same as any other SNP
  expect_equal(sc$class, "biallelic")
  expect_equal(sc$n_tried, 16L)
  expect_match(sc$score, "^[0-9]+/16$")
})

test_that("a multi-allelic site is promising when one degenerate primer covers it", {
  genome <- clean_genome(seed = 9L)
  s <- as.character(genome[["Chr1"]])
  # a REF A site with two SNP ALTs: a degenerate 3'-terminal base (K = G/T)
  # excludes REF - the Ensembl allele shape
  i <- which(strsplit(s, "")[[1L]] == "A")[1L]
  vt <- tibble::tibble(chrom = "Chr1", pos = i, ref_genome = list(c("A", "T", "G")))
  sc <- screen_snp_targets(vt, genome)
  expect_equal(sc$class, "degenerate")
  expect_gt(sc$n_ok, 0L)
  expect_equal(sc$verdict, "promising")
})

test_that("the screen refuses a fractional placement before the window is read", {
  genome <- clean_genome(seed = 3L)
  s <- as.character(genome[["Chr1"]])
  vt <- tibble::tibble(chrom = "Chr1", pos = 200L, ref = substr(s, 200L, 200L), alt = "A")
  # fractional lengths/clean_3p used to shift the window and abort as `start`/`end`
  expect_error(screen_snp_targets(vt, genome, lengths = 20.9), "whole numbers of nucleotides")
  expect_error(screen_snp_targets(vt, genome, lengths = c(20L, Inf)), "whole numbers of nucleotides")
  expect_error(screen_snp_targets(vt, genome, clean_3p = 4.9), "`clean_3p`.*whole number")
  expect_error(screen_snp_targets(vt, genome, clean_3p = 0.5), "`clean_3p`.*whole number")
  # a fractional hotzone silently tolerated one variant fewer
  expect_error(screen_snp_targets(vt, genome, hotzone = 7.9), "`hotzone`.*whole number")
  expect_error(screen_snp_targets(vt, genome, hotzone = -1), "`hotzone`.*whole number")
  expect_equal(nrow(screen_snp_targets(vt, genome, lengths = 20L, clean_3p = 5L, hotzone = 8L)), 1L)
})

test_that("a target with no allele or no base is refused, not dropped", {
  # `nchar(NA)` is NA, so `which(is_snp)` dropped the row and the screen returned
  # a 0x0 table: "no SNP here" for a table it never read (ADR 0123).
  genome <- clean_genome(seed = 5L)
  s <- as.character(genome[["Chr1"]])
  vt <- tibble::tibble(chrom = "Chr1", pos = 200L, ref = substr(s, 200L, 200L), alt = "A")
  expect_error(screen_snp_targets(transform(vt, pos = NA_integer_), genome), "positive whole number")
  expect_error(screen_snp_targets(transform(vt, pos = 200.5), genome), "positive whole number")
  expect_error(screen_snp_targets(transform(vt, chrom = NA_character_), genome), "no `chrom`")
  expect_error(screen_snp_targets(transform(vt, chrom = ""), genome), "no `chrom`")
  expect_error(screen_snp_targets(transform(vt, ref = NA_character_), genome), "no `ref`")
  expect_error(screen_snp_targets(transform(vt, alt = ""), genome), "no `alt`")
  # a numeric spelling of the base is read, not refused
  expect_equal(nrow(screen_snp_targets(transform(vt, pos = "200"), genome)), 1L)
})

test_that("the screen names a chromosome its genome does not have", {
  # a bare DNAStringSet indexed by a missing name answers NULL, and the S4
  # dispatcher's `subseq(NULL)` message named no argument (ADR 0123).
  genome <- clean_genome(seed = 7L)
  expect_error(genome_seq(genome, "Chr9", 1L, 10L), "Unknown sequence: Chr9")
  variants <- tibble::tibble(chrom = "Chr9", pos = 200L, ref = "A", alt = "G")
  expect_error(screen_snp_targets(variants, genome), "Unknown sequence: Chr9")
})

test_that("the screen's strand selector is one or both of the two names", {
  # the crossing labelled an unknown spelling as a strand and the geometry took
  # the minus branch, so the screen reported a strand it never designed
  variants <- tibble::tibble(chrom = "Chr1", pos = 300L)
  for (bad in list("x", NA_character_, character(0), c("+", "x"))) {
    expect_error(
      screen_snp_targets(variants, NULL, strands = bad),
      "`strands` must be one or more of \"\\+\" and \"\\-\""
    )
  }
})

test_that("a screen with no target SNP still answers its documented columns", {
  genome <- clean_genome(seed = 9L)
  columns <- c(
    "id", "chrom", "pos", "ref", "alt", "class", "n_tried", "n_ok",
    "score", "verdict", "reasons"
  )
  indel <- tibble::tibble(chrom = "Chr1", pos = 200L, ref = "A", alt = "AA")
  # an indel-only table and an empty table both bound no SNP row; the answer is
  # an empty screen, not a 0x0 table (ADR 0153, ZV204)
  for (vt in list(indel, indel[0L, ])) {
    sc <- expect_no_warning(screen_snp_targets(vt, genome))
    expect_named(sc, columns)
    expect_equal(nrow(sc), 0L)
    expect_type(sc$verdict, "character")
    expect_equal(nrow(dplyr::filter(sc, .data$verdict == "promising")), 0L)
  }
})

test_that("a screen that binds one empty chromosome keeps the full schema", {
  s <- as.character(clean_genome(seed = 11L)[["Chr1"]])
  genome <- Biostrings::DNAStringSet(c(Chr1 = s, Chr2 = s))
  ref <- substr(s, 200L, 200L)
  vt <- tibble::tibble(
    chrom = c("Chr1", "Chr2"), pos = c(200L, 200L),
    ref = c(ref, "A"), alt = c(setdiff(c("A", "C", "G", "T"), ref)[1L], "AA")
  )
  # Chr1 bounds a SNP and Chr2 bounds none; the inner empty branch must keep
  # its columns for list_rbind() to bind the two (ADR 0153, ZV204)
  sc <- screen_snp_targets(vt, genome)
  expect_equal(nrow(sc), 1L)
  expect_equal(sc$chrom, "Chr1")
  expect_named(
    sc,
    c(
      "id", "chrom", "pos", "ref", "alt", "class", "n_tried", "n_ok",
      "score", "verdict", "reasons"
    )
  )
})
