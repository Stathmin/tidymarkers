# T16: mismatch-tolerant sites and products (primer-BLAST model)

align_tbl <- function(qseqid, sseqid, qstart, qend, sstart, send, mismatch,
                      gapopen = 0L, qseq = NULL, sseq = NULL, length = NULL) {
  tibble::tibble(
    qseqid = qseqid, sseqid = sseqid, length = length %||% (qend - qstart + 1L),
    mismatch = mismatch, gapopen = gapopen, qstart = qstart, qend = qend,
    sstart = sstart, send = send,
    qseq = qseq %||% rep(NA_character_, length(qseqid)),
    sseq = sseq %||% rep(NA_character_, length(qseqid))
  )
}

test_that("a body SNP is a body site, a seed SNP is a seed site, gapped is separate", {
  p <- "AACCGGTTAACCGGTTAACC" # 20 nt
  ids <- "p1"
  body_q <- "AACCGGTTAACCGGTTAACA" # mismatch at 20? use position 5
  body_q <- paste0("A", substr(p, 2, 19), substr(p, 20, 20))
  # body mismatch at position 5 (outside last 15 nt = positions 6..20? use pos 3)
  body_q <- paste0(substr(p, 1, 2), "T", substr(p, 4, 20))
  seed_q <- paste0(substr(p, 1, 19), "A") # mismatch at pos 20 = 3' seed
  bl <- align_tbl(
    qseqid = c("p1", "p1", "p1", "p1", "p1"),
    sseqid = c("Chr1", "Chr1", "Chr1", "Chr1", "Chr1"),
    qstart = rep(1L, 5), qend = rep(20L, 5),
    sstart = c(100L, 200L, 300L, 400L, 500L),
    send = c(119L, 219L, 319L, 419L, 519L),
    mismatch = c(1L, 1L, 0L, 1L, 1L),
    gapopen = c(0L, 0L, 0L, 1L, 0L),
    qseq = c(body_q, seed_q, p, p, body_q),
    sseq = c(p, p, p, p, p)
  )
  sites <- tidymarkers:::screen_blast_alignments(bl, p, ids, "Chr1")
  # gapped alignment (row 4) is not a substitution site
  expect_equal(nrow(sites), 4L)
  expect_equal(sites$class[sites$start == 100L], "body")
  expect_equal(sites$class[sites$start == 200L], "seed")
  expect_equal(sites$class[sites$start == 300L], "exact")
  # overlapping HSPs at one locus deduplicate keeping fewest mismatches
  dup <- align_tbl(
    qseqid = c("p1", "p1"), sseqid = c("Chr1", "Chr1"),
    qstart = c(1L, 1L), qend = c(20L, 20L),
    sstart = c(100L, 100L), send = c(119L, 119L),
    mismatch = c(1L, 0L), qseq = c(body_q, p), sseq = c(p, p)
  )
  got <- tidymarkers:::screen_blast_alignments(dup, p, ids, "Chr1")
  expect_equal(nrow(got), 1L)
  expect_equal(got$class, "exact")
})

test_that("a body-mismatch primer still makes a tolerant product", {
  genome_seq <- paste0(
    "AACCGGTTAACCGGTT", "A", "CCGGTTAACCGGTTAACC", "TTTTTTTTTT",
    "GGTTAACCGGTTAACCGG", "A", "ACCGGTTAACCGGTT"
  )
  # forward primer at start (20 nt) and reverse primer rc at position 44..63
  f <- substr(genome_seq, 1L, 20L)
  r_site <- substr(genome_seq, 44L, 63L)
  r <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(r_site)))
  fh <- tibble::tibble(
    chrom = "Chr1", start = 1L, end = 20L, n_mismatch = 1L,
    mismatch_positions = list(5L), three_prime_mismatch = 0L,
    seed_mismatch = 0L, terminal_mismatch = 0L, three_prime_terminal = FALSE,
    penalty = 1
  )
  rh <- tibble::tibble(
    chrom = "Chr1", start = 44L, end = 63L, n_mismatch = 0L,
    mismatch_positions = list(integer()), three_prime_mismatch = 0L,
    seed_mismatch = 0L, terminal_mismatch = 0L, three_prime_terminal = FALSE,
    penalty = 0
  )
  out <- tidymarkers:::pcr_products_from_hits(
    fh, rh, "Chr1", f, r
  )
  expect_equal(nrow(out), 1L)
  expect_equal(out$n_mismatch, 1L)
  expect_equal(out$width, 63L)
  expect_equal(out$seed_mismatch, 0L)
})
