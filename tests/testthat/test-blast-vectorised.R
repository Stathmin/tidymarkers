# =============================================================================
#  T15: the rBLAST alignment table is parsed in one vectorised pass
# =============================================================================
#  The old row loop (kept here as the reference) converts columns with
#  suppressWarnings(as.integer()) per row and appends c(old, IRanges) per hit.
#  The vectorised parser must produce IRanges identical to that loop on the same
#  table, including minus-strand rows, seed patterns, out-of-chrom rows and NAs.

old_blast_loop <- function(bl, patterns, ids, seeds, chroms) {
  out <- stats::setNames(
    lapply(patterns, function(p) stats::setNames(vector("list", length(chroms)), chroms)),
    patterns
  )
  for (i in seq_len(nrow(bl))) {
    id <- as.character(bl$qseqid[[i]])
    k <- match(id, ids)
    if (is.na(k)) next
    pattern <- patterns[[k]]
    len <- suppressWarnings(as.integer(bl$length[[i]]))
    mism <- suppressWarnings(as.integer(bl$mismatch[[i]]))
    gaps <- suppressWarnings(as.integer(bl$gapopen[[i]]))
    qs <- suppressWarnings(as.integer(bl$qstart[[i]]))
    qe <- suppressWarnings(as.integer(bl$qend[[i]]))
    a <- suppressWarnings(as.integer(bl$sstart[[i]]))
    b <- suppressWarnings(as.integer(bl$send[[i]]))
    if (anyNA(c(len, mism, gaps, qs, qe, a, b))) next
    if (mism != 0L || gaps != 0L || len != nchar(pattern) || qs != 1L || qe != nchar(pattern)) next
    if (!pattern %in% seeds && a > b) next
    chrom <- as.character(bl$sseqid[[i]])
    if (!chrom %in% chroms) next
    out[[pattern]][[chrom]] <- c(
      out[[pattern]][[chrom]], IRanges::IRanges(min(a, b), max(a, b))
    )
  }
  for (p in patterns) {
    for (chrom in chroms) {
      r <- out[[p]][[chrom]]
      out[[p]][[chrom]] <- if (length(r)) IRanges::reduce(do.call(c, r)) else IRanges::IRanges()
    }
  }
  out
}

test_that("the vectorised BLAST parser matches the old loop row for row", {
  patterns <- c("AAAAAAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCCCCCC", "GGGGGGGGGGGGGGGGGGGG")
  ids <- paste0("p", seq_along(patterns))
  seeds <- patterns[[2L]]
  chroms <- c("Chr1", "Chr2")
  bl <- tibble::tibble(
    qseqid = c("p1", "p1", "p1", "p2", "p2", "p3", "p1", "p9", "p2"),
    sseqid = c("Chr1", "Chr1", "Chr2", "Chr1", "ChrX", "Chr2", "Chr1", "Chr1", "Chr2"),
    length = c(20L, 20L, 20L, 20L, 20L, 20L, 20L, 20L, 20L),
    mismatch = c(0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L),
    gapopen = c(0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L),
    qstart = c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L),
    qend = c(20L, 20L, 20L, 20L, 20L, 20L, 20L, 20L, 20L),
    # row 1 plus, row 2 overlapping plus, row 3 minus-strand non-seed (skipped),
    # row 4 minus-strand for a seed pattern (kept), row 5 out of chrom,
    # row 6 minus-strand for p3 (skipped), row 7 NAs (skipped), row 8 unknown id
    sstart = c(100L, 105L, 69L, 80L, 10L, 40L, NA_integer_, 1L, 200L),
    send = c(119L, 124L, 50L, 61L, 29L, 21L, 19L, 20L, 181L)
  )
  ref <- old_blast_loop(bl, patterns, ids, seeds, chroms)
  got <- tidymarkers:::screen_blast_sites(bl, patterns, ids, seeds, chroms)
  expect_identical(got, ref)
  # sanity: the kept seed minus-strand row is 61-80, the overlapping plus rows
  # reduce to 100-124, and nothing landed on ChrX
  expect_equal(IRanges::start(got[[patterns[[2L]]]][["Chr1"]]), 61L)
  expect_equal(IRanges::end(got[[patterns[[2L]]]][["Chr2"]]), 200L)
  expect_equal(IRanges::start(got[[patterns[[1L]]]][["Chr1"]]), 100L)
  expect_equal(IRanges::end(got[[patterns[[1L]]]][["Chr1"]]), 124L)
  expect_length(got[[patterns[[1L]]]][["Chr2"]], 0L)
})
