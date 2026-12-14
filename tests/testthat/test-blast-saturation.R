# =============================================================================
#  B: the cap is per query over SUBJECT SEQUENCES, not over HSP rows
# =============================================================================
#  blastn -max_target_seqs limits the number of subject sequences reported per
#  query.  Counting HSP rows (qseqid rows) flags every primer as saturated on a
#  22-sequence genome once tolerant HSPs are kept.  A query is capped only when
#  it reaches the limit in DISTINCT subjects.

test_that("many HSPs on few subjects are not a saturated query", {
  bl <- tibble::tibble(
    qseqid = rep("p1", 500L),
    sseqid = rep(paste0("chr", seq_len(21L)), length.out = 500L)
  )
  expect_identical(tidymarkers:::screen_blast_saturated_queries(bl, 500L), character())
  # 22 subjects (21 chromosomes + chrUn), thousands of HSP rows: still not capped
  bl2 <- tibble::tibble(
    qseqid = rep("p1", 5000L),
    sseqid = rep(c(paste0("chr", seq_len(21L)), "chrUn"), length.out = 5000L)
  )
  expect_identical(tidymarkers:::screen_blast_saturated_queries(bl2, 500L), character())
})

test_that("a query that reaches the subject cap is flagged", {
  bl <- tibble::tibble(
    qseqid = c(rep("p1", 500L), rep("p2", 3L)),
    sseqid = c(paste0("s", seq_len(500L)), "s1", "s2", "s3")
  )
  expect_identical(tidymarkers:::screen_blast_saturated_queries(bl, 500L), "p1")
  small <- tibble::tibble(
    qseqid = c("p1", "p1", "p1", "p2"),
    sseqid = c("a", "b", "c", "a")
  )
  expect_identical(tidymarkers:::screen_blast_saturated_queries(small, 3L), "p1")
  expect_identical(tidymarkers:::screen_blast_saturated_queries(small, 4L), character())
})
