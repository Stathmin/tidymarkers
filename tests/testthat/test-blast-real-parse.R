# =============================================================================
#  T19 fix: the real blastn report must parse the same as rBLAST::predict
# =============================================================================

test_that("screen_blast_query parses the real blastn report like rBLAST::predict", {
  skip_if(!has_blast(), "NCBI BLAST+ not installed")
  skip_if_not_installed("rBLAST")
  primer <- "ACGTTGCAACGTTGCAACGT"
  body <- primer
  substr(body, 10L, 10L) <- if (substr(body, 10L, 10L) == "A") "C" else "A"
  seq <- paste0(
    strrep("T", 40L), primer, strrep("A", 60L),
    body, strrep("A", 60L),
    as.character(Biostrings::reverseComplement(Biostrings::DNAString(primer))),
    strrep("T", 40L)
  )
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", seq), fa)
  genome <- marker_genome(fa)
  db <- marker_blast_index(genome)
  patterns <- c(p1 = primer)
  ids <- "p1"

  open <- tidymarkers:::with_blast(rBLAST::blast(db, type = "blastn"))
  old <- tidymarkers:::with_blast(stats::predict(
    open,
    newdata = Biostrings::DNAStringSet(stats::setNames(patterns, ids)),
    BLAST_args = c(
      "-task", "blastn-short", "-word_size", "7", "-dust", "no",
      "-max_target_seqs", as.character(tidymarkers:::BLAST_MAX_TARGET_SEQS)
    ),
    custom_format = paste(
      "qseqid sseqid pident length mismatch gapopen qstart qend sstart send",
      "evalue bitscore qseq sseq"
    )
  ))
  new <- tidymarkers:::screen_blast_query(patterns, ids, db)
  expect_gt(nrow(new), 0L)
  fields <- tidymarkers:::blast_out_fields()
  expect_equal(nrow(new), nrow(old))
  expect_equal(
    as.data.frame(new)[, fields, drop = FALSE],
    as.data.frame(old)[, fields, drop = FALSE],
    tolerance = 1e-8, ignore_attr = TRUE
  )
})
