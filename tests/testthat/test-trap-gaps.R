# T17b: trap indels are a separate class, not a mismatch

trap_assay <- function() {
  p <- c("GAAGGTGACCAAGTTCATGC", "GAAGGTGACCAAGTTCATGT", "TTGGACTTGGACCGTTGAAC")
  list(
    scheme = "kasp",
    snp = tibble::tibble(chrom = "Chr1", pos = 100L, ref = "C", alt = "T"),
    assay = tibble::tibble(as_ref = p[[1]], as_alt = p[[2]], com = p[[3]], as_len = 20L)
  )
}

test_that("a trap deletion inside the primer footprint is an indel, not a bind", {
  a <- trap_assay()
  p <- a$assay$as_ref[[1L]]
  # primer with bases 8..10 removed: 3 bp deletion inside the footprint
  seq_del <- paste0(substr(p, 1L, 7L), substr(p, 11L, 20L), "AAAA")
  trap <- tibble::tibble(
    homolog_id = "H1", chrom = "Chr4D", start = 1000L, end = 1017L,
    sequence = seq_del, n_ins = 0L, n_del = 3L
  )
  got <- suppressWarnings(tidymarkers:::homolog_trap_hits(a, trap, 0L))
  row <- got[got$primer == "AS_ref" & got$strand == "+", , drop = FALSE]
  expect_equal(nrow(row), 1L)
  expect_identical(row$class, "gapped")
  expect_identical(row$cause, "indel")
  expect_false(row$bind)
  expect_equal(row$n_del, 3L)
  expect_equal(row$amplicon_delta_bp, -3L)
  expect_identical(trap$sequence, seq_del)
})

test_that("a trap deletion in the amplicon does not unbind the primer; width delta is reported", {
  a <- trap_assay()
  p <- a$assay$as_ref[[1L]]
  # full primer present, deletion downstream (in the amplicon, outside the footprint)
  seq_amp <- paste0(p, "GGGTTTCCC", "AAAA")
  trap <- tibble::tibble(
    homolog_id = "H1", chrom = "Chr4D", start = 1000L, end = 1032L,
    sequence = seq_amp, n_ins = 0L, n_del = 3L
  )
  got <- suppressWarnings(tidymarkers:::homolog_trap_hits(a, trap, 1L))
  row <- got[got$primer == "AS_ref" & got$strand == "+", , drop = FALSE]
  expect_equal(nrow(row), 1L)
  expect_true(row$bind)
  expect_identical(row$class, "exact")
  expect_equal(row$amplicon_delta_bp, -3L)
})

test_that("a trap with one mismatch is still a mismatch class", {
  a <- trap_assay()
  p <- a$assay$as_ref[[1L]]
  pmm <- paste0(substr(p, 1L, 10L), "T", substr(p, 12L, 20L))
  trap <- tibble::tibble(
    homolog_id = "H2", chrom = "Chr4D", start = 2000L, end = 2019L,
    sequence = pmm, n_ins = 0L, n_del = 0L
  )
  got <- suppressWarnings(tidymarkers:::homolog_trap_hits(a, trap, 1L))
  row <- got[got$primer == "AS_ref" & got$strand == "+", , drop = FALSE]
  expect_equal(nrow(row), 1L)
  expect_identical(row$class, "mismatch")
  expect_true(row$bind)
  expect_true(is.na(row$cause))
  expect_equal(row$mismatches, 1L)
})

test_that("blast_gap_ops reads insertion and deletion positions from qseq/sseq", {
  ops <- tidymarkers:::blast_gap_ops("ACGT-TA", "ACGTTTA")
  expect_equal(ops$n_ins, 1L)
  expect_equal(ops$n_del, 0L)
  ops2 <- tidymarkers:::blast_gap_ops("ACGTTA", "ACG-TA")
  expect_equal(ops2$n_del, 1L)
  expect_equal(ops2$n_ins, 0L)
})
