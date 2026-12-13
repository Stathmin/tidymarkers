test_that("suite_choose is deterministic on the same candidates", {
  cands <- tibble::tibble(
    allele = c("a", "a", "b", "b"),
    scheme = "kasp",
    .candidate = c(1L, 2L, 3L, 4L),
    .rank = c(1L, 2L, 1L, 2L),
    com = c("C1", "C2", "C3", "C4"),
    gate_status = "pass",
    cost = 1,
    tubes = 1,
    channels = 2,
    signal = list(c(10L, 0L), c(0L, 10L), c(20L, 0L), c(0L, 20L))
  )
  cands$order <- seq_len(nrow(cands))
  a <- suite_choose(cands)
  b <- suite_choose(cands)
  expect_identical(a$table, b$table)
  expect_equal(nrow(a$table), 2L)
  expect_gt(a$separation, 0)
})

test_that("changing one candidate's coverage changes the chosen suite", {
  base <- tibble::tibble(
    allele = c("a", "a", "b"),
    scheme = "kasp",
    .candidate = c(1L, 2L, 3L),
    .rank = c(1L, 2L, 1L),
    com = c("C1", "C2", "C3"),
    gate_status = "pass",
    cost = 1,
    tubes = 1,
    channels = 2,
    # candidate 1 cannot tell a from b; candidate 2 can
    signal = list(c(10L, 0L), c(0L, 10L), c(10L, 0L))
  )
  base$order <- seq_len(nrow(base))
  first <- suite_choose(base)
  expect_equal(first$table$candidate[first$table$allele == "a"], 2L)

  mutated <- base
  mutated$signal[[1L]] <- c(0L, 10L) # candidate 1 now separates a
  second <- suite_choose(mutated)
  expect_equal(second$table$candidate[second$table$allele == "a"], 1L)
})

test_that("two equal candidates with a shared COM pick the shared one", {
  cands <- tibble::tibble(
    allele = c("a", "a", "b", "b"),
    scheme = "kasp",
    .candidate = c(1L, 2L, 3L, 4L),
    .rank = c(1L, 2L, 1L, 2L),
    com = c("SHARED", "OWN_A", "SHARED", "OWN_B"),
    gate_status = "pass",
    cost = 1,
    tubes = 1,
    channels = 2,
    signal = list(c(10L, 0L), c(0L, 10L), c(0L, 10L), c(10L, 0L))
  )
  cands$order <- seq_len(nrow(cands))
  s <- suite_choose(cands)
  expect_setequal(s$table$com, "SHARED")
  expect_setequal(s$table$candidate, c(1L, 3L))
})

test_that("the candidate tables round-trip through saveRDS", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  m <- sys$designs[[1L]]
  expect_true(nrow(m$pair_candidates) > 0L)
  expect_true(nrow(m$com_candidates) > 0L)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(sys, path)
  back <- readRDS(path)
  expect_identical(back$designs[[1L]]$pair_candidates, m$pair_candidates)
  expect_identical(back$designs[[1L]]$com_candidates, m$com_candidates)
  expect_identical(back$suite$table, sys$suite$table)
})

test_that("two alleles that share one signal vector are refused, by name", {
  cands <- tibble::tibble(
    allele = c("a", "b"),
    scheme = "kasp",
    .candidate = c(1L, 2L),
    .rank = c(1L, 1L),
    com = c("C1", "C2"),
    gate_status = "pass",
    cost = 1,
    tubes = 1,
    channels = 2,
    signal = list(c(272L, 143L), c(272L, 143L))
  )
  cands$order <- seq_len(nrow(cands))
  got <- suite_choose(cands)
  expect_false(got$ok)
  expect_match(got$reason, "a and b")
})

test_that("a candidate whose vector is constant contributes nothing", {
  cands <- tibble::tibble(
    allele = c("a", "b"),
    scheme = "caps",
    .candidate = c(1L, 1L),
    .rank = c(1L, 1L),
    com = c(NA_character_, NA_character_),
    gate_status = "pass",
    cost = 1,
    tubes = 1,
    channels = 1,
    signal = list(c("149", "149"), c("149", "149"))
  )
  cands$order <- seq_len(nrow(cands))
  got <- suite_choose(cands)
  expect_false(got$ok)
  expect_match(got$reason, "one signal vector")
})

test_that("flipping the trap policy changes the chosen suite", {
  cands <- tibble::tibble(
    allele = c("a", "a", "b", "b"),
    scheme = "kasp",
    .candidate = c(1L, 2L, 3L, 4L),
    .rank = c(1L, 2L, 1L, 2L),
    com = c("C1", "C2", "C3", "C4"),
    gate_status = "pass",
    cost = 1,
    tubes = 1,
    channels = 2,
    # candidate 2 is the clean one for allele a; candidate 1 has an exact
    # homoeolog hit and would otherwise win on rank
    signal = list(c(10L, 0L), c(0L, 10L), c(20L, 0L), c(0L, 20L))
  )
  cands$order <- seq_len(nrow(cands))
  cands$trap_exact <- c(TRUE, FALSE, FALSE, FALSE)
  rejected <- suite_apply_policy(cands, "reject")
  expect_false(any(rejected$trap_exact))
  expect_equal(rejected$.candidate[rejected$allele == "a"], 2L)

  kept <- suite_apply_policy(cands, "report")
  expect_equal(nrow(kept), nrow(cands))
  penalised <- suite_apply_policy(cands, "penalise")
  expect_gt(penalised$cost[[1L]], cands$cost[[1L]])
})
