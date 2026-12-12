# Exact pruning instead of caps (wave 2026-12-12 #4).
#
# The default must mean "no truncation": the search prunes a candidate only when
# arithmetic or domination proves it cannot win.  A finite knob is still allowed
# for a caller who wants a bound, and the chain says the bound was used.

rand_oligo <- function(n) {
  paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
}

test_that("the KASP defaults do not cap the search", {
  opts <- kasp_options()
  expect_identical(opts$specificity_candidates, Inf)
  expect_identical(opts$pair_screen, Inf)
  expect_identical(opts$as_beam, Inf)
})

test_that("the seed screen covers every placement tied with the tier leader", {
  skip_if_no_oligoarrayaux()
  withr::local_seed(11)
  n <- 12L
  primers <- vapply(seq_len(n), function(i) rand_oligo(24L), character(1))
  seeds <- substr(primers, nchar(primers) - SEED_K + 1L, nchar(primers))
  # rows 1..11 each own one extra genomic copy of their 3' seed; row 12 owns
  # none, so its seed count is the smallest.  Only a screen of the whole tied
  # frontier can see it: the old default (10) screened rows 1..10 and left row 12
  # as NA, which sorts last.
  extra <- paste0(
    vapply(seq_len(n - 1L), function(i) paste0(rand_oligo(20L), seeds[[i]], rand_oligo(20L)), character(1)),
    collapse = ""
  )
  genome <- Biostrings::DNAStringSet(c(chr1 = paste0(rand_oligo(400L), extra)))
  as_cand <- tibble::tibble(
    as_id = paste0("r", seq_len(n)),
    ref_primer = primers,
    discrimination = 0.9, tm = 58, dg_3p = -1, wobble = FALSE,
    n_var = 0L, w_var = 0, n_3p = 0L, as_length = 24L
  )
  # every row must tie on the self-complementarity tier too, or the tier ranking
  # (not the seed tie-break) would decide before the screen
  testthat::local_mocked_bindings(
    duplex_selfcomp = function(x) list(run = 0L),
    .package = "tidymarkers"
  )
  pick <- function(k) {
    marker_pick_as(
      as_cand, genome,
      min_disc = 0.5, specificity_candidates = k,
      BPPARAM = NULL, snp = list(chrom = "chr1", pos = 200L), tmpl = NULL
    )
  }
  exact <- pick(Inf)
  expect_identical(exact$best_as$as_id, "r12")
  # the fixture really is a case the old cap would have got wrong
  capped <- pick(10L)
  expect_identical(capped$best_as$as_id, "r1")
  expect_equal(sum(!is.na(capped$as_cand$seed_hits)), 10L)
})

test_that("a placement that cannot reach the COM Tm window is skipped before the engine", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  called <- new.env(parent = emptyenv())
  called$n <- 0L
  testthat::local_mocked_bindings(
    design_common_primers = function(...) {
      called$n <- called$n + 1L
      stop("the COM engine must not run for a placement the bound rejects")
    },
    .package = "tidymarkers"
  )
  # an AS Tm of ~58 C can never satisfy `COM Tm >= AS Tm - 2` when every accepted
  # COM sits at 40-45 C, so the whole pair stage is answered arithmetically
  limits <- utils::modifyList(KASP_SNP_LIMITS, list(com_tm = c(40, 45)))
  out <- assemble_kasp_assay(f$genome, f$snp, limits = limits, cores = 1L)
  expect_s3_class(out, "marker_doomed")
  expect_identical(out$stage, "pair")
  expect_match(out$reason, "Tm")
  expect_equal(called$n, 0L)
})

test_that("a hit-capped screen raises marker_screen_saturated and marks the pool", {
  skip_if_not_installed("Rbowtie")
  # three tandem copies: both primers exceed the cap on chr1
  fa <- withr::local_tempfile(fileext = ".fa")
  gate <- paste0(
    strrep("ACGT", 5L), "GATTACA", strrep("TGCA", 5L)
  )
  writeLines(c(">chr1", paste(rep(gate, 3L), collapse = "")), fa)
  genome <- marker_genome(fa)
  genome$bowtie_index <- marker_bowtie_index(
    genome,
    basename = fs::path(withr::local_tempdir(), "bw"), threads = 1L
  )
  pair <- list(P = c(F = substr(gate, 1L, 20L), R = substr(gate, 31L, 50L)))
  seen <- new.env(parent = emptyenv())
  seen$n <- 0L
  capped <- withCallingHandlers(
    in_silico_pcr_pool(pair, genome, max_hits = 2L),
    marker_screen_saturated = function(c) {
      seen$n <<- seen$n + 1L
      expect_s3_class(c, "marker_screen_saturated")
    }
  )[[1L]]
  expect_gt(seen$n, 0L)
  expect_true(isTRUE(attr(capped, "saturated")))
  # the truncation is a failed screen, never a clean "no product"
  expect_true(isTRUE(attr(capped, "capped")))
  expect_equal(nrow(capped), 0L)
})

test_that("the chain records a bound and a saturated screen", {
  opts <- kasp_options(specificity_candidates = 4L)
  chain <- tidymarkers:::design_chain(
    opts,
    screens = list(
      as_seed_screened = 4L, as_bounded = TRUE,
      pair_placements = 3L, pairs_graded = 120L, pair_genome_screened = 3L,
      saturated = "in-silico PCR hit cap (2)"
    )
  )
  expect_true(isTRUE(chain$specificity_candidates$bounded))
  expect_equal(chain$specificity_candidates$screened, 4L)
  expect_match(chain$options$saturated, "hit cap")
  expect_match(paste(chain_lines(chain), collapse = "\n"), "bounded")
})
