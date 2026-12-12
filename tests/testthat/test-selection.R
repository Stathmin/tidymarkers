# The selection logic: gate the grave sins, then rank on tier margins.

# A minimal candidate table with the columns grade_assay_pairs()/select need.
pair_table <- function(discrimination, com_homodimer = -1, com_hairpin = -0.5,
                       com_tm = 60, amplicon = 80, n_var = 0L, as_n_3p = 0L,
                       run = 0L, ssr = 0L) {
  tibble::tibble(
    discrimination = discrimination,
    com_homodimer = com_homodimer, com_hairpin = com_hairpin,
    com_tm = com_tm, amplicon = amplicon, n_var = as.integer(n_var),
    as_n_3p = as.integer(as_n_3p), run = as.integer(run), ssr = as.integer(ssr),
    com_start = seq_along(discrimination)
  )
}

test_that("grade_assay_pairs builds gates and bottleneck tier margins", {
  d <- pair_table(c(0.9, 0.9), com_homodimer = c(-4, -8), com_hairpin = c(-1, -6))
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  expect_true(all(c("tier1", "tier2", "m_disc") %in% names(g$data)))
  # tier1 is the bottleneck of the two structure margins
  expect_equal(
    g$data$tier1,
    pmin(c(-4, -8) - KASP_LIMITS$homodimer_dg, c(-1, -6) - KASP_LIMITS$hairpin_dg)
  )
  expect_true(all(g$data$gate_discrimination))
})

test_that("a clean pairing beats a prettier one with a COM footprint variant", {
  d <- pair_table(
    discrimination = c(0.99, 0.60),
    com_tm = c(59.95, 61.5),
    n_var = c(2L, 0L) # the first is otherwise perfect but sits on known SNPs
  )
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  pick <- select_with_ladder(g$data, g$gates, KASP_RELAX_PAIR, g$tiers, g$ties, g$gate_margin, g$gate_floor)
  expect_equal(pick$best$n_var, 0L)
  expect_length(pick$relaxed, 0L)
  expect_length(pick$violated, 0L)
})

test_that("a multiplex-clean trio outranks a dirtier one", {
  # the panel screen is a hard rule, so a pair whose AS pair + COM pass it wins
  # over one that does not, even when the dirty one grades better downstream
  clean <- c(
    as_ref = "GAAGGTGACCAAGTTCATGCT", as_alt = "GAAGGTCGGAGTCAACGGATT",
    com = "ATGACAGGCCGGAAACCCCG"
  )
  dirty <- c(clean[1:2], com = "AGCATGAACTTGGTCACCTTC") # rc of as_ref, 20 bp cross
  expect_true(all(primer_set_compatibility(clean)$pass))
  expect_false(all(primer_set_compatibility(dirty)$pass))
  d <- tibble::tibble(
    as_ref = clean[["as_ref"]], as_alt = clean[["as_alt"]],
    com = c(clean[["com"]], dirty[["com"]]),
    discrimination = c(0.60, 0.99),
    com_homodimer = c(-4, -9), com_hairpin = c(-1, -6),
    com_tm = 60, amplicon = 80, n_var = 0L, as_n_3p = 0L,
    run = 0L, ssr = 0L, com_start = 1:2
  )
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  expect_equal(g$data$tier0, c(1L, 0L))
  pick <- select_with_ladder(g$data, g$gates, KASP_RELAX_PAIR, g$tiers, g$ties, g$gate_margin, g$gate_floor)
  expect_equal(pick$best$discrimination, 0.60)
})

test_that("a pair table without oligos has no multiplex opinion", {
  # unit-test tables carry no sequences; tier0 must tie at 0 and leave the old
  # ordering alone rather than error
  d <- pair_table(c(0.9, 0.8))
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  expect_equal(g$data$tier0, c(0L, 0L))
})

test_that("the ladder relaxes only as far as needed, least grave first", {
  # every candidate sits on known SNPs: the COM-footprint gate must give way,
  # and only after the milder gates have been tried.  The two rows are otherwise
  # equal, so the least-laden pairing wins on the footprint tie-break.
  d <- pair_table(discrimination = c(0.9, 0.9), n_var = c(3L, 1L))
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  pick <- select_with_ladder(g$data, g$gates, KASP_RELAX_PAIR, g$tiers, g$ties, g$gate_margin, g$gate_floor)
  expect_true("gate_com_footprint" %in% pick$relaxed)
  expect_false("gate_as_window" %in% pick$relaxed) # the gravest is never reached
  expect_true("gate_com_footprint" %in% pick$violated)
  expect_equal(pick$best$n_var, 1L) # still the least-laden pairing
})

test_that("a row failing a hard gate does not set the relaxed bar", {
  # the high-Tm row sits on known SNPs (footprint gate fails); its margin must
  # not raise the Tm bar above the best footprint-clean row, or the ladder dooms
  # a locus that has a usable pairing.
  d <- pair_table(
    discrimination = c(0.9, 0.9),
    com_tm = c(61.5, 60.5), # Tm margins -0.5 and -1.5
    n_var = c(3L, 0L)
  )
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 62)
  pick <- select_with_ladder(g$data, g$gates, KASP_RELAX_PAIR, g$tiers, g$ties, g$gate_margin, g$gate_floor)
  expect_equal(pick$best$n_var, 0L)
  expect_true("gate_tm" %in% pick$violated)
})

test_that("two soft gates that each block the other are relaxed jointly", {
  # no row clears either gate alone: the milder gate must give way to its floor
  # so the graver one can be judged against it, instead of both waiting forever
  d <- tibble::tibble(
    m_a = c(-1, -9), m_b = c(-9, -1),
    tier1 = c(-1, -1), run = 0L, ssr = 0L
  )
  pick <- select_with_ladder(
    d, c("g_a", "g_b"), c("g_a", "g_b"), "tier1", c("run", "ssr"),
    c(g_a = "m_a", g_b = "m_b"), c(g_a = -10, g_b = -10)
  )
  expect_equal(pick$best$m_a, -9)
  expect_equal(pick$best$m_b, -1)
  expect_true("g_a" %in% pick$violated)
})

test_that("margins are compared within a tier, not summed", {
  # same tier1 bottleneck (min = 1) but very different totals -> still tied
  d <- pair_table(
    discrimination = c(0.9, 0.9),
    com_homodimer = c(-8, -8), # margin 1 both
    com_hairpin = c(-0.1, -2.0) # margin 2.9 vs 1.0; bottleneck is 1 for both
  )
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  expect_equal(g$data$tier1[1], g$data$tier1[2])
})

test_that("the AS 3' window is an AS-stage concern, not re-gated per pair", {
  # a variant in the AS 3' window is fixed by the AS placement, so the pair
  # grader no longer gates it (it was constant across pairs there)
  expect_false("gate_as_window" %in% KASP_GATES_PAIR)
  expect_false("gate_discrimination" %in% KASP_GATES_PAIR)
  expect_true("gate_as_window" %in% KASP_GATES_AS)
  expect_true("gate_as_window" %in% setdiff(KASP_GATES_AS, KASP_RELAX_AS)) # hard
})

test_that("weighted load ranks one common variant below three rare ones", {
  d <- pair_table(discrimination = c(0.9, 0.9), n_var = c(1L, 3L))
  d$w_var <- c(0.40, 0.03) # one common SNP is the graver load here
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  expect_equal(g$data$m_footprint, -c(0.40, 0.03))
  # the gate is still the plain count: both rows have variants under the footprint
  expect_false(any(g$data$gate_com_footprint))
})

test_that("primer_dropout is position- and frequency-aware", {
  skip_if_no_oligoarrayaux()
  p <- "CCGACGACAACGAACTCCTT"
  flip <- function(i) setdiff(c("A", "C", "G", "T"), substr(p, i, i))[1L]
  # a variant at the primer's 3' end costs far more than one at its 5' end
  d3 <- primer_dropout(p, p, TRUE, nchar(p), flip(nchar(p)), 1)
  d5 <- primer_dropout(p, p, TRUE, 1L, flip(1L), 1)
  expect_gt(d3, d5)
  # weights (population frequency) scale the expected dropout
  half <- primer_dropout(p, p, TRUE, nchar(p), flip(nchar(p)), 0.5)
  expect_equal(half, 0.5 * d3)
  # nothing to lose when there is no variant
  expect_equal(primer_dropout(p, p, TRUE, integer(0), character(0), numeric(0)), 0)
})

test_that("zone_dropouts pools candidates and matches the per-zone dropout", {
  skip_if_no_oligoarrayaux()
  tmpl <- list(seq = Biostrings::DNAString(paste(rep("ACGT", 40L), collapse = "")))
  off <- 1L
  vpos <- c(30L, 60L, 61L, 90L)
  valt <- c("T", "G", "T", "C")
  vweight <- c(1, 0.5, 1, 0.2)
  primers <- c("ACGTACGTACGTACGTACGT", "TTTTACGTACGTACGTACGT")
  starts <- c(20L, 50L)
  ends <- c(40L, 70L)
  forwards <- c(TRUE, FALSE)
  nvars <- c(2L, 2L)
  ref <- vapply(seq_along(primers), function(i) {
    zone_dropout(primers[i], starts[i], ends[i], forwards[i], nvars[i], tmpl, off, vpos, integer(0), valt, vweight)
  }, numeric(1))
  got <- zone_dropouts(primers, starts, ends, forwards, nvars, tmpl, off, vpos, integer(0), valt, vweight)
  expect_equal(got, ref)
})

test_that("the dropout gate tolerates benign footprint variants (dropout <= tol)", {
  d <- pair_table(discrimination = c(0.9, 0.9))
  d$n_var <- c(2L, 2L)
  d$com_dropout <- c(0.02, 0.60) # same count, very different cost
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  expect_true(g$data$gate_com_footprint[1])
  expect_false(g$data$gate_com_footprint[2])
})

test_that("a fractional pair_screen is refused before any design work", {
  f <- snp_fixture()
  for (x in list(2.5, -1L, "3", c(1L, 3L))) {
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, pair_screen = x, cores = 1L),
      "non-negative whole number"
    )
  }
  # `Inf` is the documented "no truncation" default, so it is accepted
  expect_s3_class(
    suppressWarnings(assemble_kasp_assay(f$genome, f$snp, pair_screen = Inf, cores = 1L)),
    "marker_assay"
  )
})

test_that("the AS-zone and ranking knobs are judged before any design work", {
  f <- snp_fixture()
  for (x in list(NA_real_, -1L, 2.5, "2", c(0L, 5L))) {
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, max_footprint_variants = x, cores = 1L),
      "max_footprint_variants` must be one non-negative whole number or"
    )
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, clean_3p = x, cores = 1L),
      "clean_3p` must be one non-negative whole number"
    )
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, specificity_candidates = x, cores = 1L),
      "specificity_candidates` must be one non-negative whole number"
    )
  }
  for (x in list(NA_real_, -0.1, 1.5, Inf, TRUE, c(0.1, 0.5))) {
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, min_disc = x, cores = 1L),
      "min_disc` must be one proportion in \\[0, 1\\]"
    )
  }
  # `Inf` is the documented "only penalise" cap, not an unknown count
  skip_if_no_oligoarrayaux()
  a <- suppressWarnings(
    assemble_kasp_assay(f$genome, f$snp, max_footprint_variants = Inf, cores = 1L)
  )
  expect_false(is.na(a$assay$com[1L]))
})

test_that("the pair screen reports an unpaired off-target COM duplicate", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  W <- f$W
  genome <- f$genome
  snp <- f$snp
  # the ranked winner with the screen off, so we know which COM to sabotage
  base <- suppressWarnings(
    assemble_kasp_assay(genome, snp, flank = 150L, cores = 1L, pair_screen = 0L)
  )
  com0 <- base$assay$com[1L]
  # duplicate the winner COM's exact site on a second chromosome: it now has an
  # off-target exact hit, and a pairing carrying it must not be returned as pass
  rc0 <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(com0)))
  # The designer may place the COM on either strand of W, so the form that is
  # absent from Chr1 is the one to duplicate; its reverse complement is the
  # regression probe that must still be found in Chr1.
  in_chr1 <- c(com0 = grepl(com0, W, fixed = TRUE), rc0 = grepl(rc0, W, fixed = TRUE))
  dup0 <- names(in_chr1)[!in_chr1]
  real0 <- names(in_chr1)[in_chr1]
  expect_length(dup0, 1L)
  expect_length(real0, 1L)
  dup_seq <- if (dup0 == "com0") com0 else rc0
  real_seq <- if (real0 == "com0") com0 else rc0
  genome2 <- Biostrings::DNAStringSet(c(
    Chr1 = W,
    Chr2 = paste0(strrep("A", 60L), dup_seq, strrep("A", 60L))
  ))
  # regression: the screen's grouped scan must search a primer's reverse
  # complement too.  Here the plus strand carries only the Chr2 duplicate and the
  # reverse complement the real Chr1 site, so a plus-only batch hides one of the
  # two and the pairing then reads clean (which is the bug this test guards).
  hits <- pattern_hits_batch(c(dup_seq, real_seq), genome2, 0L)
  hit_chroms <- function(p) names(Filter(length, hits[[p]]))
  expect_identical(hit_chroms(dup_seq), "Chr2")
  expect_identical(hit_chroms(real_seq), "Chr1")
  msgs <- character()
  a <- withCallingHandlers(
    assemble_kasp_assay(genome2, snp, flank = 150L, cores = 1L, pair_screen = 3L),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  # the pair-level gate (T-PCR-GATE-PERF) no longer dooms on an exact primer
  # copy that does not pair into an amplicon; the off-target check still counts
  # it, so the design ships with a failing (not silent) row.
  expect_false(inherits(a, "marker_doomed"))
  chk <- marker_design_checks(a)
  ot <- chk[chk$criterion == "off-target exact primer hits (n)", , drop = FALSE]
  expect_equal(ot$observed[1L], 2)
  expect_false(ot$pass[1L])
})

test_that("an exact multi-copy primer is reported, never silently clean (Y3)", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  W <- f$W
  genome <- f$genome
  snp <- f$snp
  # the AS oligo of the ranked winner (screen off), then duplicate its exact site
  # on a second chromosome
  base <- suppressWarnings(
    assemble_kasp_assay(genome, snp, flank = 150L, cores = 1L, pair_screen = 0L)
  )
  as0 <- base$assay$as_ref[1L]
  genome2 <- Biostrings::DNAStringSet(c(
    Chr1 = W,
    Chr2 = paste0(strrep("A", 60L), as0, strrep("A", 60L))
  ))
  d <- suppressWarnings(
    assemble_kasp_assay(genome2, snp,
      flank = 150L, cores = 1L, pair_screen = 3L,
      on_offtarget = "doom"
    )
  )
  # an unpaired exact copy is counted by the off-target check, but the
  # pair-level policy only dooms on off-target products (T-PCR-GATE-PERF), so
  # the explicit doom policy still designs here.
  expect_false(inherits(d, "marker_doomed"))
  chk_d <- marker_design_checks(d)
  ot_d <- chk_d[chk_d$criterion == "off-target exact primer hits (n)", , drop = FALSE]
  expect_equal(ot_d$observed[1L], 2)
  expect_false(ot_d$pass[1L])
  # the default policy reports the same duplicate and ships the design
  a <- suppressWarnings(
    assemble_kasp_assay(genome2, snp, flank = 150L, cores = 1L, pair_screen = 3L)
  )
  expect_false(inherits(a, "marker_doomed"))
  chk <- marker_design_checks(a)
  ot <- chk[chk$criterion == "off-target exact primer hits (n)", , drop = FALSE]
  expect_equal(ot$observed[1L], 2)
  expect_false(ot$pass[1L])
})

test_that("marker_specificity reads the scheme policy, tolerant by default (Y3)", {
  expect_identical(marker_specificity("kasp"), "multicopy")
  expect_true(marker_specificity("crispr") %in% KASP_SPECIFICITY_MODES)
  expect_setequal(KASP_SPECIFICITY_STRICT, c("unique", "homeolog-aware"))
  expect_false("multicopy" %in% KASP_SPECIFICITY_STRICT)
})

test_that("the two declared orders are separate and explicit (C6)", {
  # gate order = how the method applies the gates (grave / cheap first); relax
  # order = how the ladder lowers them (least grave first).  They need not agree.
  expect_identical(KASP_GATES_AS, c(
    "gate_discrimination", "gate_wobble", "gate_as_selfcomp",
    "gate_as_footprint", "gate_as_window"
  ))
  # the wobble (the manual's WORST mismatch) is the graver of the three soft AS
  # gates, so the ladder spends the milder footprint and 6 bp self-complement
  # trade-offs first
  expect_identical(KASP_RELAX_AS, c("gate_as_footprint", "gate_as_selfcomp", "gate_wobble"))
  expect_identical(KASP_GATES_PAIR, c("gate_structure", "gate_tm", "gate_amplicon", "gate_com_footprint"))
  expect_identical(KASP_RELAX_PAIR, c("gate_amplicon", "gate_structure", "gate_tm", "gate_com_footprint"))
  # both are declared subsets, and the pair ladder genuinely reorders the gates
  expect_true(all(KASP_RELAX_AS %in% KASP_GATES_AS))
  expect_true(all(KASP_RELAX_PAIR %in% KASP_GATES_PAIR))
  expect_false(identical(KASP_RELAX_PAIR, intersect(KASP_GATES_PAIR, KASP_RELAX_PAIR)))
  # the gate order and the relax order differ for the AS stage too
  expect_false(identical(KASP_RELAX_AS, intersect(KASP_GATES_AS, KASP_RELAX_AS)))
})

test_that("a soft gate's acceptance check relaxes to the gate's floor (C5)", {
  # the check must read the bar the ladder may reach, or a relaxed winner (which
  # the selector deliberately accepted, with a warning) would read as a failure
  amp <- marker_gate_relaxed_bar("amplicon length (bp)", KASP_LIMITS)
  expect_true(amp$test(KASP_LIMITS$amplicon[2L] + 20)) # at the floor
  expect_false(amp$test(KASP_LIMITS$amplicon[2L] + 21)) # past it
  expect_false(amp$test(KASP_LIMITS$amplicon[1L] - 21))
  tm <- marker_gate_relaxed_bar("COM Tm >= AS Tm", KASP_LIMITS)
  expect_true(tm$test(-2))
  expect_false(tm$test(-3))
  hair <- marker_gate_relaxed_bar("worst hairpin dG37", KASP_LIMITS)
  homo <- marker_gate_relaxed_bar("worst homodimer dG37", KASP_LIMITS)
  expect_true(hair$test(KASP_LIMITS$hairpin_dg - 3))
  expect_true(homo$test(KASP_LIMITS$homodimer_dg - 3))
  # every bar is labelled as a relaxed one, so the table never hides the trade-off
  for (lab in unlist(KASP_GATE_CHECK)) {
    expect_true(grepl("relaxed", marker_gate_relaxed_bar(lab, KASP_LIMITS)$limit), info = lab)
  }
})

test_that("only a soft gate maps to an acceptance check (C5)", {
  # a hard gate can never be relaxed, so it has no relaxed bar to read
  hard <- unname(unlist(lapply(marker_decision_stages("kasp"), function(st) setdiff(st$gates, st$relax))))
  expect_length(intersect(hard, names(KASP_GATE_CHECK)), 0L)
  # ... and every soft gate the ladder lists has its check mapped
  # (the AS self-complement bar is a selection-only gate: no acceptance row
  # measures it, so a relaxed winner cannot contradict one; the wobble is
  # reported through the "AS 3' mismatch base pair" row)
  soft <- unname(unlist(lapply(marker_decision_stages("kasp"), function(st) st$relax)))
  expect_setequal(
    setdiff(soft, c("gate_wobble", "gate_as_selfcomp")),
    intersect(soft, names(KASP_GATE_CHECK))
  )
})

# ---- the AS stage as a ranked oligo (grade_as_candidates) --------------------
# A minimal AS-candidate table with the columns grade_as_candidates() reads.
as_table <- function(discrimination, tm = 58, dg_3p = -1, wobble = FALSE,
                     n_var = 0L, w_var = 0, n_3p = 0L) {
  tibble::tibble(
    discrimination = discrimination, tm = tm, dg_3p = dg_3p,
    wobble = wobble, n_var = as.integer(n_var), w_var = as.numeric(w_var),
    n_3p = as.integer(n_3p)
  )
}

pick_as <- function(d) {
  g <- grade_as_candidates(d, KASP_LIMITS, min_disc = 0.5)
  select_with_ladder(g$data, g$gates, KASP_RELAX_AS, g$tiers, g$ties, g$gate_margin, g$gate_floor)
}

test_that("the AS 3' end is ranked for weakness, not stability (KASP rationale)", {
  # KASP holds because Taq fails to extend the primer on the wrong allele, so a
  # WEAK 3' anchor is wanted; a strong one lets the wrong allele extend anyway.
  expect_true("3' end weakness" %in% marker_decision_stages("kasp")$as$tiers)
  # equal on every other tier: the weaker 3' end (dg_3p closer to 0) must win
  expect_equal(pick_as(as_table(c(0.9, 0.9), dg_3p = c(-6, -1)))$best$dg_3p, -1)
})

test_that("a clean AS pair outranks a higher-discrimination self-complementary one (Wang 2025)", {
  # A 6 bp self-complementary run is rejected by the joint pool screen, so it
  # must not win the AS ladder just because its discrimination margin is higher.
  d <- tibble::tibble(
    discrimination = c(0.9, 0.8), tm = 58, dg_3p = -1, wobble = FALSE,
    n_var = 0L, w_var = 0, n_3p = 0L,
    ref_primer = c(
      "GTTGTTATGTATTCTGCTATTTAAAGCAGT", "GTGGTTGTCTACCACTTACATATTTT"
    ),
    alt_primer = c(
      "GTTGTTATGTATTCTGCTATTTAAAGCAGC", "GTGGTTGTCTACCACTTACATATTTG"
    )
  )
  expect_equal(tidymarkers:::duplex_selfcomp(d$ref_primer[[1L]])$run, 6L)
  expect_equal(tidymarkers:::duplex_selfcomp(d$ref_primer[[2L]])$run, 5L)
  expect_identical(pick_as(d)$best$ref_primer, d$ref_primer[[2L]])
})


test_that("the AS tie-break is content-only, so it cannot rank by chromosome position", {
  # A tie on seed_hits + as_length used to fall through to as_start, an ABSOLUTE
  # coordinate, so the last word on which AS primer wins was where it happened to
  # sit.  The same locus handed over at a different position then flipped the
  # winner.  Only content keys may decide.
  expect_identical(KASP_TIES_AS, c("seed_hits", "as_length"))
  expect_identical(KASP_TIES_PAIR, c("run", "ssr"))

  # Two placements tying on every ranked margin, listed 5'-most first: same
  # length, opposite strands, seed_hits UNKNOWN (the seed screen never reached
  # them, which is where all 25 observed as_start ties lived).  Without as_start
  # the earlier row wins at every position, i.e. from content and input order; a
  # chromosome coordinate would have overruled both.
  placements <- function(pos) {
    tibble::tibble(
      discrimination = c(0.9, 0.9), tm = 58, dg_3p = -1, wobble = FALSE,
      n_var = 0L, w_var = 0, n_3p = 0L,
      seed_hits = c(NA_integer_, NA_integer_), as_length = c(20L, 20L),
      strand = c("-", "+"), as_id = c("leftmost", "rightmost"),
      # `-` starts at pos, `+` ends at pos, so row 1 is the 5'-most placement
      as_start = ifelse(c("-", "+") == "+", pos - 20L + 1L, pos)
    )
  }
  winners <- vapply(c(100L, 200L, 300L), function(pos) pick_as(placements(pos))$best$as_id, character(1))
  expect_identical(unname(winners), rep("leftmost", 3L))
  # and the winner's identity is independent of where the locus sits
  expect_length(unique(winners), 1L)
})

test_that("the AS seed screen is partial: an unscreened row is NA and cannot outrank a screened one", {
  # Only the top `specificity_candidates` placements are seed-screened, so
  # `seed_hits` is a PARTIAL tie-break: NA means "not screened", not "not
  # specific".  Two rows tying on every margin differ only in that column; the
  # (lower = more specific) must win, i.e. NA sorts last rather than dropping the
  # row or dropping the column.
  placements <- function(hits) {
    tibble::tibble(
      discrimination = c(0.9, 0.9), tm = 58, dg_3p = -1, wobble = FALSE,
      n_var = 0L, w_var = 0, n_3p = 0L,
      seed_hits = hits, as_length = c(20L, 20L), as_id = c("row1", "row2")
    )
  }
  expect_identical(pick_as(placements(c(50L, NA_integer_)))$best$as_id, "row1")
  expect_identical(pick_as(placements(c(NA_integer_, 50L)))$best$as_id, "row2")
  # 50 hits is the more specific row here, so it also beats a screened 80
  expect_identical(pick_as(placements(c(80L, 50L)))$best$as_id, "row2")
})

test_that("marker_pick_as screens exactly `specificity_candidates` placements", {
  skip_if_no_oligoarrayaux()
  # a random genome so the seeds are unique; three placements that tie on every
  # margin, so the reported NA count is the screen width, not the ranking
  withr::local_seed(11)
  rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  genome <- Biostrings::DNAStringSet(c(chr1 = rand(400L)))
  as_cand <- tibble::tibble(
    ref_primer = vapply(1:3, function(i) rand(24L), character(1)),
    discrimination = 0.9, tm = 58, dg_3p = -1,
    wobble = FALSE, n_var = 0L, w_var = 0, n_3p = 0L
  )
  pick <- function(k) {
    marker_pick_as(as_cand, genome,
      min_disc = 0.5, specificity_candidates = k, BPPARAM = NULL,
      snp = list(chrom = "chr1", pos = 200L), tmpl = NULL
    )
  }
  short <- pick(2L)$as_cand
  expect_equal(sum(!is.na(short$seed_hits)), 2L) # two screened of three rows
  expect_equal(sum(is.na(pick(0L)$as_cand$seed_hits)), 3L) # 0 = no screen at all
})

test_that("the COM primer is also ranked for a weaker 3' end (README section 3)", {
  expect_true("COM 3' end weakness" %in% marker_decision_stages("kasp")$pair$tiers)
  # the two pairings differ only in the COM primer's 3'-terminal dG37
  d <- pair_table(c(0.9, 0.9))
  d$com_dg_3p <- c(-8, -1)
  g <- grade_assay_pairs(d, KASP_LIMITS, as_tm_mean = 58)
  expect_true("tier5" %in% names(g$data))
  pick <- select_with_ladder(g$data, g$gates, KASP_RELAX_PAIR, g$tiers, g$ties, g$gate_margin, g$gate_floor)
  expect_equal(pick$best$com_dg_3p, -1) # the weaker COM 3' end wins
})

test_that("a footprint trade-off is spent before the wobble is touched", {
  # only the footprint blocks: the ladder must lower it and leave the wobble
  # (the graver sin) alone
  d <- as_table(c(0.9, 0.9), n_var = c(3L, 1L), w_var = c(0.3, 0.1))
  pick <- pick_as(d)
  expect_true("gate_as_footprint" %in% pick$relaxed)
  expect_false("gate_wobble" %in% pick$relaxed)
  expect_equal(pick$best$n_var, 1L) # still the least-laden placement
})

test_that("gate_wobble is really evaluated and relaxable for the AS stage (C7)", {
  # a wobble at the 3' base is a soft failure: it blocks, then the ladder may
  # lower it (so the gate is not decoration - it can fail and be relaxed)
  d <- as_table(c(0.9, 0.9), wobble = c(TRUE, TRUE))
  g <- grade_as_candidates(d, KASP_LIMITS, min_disc = 0.5)
  expect_false(any(g$data$gate_wobble))
  pick <- pick_as(d)
  expect_true("gate_wobble" %in% pick$relaxed)
  expect_true(is.logical(d$wobble))
})

test_that("the AS ladder refuses a self-complementary primer its own pool check rejects", {
  # Wang 2025's <= 5 self-complementary base rule is what the joint pool already
  # enforces.  An AT-rich 30-mer with a 10 bp run used to win the AS ladder and
  # then fail design_lax_marker()'s pool check, so the designer returned an
  # assay its own acceptance check refused.
  d <- as_table(c(0.9, 0.9))
  d$ref_primer <- c("AATCGACATTTTCAATGACGTCATGATA", "GAAGGTGACCAAGTTCATGCT")
  d$alt_primer <- d$ref_primer
  g <- grade_as_candidates(d, KASP_LIMITS, min_disc = 0.5)
  expect_identical(g$data$gate_as_selfcomp, c(FALSE, TRUE))
  # and the clean primer wins, though the folded one ties on every ranked margin
  expect_identical(pick_as(d)$best$as_row, 2L)
})

test_that("a relaxed structure floor still passes the structure checks (C5)", {
  # the amplicon/structure floors widen the bar; the checks read the same bar, so
  # "relaxed" and "accepted" cannot contradict
  expect_equal(-KASP_GATE_FLOOR_PAIR[["gate_amplicon"]], 20L)
  expect_equal(-KASP_GATE_FLOOR_PAIR[["gate_structure"]], 3L)
  for (lab in c("worst hairpin dG37", "worst homodimer dG37")) {
    bar <- marker_gate_relaxed_bar(lab, KASP_LIMITS)
    base <- if (lab == "worst hairpin dG37") KASP_LIMITS$hairpin_dg else KASP_LIMITS$homodimer_dg
    expect_true(bar$test(base - 3))
    expect_false(bar$test(base - 4))
  }
})

# ---- C5: the shared bar, once -----------------------------------------------
# marker_gate_relaxed_bar() reads the single shared KASP_GATE_FLOOR_PAIR, so the
# bar is identical for every scheme that maps onto it.  Asserted once, for the
# default scheme, rather than re-running the same bytes per scheme.
test_that("the shared KASP bar relaxes for the default scheme (C5)", {
  fp <- KASP_GATE_FLOOR_PAIR
  tol <- KASP_LIMITS$footprint_dropout %||% 0.05
  probe <- function(label) {
    switch(label,
      "amplicon length (bp)" = {
        bp <- -fp[["gate_amplicon"]]
        list(
          at = c(KASP_LIMITS$amplicon[2L] + bp, KASP_LIMITS$amplicon[1L] - bp),
          past = c(KASP_LIMITS$amplicon[2L] + bp + 1, KASP_LIMITS$amplicon[1L] - bp - 1)
        )
      },
      "COM Tm >= AS Tm" = list(at = fp[["gate_tm"]], past = fp[["gate_tm"]] - 1),
      "worst hairpin dG37" = {
        d <- -fp[["gate_structure"]]
        list(at = KASP_LIMITS$hairpin_dg - d, past = KASP_LIMITS$hairpin_dg - d - 1)
      },
      "worst homodimer dG37" = {
        d <- -fp[["gate_structure"]]
        list(at = KASP_LIMITS$homodimer_dg - d, past = KASP_LIMITS$homodimer_dg - d - 1)
      },
      "AS footprint dropout" = list(at = 2 * tol, past = 2 * tol + 1),
      "COM footprint dropout" = list(at = 2 * tol, past = 2 * tol + 1)
    )
  }
  relax <- lapply(marker_decision_stages("kasp"), `[[`, "relax")
  mapped <- intersect(unique(unname(unlist(relax))), names(KASP_GATE_CHECK))
  # every relaxable snp gate has an acceptance bar: otherwise a relaxed winner is
  # reported as an acceptance failure
  expect_setequal(mapped, c(
    "gate_structure", "gate_tm", "gate_amplicon",
    "gate_as_footprint", "gate_com_footprint"
  ))
  for (gid in mapped) {
    for (lab in KASP_GATE_CHECK[[gid]]) {
      bar <- marker_gate_relaxed_bar(lab, KASP_LIMITS)
      p <- probe(lab)
      expect_true(grepl("relaxed", bar$limit), info = lab)
      expect_true(all(bar$test(p$at)), info = paste0(lab, " at the floor"))
      expect_false(any(bar$test(p$past)), info = paste0(lab, " past it"))
    }
  }
})

# ---- C5 across every scheme: which floors a scheme may read ----------------
test_that("every scheme reads only its own floors, strictly negative (C5)", {
  # a floor is the margin a soft gate may relax to.  Each scheme must read only
  # floors keyed to its own gates (a shared constant that names another scheme's
  # gate is a cross-scheme copy), each key must have one value, a hard gate keeps
  # the 0 convention, and a soft gate's floor is finite and strictly negative.
  for (sc in marker_schemes()$scheme) {
    gn <- marker_decision_schema(sc)$nodes
    gn <- gn[gn$kind == "gate", ]
    ids <- sub("^[^:]+:gate:", "", gn$name)
    fl <- dag_scheme_floors(sc, ids)
    # silence here would read as coverage: name the gap instead (ZV211)
    out_of_scope <- DAG_FLOORS_OUT_OF_SCOPE[[sc]]
    if (is.null(out_of_scope)) out_of_scope <- character(0)
    expect_setequal(
      unname(setdiff(ids[!gn$hard], names(fl$values))),
      out_of_scope
    )
    if (!length(fl$values) && !length(fl$stray)) next
    expect_true(!length(fl$stray), info = paste0(
      sc, ": floors for gates it does not own: ", paste(fl$stray, collapse = "; ")
    ))
    expect_true(!length(fl$conflict), info = paste0(
      sc, ": conflicting floors: ", paste(fl$conflict, collapse = "; ")
    ))
    hard <- ids[gn$hard]
    for (gid in names(fl$values)) {
      margin <- unname(fl$values[[gid]])
      if (gid %in% hard) {
        expect_equal(margin, 0, info = paste0(sc, ": hard gate '", gid, "' not 0"))
      } else {
        expect_true(
          is.finite(margin) && (margin < 0 || gid %in% DAG_FLOOR_ZERO_OK),
          info = paste0(
            sc, ": soft gate '", gid, "' floor must be finite and strictly negative"
          )
        )
      }
    }
  }
})

# ---- the snp DAG, explicitly (gate set, order, hardness) --------------------
test_that("the snp DAG obeys the contract and declares its gates and hardness", {
  expect_dag_invariants("kasp")
  # gate set in application order (C6/C7): the AS stage then the pair stage;
  # hardness (C8): only the AS discrimination and the AS 3' window are hard;
  # and one DOOMED terminal (C4)
  expect_kasp_core_dag("kasp")
})

test_that("the marker-agnostic primer scheme is stage-less by design (C13)", {
  # `primer` is not a genotyping chemistry: it carries no allele, so it has no
  # selection stage and no locus-level designer (documentation-only).  Its
  # marker-agnostic checks are still evaluable on any assembled pair.
  expect_length(marker_decision_stages("primer"), 0L)
  expect_null(marker_design_at(NULL, NULL, "primer"))
  s <- marker_decision_schema("primer")
  expect_false(any(s$nodes$kind %in% c("gate", "relax")))
  # the one DOOMED is the shared assay-verdict terminal: any assembled pair can
  # fail an acceptance check, so it does not mean a selection stage came back
  expect_equal(s$nodes$name[s$nodes$kind == "doomed"], "assay:doomed")
  expect_setequal(s$nodes$label[s$nodes$kind == "check"], KASP_CHECK_PRIMER)
  expect_dag_invariants("primer")
})

test_that("assemble_kasp_assay judges its GC and Tm windows before the genome", {
  # the AS GC window and the two Tm windows reached the candidate filters as a
  # fact, so a percent or reversed window looked like "no primer" (ZV118)
  expect_error(assemble_kasp_assay(NULL, NULL, min_gc = 40), "`min_gc`.*fractions in \\[0, 1\\]")
  expect_error(
    assemble_kasp_assay(NULL, NULL, min_gc = 0.7, max_gc = 0.35),
    "`min_gc` must not exceed `max_gc`"
  )
  expect_error(assemble_kasp_assay(NULL, NULL, tm_range = c(65, 55)), "`tm_range`.*increasing")
  expect_error(
    assemble_kasp_assay(NULL, NULL, com_tm_range = c(65, 55)),
    "`com_tm_range`.*increasing"
  )
})
