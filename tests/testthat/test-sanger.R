# Sanger as a marker scheme: one flanking pair around a well-placed variant,
# plus the sequencing primers that read into it.

test_that("design_sanger_marker_engine returns a unique amplicon with the variant inside", {
  withr::local_envvar(LANGUAGE = "en")
  W <- bseq(1200L, 2L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ref <- substr(W, 600L, 600L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 600L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  # no population variants: the primer-over-variant check did not run, which must
  # be said out loud rather than passed silently
  expect_warning(
    m <- design_sanger_marker_engine(genome, snp, flank = 500L),
    "allele dropout is not checked"
  )
  expect_identical(m$allele_dropout_risk, NA)
  expect_named(m$allele_dropout, c("primer", "start", "end", "pos", "haplotype", "freq", "risk"))
  expect_equal(nrow(m$allele_dropout), 0L)
  expect_s3_class(m, "marker_sanger")
  # the variant is inside the amplicon and clear of both read starts
  expect_gt(m$amplicon$start, 0L)
  expect_lt(m$amplicon$start, snp$pos)
  expect_gt(m$amplicon$end, snp$pos)
  expect_gte(snp$pos - m$amplicon$start, 50L)
  expect_gte(m$amplicon$end - snp$pos, 50L)
  # the amplicon sits in the Sanger window and the primers are plain ACGT
  expect_gte(m$primers$product, 400L)
  expect_lte(m$primers$product, 800L)
  expect_true(grepl("^[ACGT]+$", m$primers$forward) && grepl("^[ACGT]+$", m$primers$reverse))
  expect_equal(nrow(in_silico_pcr(m$primers$forward, m$primers$reverse, genome)), 1L)
  # a sequencing primer is designed on each strand, inside the amplicon
  expect_true(m$seq_primers$nested)
  expect_true(grepl(m$seq_primers$forward, W, fixed = TRUE))
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(m$seq_primers$reverse)))
  expect_true(grepl(rc, W, fixed = TRUE))
  # the read primers are nested, not the PCR primers drawn at the amplicon ends
  expect_gt(m$seq_primers$forward_start, m$amplicon$start)
  expect_lt(m$seq_primers$forward_end, snp$pos)
  expect_gt(m$seq_primers$reverse_start, snp$pos)
  expect_lt(m$seq_primers$reverse_end, m$amplicon$end)
  # both reads reach the variant inside the usable window [min_dist, read_length]
  expect_true(all(m$seq_primers$usable))
  expect_gte(snp$pos - m$seq_primers$forward_start, KASP_SANGER_LIMITS$min_dist)
  expect_lte(snp$pos - m$seq_primers$forward_start, KASP_SANGER_LIMITS$read_length)
  expect_gte(m$seq_primers$reverse_end - snp$pos, KASP_SANGER_LIMITS$min_dist)
  expect_lte(m$seq_primers$reverse_end - snp$pos, KASP_SANGER_LIMITS$read_length)
  spec <- marker_map_spec(m, "sanger")
  expect_setequal(spec$feature, c("amplicon", "PCR F", "PCR R", "read F", "read R"))
  expect_equal(spec$start[spec$feature == "read F"], m$seq_primers$forward_start)
  expect_equal(spec$end[spec$feature == "read R"], m$seq_primers$reverse_end)
  oligos <- marker_primers(m)
  expect_true(all(c("PCR_F", "PCR_R", "read_F", "read_R") %in% names(oligos)))
})

test_that("a fractional base-pair threshold is refused before it is truncated", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = bseq(400L, 2L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 200L, ref = "A", alt = "G")
  # as.integer(50.9) is 50: the read-start bar would move without a word
  expect_error(
    design_sanger_marker_engine(genome, snp, min_dist = 50.9),
    "positive whole number of base pairs"
  )
  expect_error(
    design_sanger_marker_engine(genome, snp, flank = 100.5),
    "positive whole number of base pairs"
  )
})

test_that("print summarises the marker and its sequencing primers", {
  m <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 10L, ref = "A", alt = "G"),
      primers = list(forward = "ACGTACGTACGTACGTAC", reverse = "TGCATGCATGCATGCATG", product = 600L),
      amplicon = tibble::tibble(start = 5L, end = 605L),
      seq_primers = list(forward = "AAAACCCCGGGGTTTT", reverse = "TTTTGGGGCCCCAAAA", nested = TRUE),
      selection = list(relaxed = character(0), violated = character(0))
    ),
    class = c("marker_sanger", "marker")
  )
  expect_output(print(m), "marker_sanger")
  expect_output(print(m), "600 bp")
  expect_output(print(m), "sequencing primers")
})

test_that("design_sanger_marker_engine declines when no pair keeps the variant off the read start", {
  withr::local_envvar(LANGUAGE = "en")
  genome <- Biostrings::DNAStringSet(c(Chr1 = bseq(300L, 3L)))
  ref <- substr(as.character(genome$Chr1), 25L, 25L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 25L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  # the hard `dist` gate dooms every candidate: no pair leaves >= 50 bp on both
  # sides of the variant in a 300 bp template
  expect_message(design_sanger_marker_engine(genome, snp, flank = 20L), "read starts")
})

test_that("the amplicon gate is really evaluated and relaxes to its floor (C7)", {
  withr::local_envvar(LANGUAGE = "en")
  W <- bseq(300L, 9L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ref <- substr(W, 150L, 150L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 150L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  # a 300 bp template cannot hold the ideal 400-800 bp amplicon, so the ladder
  # must lower gate_sanger_amplicon to its floor and say so
  m <- suppressWarnings(design_sanger_marker_engine(genome, snp, flank = 140L))
  expect_s3_class(m, "marker_sanger")
  expect_true("gate_sanger_amplicon" %in% m$selection$relaxed)
  expect_gte(m$primers$product, 200L) # the relaxed floor: 400 - 200
})

test_that("a variant beyond the usable read is warned about, not silently paired", {
  withr::local_envvar(LANGUAGE = "en")
  W <- bseq(1200L, 2L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ref <- substr(W, 600L, 600L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 600L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  # a 400+ bp amplicon cannot put the variant within a 100 bp read of both ends,
  # so the design must say which side cannot call it
  expect_warning(
    m <- withCallingHandlers(
      design_sanger_marker_engine(genome, snp, flank = 500L, read_length = 100L),
      warning = function(w) {
        if (grepl("allele dropout", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
      }
    ),
    "No usable Sanger read"
  )
  expect_s3_class(m, "marker_sanger")
  expect_true(any(!m$seq_primers$usable))
  d <- c(
    forward = snp$pos - m$seq_primers$forward_start,
    reverse = m$seq_primers$reverse_end - snp$pos
  )
  expect_true(all(d[!m$seq_primers$usable] > 100L))
  expect_output(print(m), "unusable read")
})

test_that("pair_structure_ok needs both dG capabilities, not just the hairpin", {
  skip_if_no_oligoarrayaux()
  # a hairpin-only engine cannot grade the homodimer half; if the guard asked
  # only for the hairpin, the body would read the absent tool's dG (NA) and
  # `na.rm = TRUE` would turn that into a silent pass.  So with `duplex_dg`
  # missing the dG readers must not be consulted at all: they abort here.
  off <- marker_engines()
  off$thermo$capabilities$duplex_dg <- FALSE
  no_tool <- function(...) stop("dG read without the duplex_dg capability")
  local_mocked_bindings(
    marker_engines = function(...) off,
    oligo_dg_vec = no_tool,
    thermo_duplex_dg = no_tool,
    .package = "tidymarkers"
  )
  expect_true(engine_has("hairpin_dg"))
  expect_false(engine_has("duplex_dg"))
  # honest cannot-judge answer, reached without grading anything
  expect_true(pair_structure_ok("GAAGGTGACCAAGTTCATGCT", "AGCATGAACTTGGTCACCTTC"))
  # the silent-pass shape the guard prevents: NA dG read by the body satisfies
  # the thresholds, which is exactly what the guard must never allow
  na <- rep(NA_real_, 2L)
  expect_true(all(na >= KASP_LIMITS$homodimer_dg, na.rm = TRUE))
  # and with both capabilities the pair is graded from numbers, not a shortcut
  local_mocked_bindings(
    marker_engines = function(...) {
      full <- off
      full$thermo$capabilities$duplex_dg <- TRUE
      full
    },
    oligo_dg_vec = function(seq1, seq2 = NULL, ...) rep(-5, length(seq1)),
    thermo_duplex_dg = function(...) -5,
    .package = "tidymarkers"
  )
  expect_false(pair_structure_ok("GAAGGTGACCAAGTTCATGCT", "AGCATGAACTTGGTCACCTTC"))
})

test_that("a read primer falls back to the flanking primer when no nested one qualifies", {
  W <- bseq(900L, 11L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  start_f <- 110L
  end_r <- 790L
  flank_f <- substr(W, start_f, start_f + 19L)
  flank_r <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAStringSet(substr(W, end_r - 19L, end_r))
  ))
  # an impossible Tm window rejects every nested candidate, so the routine must
  # fall back to the PCR pair (inside the 700 bp reach) instead of returning NULL
  sp <- sanger_seq_primers(
    Biostrings::DNAString(W),
    si = 450L, start_f = start_f, end_r = end_r,
    flank_f = flank_f, flank_r = flank_r, min_dist = 50L, genome = genome,
    lengths = 18:25, tm_range = c(0, 1), gc_range = c(0, 1)
  )
  expect_false(sp$nested)
  expect_identical(sp$forward, flank_f)
  expect_identical(sp$reverse, flank_r)
  expect_equal(sp$forward_start, start_f)
  expect_equal(sp$reverse_end, end_r)
  expect_true(all(sp$usable))
})

test_that("scheme_def_sanger describes the chemistry and its gates", {
  d <- scheme_def_sanger()
  expect_identical(d$scheme, "sanger")
  expect_identical(d$family, "sanger")
  expect_identical(d$loci, 1L)
  expect_setequal(d$gates, names(d$gate_short))
  expect_setequal(d$gates, names(d$gate_limit))
  expect_true(all(d$relax %in% d$gates))
  expect_true(all(d$gates %in% c(names(d$gate_floor_label), names(d$gate_hard_label))))
  expect_length(d$tiers, 3L)
  # exactly the placement and uniqueness gates are hard
  expect_setequal(
    names(d$gate_hard_label),
    c("gate_sanger_dist", "gate_sanger_unique")
  )
  # gate order is the declared order (grave / cheap first)
  expect_identical(d$gates[1L], "gate_sanger_dist")
  expect_identical(d$gates[length(d$gates)], "gate_sanger_unique")
})

test_that("a duplicated locus dooms the design through the hard uniqueness gate (C7)", {
  # two tandem copies of the template: every primer's 3' seed occurs twice, so no
  # candidate can pass the hard `unique` gate and the design must give up
  W <- bseq(400L, 4L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = paste0(W, W)))
  ref <- substr(W, 200L, 200L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 200L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  expect_message(
    expect_null(design_sanger_marker_engine(genome, snp, flank = 150L)),
    "unique 3' ends"
  )
})

test_that("sanger DAG obeys the contract", {
  expect_dag_invariants("sanger")
})


# ---------------------------------------------------------------------------
# The read-out is a stated limit, not a home-rolled chromatogram model
# ---------------------------------------------------------------------------

test_that("the Sanger read-out limit is declared, uncalibrated and tool-named", {
  expect_identical(SANGER_DETECTION$floor, 0.15)
  expect_identical(SANGER_DETECTION$mixed, 0.20)
  expect_false(SANGER_DETECTION$calibrated)
  expect_identical(SANGER_DETECTION$status, "not_modelled")
  expect_true(all(c("sangerseqR", "sangeranalyseR") %in% SANGER_DETECTION$tools))
  W <- bseq(1200L, 2L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ref <- substr(W, 600L, 600L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 600L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  m <- suppressWarnings(design_sanger_marker_engine(genome, snp, flank = 500L))
  # the result states what it does not model, so a missing trace model is never
  # mistaken for a passing read-out check
  expect_identical(m$readout$status, "not_modelled")
  expect_identical(m$readout$floor, SANGER_DETECTION$floor)
  expect_output(print(m), "read-out: not modelled")
})

test_that("design_sanger_marker_engine flags a population variant under a primer, not a silent pass", {
  withr::local_envvar(LANGUAGE = "en")
  W <- bseq(1200L, 2L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ref <- substr(W, 600L, 600L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 600L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  base <- suppressWarnings(design_sanger_marker_engine(genome, snp, flank = 500L))
  expect_identical(base$allele_dropout_risk, NA)
  # a known variant inside the forward PCR primer, on a haplotype that also
  # carries the target ALT (so the population is not monomorphic at the target)
  under <- tibble::tibble(
    haplotype = c("X", "X"), freq = c(0.2, 0.2), chrom = "Chr1",
    pos = c(base$amplicon$start + 2L, snp$pos), ref = c("A", ref), alt = c("G", snp$alt)
  )
  expect_warning(m <- design_sanger_marker_engine(genome, snp, flank = 500L, population = under), "allele-dropout")
  expect_true(m$allele_dropout_risk)
  expect_equal(nrow(m$allele_dropout), 1L)
  expect_equal(m$allele_dropout$pos, base$amplicon$start + 2L)
  expect_equal(m$allele_dropout$primer, "PCR_F")
  expect_output(print(m), "allele-dropout risk")
  # a variant clear of every primer is not a risk
  clear <- tibble::tibble(
    haplotype = c("Y", "Y"), freq = c(0.3, 0.3), chrom = "Chr1",
    pos = c(base$amplicon$start + 100L, snp$pos), ref = c("A", ref), alt = c("G", snp$alt)
  )
  m2 <- design_sanger_marker_engine(genome, snp, flank = 500L, population = clear)
  expect_false(m2$allele_dropout_risk)
  expect_equal(nrow(m2$allele_dropout), 0L)
  expect_named(m2$allele_dropout, c("primer", "start", "end", "pos", "haplotype", "freq", "risk"))
  expect_output(print(m2), "marker_sanger")
})

test_that("a malformed Sanger window is refused by name", {
  expect_error(
    design_sanger_marker_engine(NULL, NULL, tm_range = c(65, 55)),
    "`tm_range`.*increasing"
  )
  expect_error(
    design_sanger_marker_engine(NULL, NULL, gc_range = c(40, 60)),
    "`gc_range`.*fractions in \\[0, 1\\]"
  )
})

test_that("a template gap in the scan window is skipped, not fatal", {
  withr::local_envvar(LANGUAGE = "en")
  W <- bseq(1200L, 2L)
  # one `N` inside the 500 bp flank: not a primer base, and not a reason to
  # abort the whole design with a message about "Oligo 1" (ADR 0156)
  W <- paste0(substr(W, 1L, 300L), "N", substr(W, 302L, nchar(W)))
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ref <- substr(W, 600L, 600L)
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 600L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  expect_warning(m <- design_sanger_marker_engine(genome, snp, flank = 500L), "allele dropout")
  expect_s3_class(m, "marker_sanger")
  expect_false(grepl("[^ACGT]", paste0(m$primers$forward, m$primers$reverse)))
  # the uncertain window is dropped by the shared screener, not just avoided here
  cand <- tidymarkers:::primer_candidates(
    "ACGTNNNNACGTACGTACGTAC", 1L, 20L, "+", c(0, 100), c(0, 1)
  )
  expect_equal(nrow(cand), 0L)
})

test_that("the 3' run is counted in any case, and an unknown anchor is not a run of zero", {
  # a soft-masked template is the same sequence (ADR 0122), so a lower-case
  # primer with a 3-base run was ranked as if it had none
  expect_equal(tidymarkers:::terminal_run("ACGTAAA"), 3L)
  expect_equal(tidymarkers:::terminal_run("acgtaaa"), 3L)
  expect_equal(tidymarkers:::terminal_run("ACGTAaA"), 3L)
  expect_equal(tidymarkers:::terminal_run("ACGTACG"), 1L)
  expect_equal(tidymarkers:::terminal_run(c("AAA", "acgtaaa", "ACGTACG")), c(3L, 3L, 1L))
  # an `N` or an inosine at the 3' end names no base: unknown, not clean
  expect_true(is.na(tidymarkers:::terminal_run("ACGTN")))
  expect_true(is.na(tidymarkers:::terminal_run("ACGTI")))
  expect_true(is.na(tidymarkers:::terminal_run(NA_character_)))
  # and the margin the ladder reads follows the count: a 3-run ranks below a
  # clean 3' end instead of above it
  expect_lt(2L - tidymarkers:::terminal_run("AAACGTAAA"), 2L - tidymarkers:::terminal_run("AAACGTACG"))
})
