# SSR / microsatellite as a marker scheme: one flanking pair over the repeat,
# in unique flanks, long enough to be a length-polymorphic size marker.

test_that("design_ssr_marker_engine returns a clean flanking pair outside the repeat", {
  # a random 600 bp template with an explicit (AC)5 repeat inserted at 296, so
  # the designer has a guaranteed clean, located SSR
  W <- bseq(600L, 7L)
  at <- 296L
  ssr <- "ACACACACAC"
  W <- paste0(substr(W, 1L, at - 1L), ssr, substr(W, at + nchar(ssr), 600L))
  pos <- at + nchar(ssr) %/% 2L
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  snp <- tibble::tibble(chrom = "Chr1", pos = pos, ref = "A", alt = "G")
  m <- design_ssr_marker_engine(genome, snp, flank = 250L)
  rep_span <- m[["repeat"]]
  expect_s3_class(m, "marker_ssr")
  # the repeat span includes the anchor, and both primers flank the repeat
  expect_lte(rep_span$start, pos)
  expect_gte(rep_span$end, pos)
  expect_lte(m$primers$start + nchar(m$primers$forward), rep_span$start)
  expect_gte(m$primers$end - nchar(m$primers$reverse), rep_span$end)
  # the repeat was resolved to its motif and copy number, and the motif itself
  # is stored so a plot can show `(AC)5`, not an opaque length
  expect_equal(rep_span$unit, 2L)
  expect_gte(rep_span$copies, 5L)
  expect_equal(rep_span$unit_seq, "AC")
  expect_equal(rep_span$motif, ssr)
  expect_match(paste(capture.output(print(m)), collapse = " "), "\\(AC\\)[0-9]+")
  # the size-marker amplicon window, and clean primers (no run / no SSR)
  expect_gte(m$primers$product, 100L)
  expect_lte(m$primers$product, 300L)
  expect_true(grepl("^[ACGT]+$", m$primers$forward) && grepl("^[ACGT]+$", m$primers$reverse))
  expect_false(any(has_run(c(m$primers$forward, m$primers$reverse))))
  expect_false(any(has_repeat(c(m$primers$forward, m$primers$reverse))))
  # the pair must amplify exactly one locus (hard off-target gate)
  expect_equal(nrow(in_silico_pcr(m$primers$forward, m$primers$reverse, genome)), 1L)
  expect_output(print(m), "marker_ssr")
})

test_that("design_ssr_marker_engine declines when no repeat is in the window", {
  withr::local_envvar(LANGUAGE = "en")
  genome <- Biostrings::DNAStringSet(c(Chr1 = bseq(600L, 11L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 300L, ref = "A", alt = "G")
  # 20 tandem copies cannot occur by chance in a 201 bp window
  expect_message(
    expect_null(design_ssr_marker_engine(genome, snp, flank = 100L, min_copies = 20L)),
    "No SSR"
  )
})

test_that("the polymorphism gate is really evaluated and relaxes to the detection floor (C7)", {
  # a (AC)3 repeat is detected (>= 3 copies) but too short to be reliably
  # polymorphic (the gate wants 5), so the ladder must lower the gate to its
  # floor and record it
  W <- bseq(300L, 21L)
  at <- 146L
  motif <- "ACACAC" # (AC)3
  W <- paste0(substr(W, 1L, at - 1L), motif, substr(W, at + nchar(motif), 300L))
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  snp <- tibble::tibble(chrom = "Chr1", pos = at + 3L, ref = "A", alt = "G")
  m <- design_ssr_marker_engine(genome, snp, flank = 140L)
  expect_s3_class(m, "marker_ssr")
  expect_equal(m[["repeat"]]$copies, 3L)
  expect_true("gate_ssr_polymorphic" %in% m$selection$relaxed)
})

test_that("print reports the repeat and the amplicon", {
  x <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 10L, ref = "A", alt = "G"),
      primers = list(
        forward = "ACGTACGTACGTACGTAC", reverse = "TGCATGCATGCATGCATG",
        start = 1L, end = 120L, product = 120L
      ),
      amplicon = tibble::tibble(start = 1L, end = 120L)
    ),
    class = c("marker_ssr", "marker")
  )
  x[["repeat"]] <- tibble::tibble(
    start = 40L, end = 52L, unit = 2L, copies = 7L,
    motif = "ACACACACACACAC", unit_seq = "AC"
  )
  expect_output(print(x), "marker_ssr")
  expect_output(print(x), "\\(AC\\)7")
  expect_output(print(x), "repeat")
  expect_output(print(x), "120 bp")
})

test_that("the ssr scheme definition carries its gates, tiers and labels", {
  d <- scheme_def_ssr()
  expect_identical(d$scheme, "ssr")
  expect_identical(d$family, "ssr")
  expect_identical(d$loci, 1L)
  expect_setequal(
    d$gates,
    c(
      "gate_ssr_flanks", "gate_ssr_polymorphic", "gate_ssr_amplicon",
      "gate_ssr_tm", "gate_ssr_offtarget"
    )
  )
  expect_true(all(d$gates %in% names(d$gate_short)))
  expect_true(all(d$gates %in% names(d$gate_limit)))
  expect_true(all(d$relax %in% d$gates))
  expect_true(all(names(d$gate_floor_label) %in% d$relax))
  expect_true(all(names(d$gate_hard_label) %in% setdiff(d$gates, d$relax)))
  # the two specificity gates are hard (README calls a full-3'-end off-target
  # fatal), and the vacuous "clean" gate is gone
  expect_setequal(names(d$gate_hard_label), c("gate_ssr_flanks", "gate_ssr_offtarget"))
  expect_false("gate_ssr_clean" %in% d$gates)
  expect_setequal(names(d$tiers), c("tier1", "tier2", "tier3"))
  expect_true(is.character(d$stage_label) && nzchar(d$stage_label))
})

test_that("a duplicated locus dooms the design through the hard flank-uniqueness gate (C7)", {
  # two tandem copies of a template carrying the repeat: every primer's 3' seed
  # occurs twice, so no candidate passes the hard flank gate and the design gives up
  W <- bseq(400L, 7L)
  at <- 196L
  motif <- "ACACACACAC"
  W <- paste0(substr(W, 1L, at - 1L), motif, substr(W, at + nchar(motif), 400L))
  genome <- Biostrings::DNAStringSet(c(Chr1 = paste0(W, W)))
  snp <- tibble::tibble(chrom = "Chr1", pos = at + 5L, ref = "A", alt = "G")
  expect_message(
    expect_null(design_ssr_marker_engine(genome, snp, flank = 150L)),
    "unique enough"
  )
})

test_that("a repeat scan names whole units and copies", {
  # `as.integer()` truncated both counts: units = 2.9 scanned unit 2, and
  # min_copies = 2.9 accepted a 2-copy repeat; 0.5 reached a stringi interval
  # error instead of a package message (ADR 0057)
  expect_error(find_repeats("ACACAC", units = 2.9), "positive whole numbers of nucleotides")
  expect_error(find_repeats("ACACAC", min_copies = 2.9), "positive whole number")
  expect_error(find_repeats("ACACAC", min_copies = 0.5), "positive whole number")
  expect_error(has_repeat("ACAC", min_copies = c(2L, 3L)), "positive whole number")
  expect_error(has_repeat("ACAC", min_copies = Inf), "positive whole number")
  # whole values keep the repeat call
  expect_identical(find_repeats("ACACAC", min_copies = 3L), list("AC"))
  expect_true(has_repeat("ACAC", min_copies = 2L))
  expect_false(has_repeat("ACAC", min_copies = 3L))
  genome <- Biostrings::DNAStringSet(c(Chr1 = bseq(300L, 7L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 150L, ref = "A", alt = "G")
  expect_error(design_ssr_marker_engine(genome, snp, units = 2.9), "positive whole numbers of nucleotides")
  expect_error(design_ssr_marker_engine(genome, snp, min_copies = 2.9), "positive whole number")
})

test_that("a lower-case sequence is the same sequence", {
  # ADR 0122: `(?i)` in the one pattern builder. Measured before: the screen
  # called "acacac" clean and "ACACAC" a repeat.
  expect_true(has_repeat("acacac"))
  expect_true(has_repeat("aCaCaC"))
  expect_true(has_run("aaaa"))
  expect_identical(find_repeats("acacac"), list("ac"))
  expect_false(has_repeat("acgtacgt"))
})

test_that("ssr DAG obeys the contract", {
  expect_dag_invariants("ssr")
})

test_that("a malformed SSR window is refused by name", {
  expect_error(design_ssr_marker_engine(NULL, NULL, tm_range = c(65, 55)), "`tm_range`")
  expect_error(design_ssr_marker_engine(NULL, NULL, gc_range = c(40, 60)), "`gc_range`")
})
