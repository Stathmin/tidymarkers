# RPA (isothermal, recombinase-driven): two long primers, a short amplicon and an
# optional exo probe.  Design rules are grounded in the file header of marker_rpa.R.

test_that("design_rpa_marker_engine returns long primers and a short amplicon", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  genome <- f$genome
  snp <- f$snp
  m <- design_rpa_marker_engine(genome, snp, flank = 200L)
  expect_s3_class(m, "marker_rpa")
  expect_true(all(c("a", "b", "kind", "run", "pass") %in% names(m$compatibility)))

  # RPA needs a long recombinase filament: both primers are in the length window
  expect_true(grepl("^[ACGT]+$", m$primers$forward) && grepl("^[ACGT]+$", m$primers$reverse))
  expect_true(dplyr::between(nchar(m$primers$forward), 30L, 35L))
  expect_true(dplyr::between(nchar(m$primers$reverse), 30L, 35L))

  # the amplicon is short and the variant sits under one of the primers
  expect_gte(m$primers$product, 100L)
  expect_lte(m$primers$product, 200L)
  expect_true(m$primers$variant_under %in% c("forward", "reverse"))
  expect_true(m$amplicon$start < 300L && m$amplicon$end > 300L)
  expect_null(m$probe)
  expect_output(print(m), "marker_rpa")
})

test_that("design_rpa_marker_engine can add an exo probe that covers the variant", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  genome <- f$genome
  snp <- f$snp
  m <- design_rpa_marker_engine(genome, snp, flank = 200L, design_probe = TRUE)
  expect_s3_class(m, "marker_rpa")
  # the primers now flank the variant; the probe carries the discrimination
  expect_identical(m$primers$variant_under, "probe")
  expect_true(m$amplicon$start < 300L && m$amplicon$end > 300L)
  # an exo probe: 46-52 nt, a THF ("X") inside the published 5'/3' arm windows,
  # and a dT-fluorophore / dT-quencher within the allowed gap
  expect_true(nzchar(m$probe$sequence) && grepl("^[ACGTX]+$", m$probe$sequence))
  expect_true(grepl("X", m$probe$sequence, fixed = TRUE))
  expect_true(m$probe$start <= 300L && m$probe$end >= 300L)
  expect_true(m$probe$start >= m$amplicon$start && m$probe$end <= m$amplicon$end)
  expect_true(dplyr::between(m$probe$len, 46L, 52L))
  expect_gte(m$probe$thf_arm5, 30L)
  expect_gte(m$probe$thf_arm3, 15L)
  expect_lte(m$probe$fq_gap5, 4L)
  expect_lte(m$probe$fq_gap3, 4L)
  expect_output(print(m), "exo probe")
})

test_that("the exo probe lies inside the amplicon between the primer 3' ends", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  genome <- f$genome
  snp <- f$snp
  m <- design_rpa_marker_engine(genome, snp, flank = 200L, design_probe = TRUE)
  expect_s3_class(m, "marker_rpa")
  # the probe must anneal between the primers' 3' ends, not on top of one
  inner_lo <- m$primers$start + nchar(m$primers$forward)
  inner_hi <- m$primers$end - nchar(m$primers$reverse)
  expect_gte(m$probe$start, inner_lo)
  expect_lte(m$probe$end, inner_hi)
  # the probe gate and the ladder's record can never disagree
  expect_false(is.na(m$gates[["gate_rpa_probe"]]))
  expect_identical(isFALSE(m$gates[["gate_rpa_probe"]]), "gate_rpa_probe" %in% m$relaxed)
})

test_that("the probe gate records the relaxed THF/FQ rung honestly (C6/C7)", {
  probe <- list(sequence = "ACGTXACGT")
  # no probe: the gate is not applicable
  expect_true(is.na(rpa_probe_gate(NULL, FALSE)))
  expect_true(is.na(rpa_probe_gate(NULL, TRUE)))
  # strict geometry: the gate is cleared, so it is not in `relaxed`
  expect_true(rpa_probe_gate(probe, FALSE))
  # a probe found only at the relaxed rung: the gate is FALSE, so `relaxed` lists it
  expect_false(rpa_probe_gate(probe, TRUE))
})

test_that("design_rpa_marker_engine declines non-substitution alleles", {
  withr::local_envvar(LANGUAGE = "en")
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 20L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 20L, ref = "A", alt = "AA")
  expect_message(
    suppressWarnings(design_rpa_marker_engine(genome, snp, flank = 15L)),
    "single-base"
  )
})

test_that("the RPA variant gate checks the actual placement", {
  probe <- list(start = 100L, end = 150L, thf_index = 20L)
  # the probe spans the variant and its THF does not replace it
  expect_true(rpa_variant_gate("probe", 110L, probe = probe))
  expect_false(rpa_variant_gate("probe", 110L, probe = list(
    start = 100L, end = 150L, thf_index = 11L
  )))
  expect_false(rpa_variant_gate("probe", 99L, probe = probe))
  # no probe: the variant is at a primer 3' end (window is 0 by default)
  expect_true(rpa_variant_gate("forward", 100L, fwd_end = 100L))
  expect_false(rpa_variant_gate("forward", 100L, fwd_end = 101L))
  expect_true(rpa_variant_gate("reverse", 100L, rev_start = 100L))
  expect_false(rpa_variant_gate("none", 100L, fwd_end = 100L))
})

test_that("RPA dimers are screened at the RPA temperature, not 37 C (Z3)", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  m <- design_rpa_marker_engine(f$genome, f$snp, flank = 200L)
  p <- c(forward = m$primers$forward, reverse = m$primers$reverse)
  rpa <- scheme_conditions("rpa")
  hot <- dimer_thermo(p, conditions = rpa)
  cold <- dimer_thermo(p)
  # same rows, same names: only the dG moves
  expect_equal(hot$a, cold$a)
  expect_equal(hot$b, cold$b)
  # 42 C is the top of RPA's window: a weaker duplex at every pair, so a dimer
  # screen can never fail on a number that is only stable at 37 C
  expect_true(all(hot$dg > cold$dg))
  # the reported tube screen is exactly the scheme-temperature evaluation
  oligos <- c(forward = m$primers$forward, reverse = m$primers$reverse)
  expect_equal(m$compatibility$dg, primer_set_compatibility(oligos, conditions = rpa)$dg)
  cold_pool <- primer_set_compatibility(oligos)
  expect_true(all(m$compatibility$dg > cold_pool$dg))
  # the verdict is the run screen, which no temperature touches
  expect_equal(m$compatibility$pass, cold_pool$pass)
  # the structure gate is evaluated at the same conditions, and it sees the
  # returned (clean) pair
  expect_true(rpa_structure_ok(list(forward = p[["forward"]], reverse = p[["reverse"]])))
  # the gate label states the temperature it is evaluated at
  expect_match(scheme_def_rpa()$gate_limit[["gate_rpa_structure"]], "42 C")
})

test_that("scheme_def_rpa describes the chemistry's gates, tiers and stage", {
  d <- scheme_def_rpa()
  expect_equal(d$scheme, "rpa")
  expect_equal(d$family, "rpa")
  expect_setequal(d$gates, KASP_GATES_RPA)
  expect_true(all(d$relax %in% d$gates))
  expect_setequal(names(d$gate_short), d$gates)
  expect_setequal(names(d$gate_limit), d$gates)
  expect_true(all(names(d$gate_floor_label) %in% d$relax))
  expect_true(all(names(d$gate_hard_label) %in% setdiff(d$gates, d$relax)))
  expect_setequal(names(d$tiers), c("tier1", "tier2", "tier3", "tier4"))
  expect_true(nzchar(d$stage_label))
  expect_equal(d$loci, 1L)
})

test_that("the rpa DAG obeys the contract", expect_dag_invariants("rpa"))

test_that("design_rpa_marker_engine refuses a primer length it would have truncated", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = bseq(600L, 7L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 300L, ref = "T", alt = "A")
  # 30.9 used to become a 30 nt primer, a length the caller never named
  for (bad in list(c(30.9, 31.5), 30.5, 0L, -1L, NA, Inf, c(30L, NA))) {
    expect_error(design_rpa_marker_engine(genome, snp, primer_len = bad), "positive whole numbers of nucleotides")
  }
})

test_that("design_rpa_marker_engine judges its windows, with RPA_NO_TM still open", {
  expect_error(design_rpa_marker_engine(NULL, NULL, gc_range = c(40, 60)), "`gc_range`.*fractions in \\[0, 1\\]")
  expect_error(design_rpa_marker_engine(NULL, NULL, tm_range = c(50, 40)), "`tm_range`.*increasing")
  expect_equal(check_window(RPA_NO_TM, "tm_range"), RPA_NO_TM)
})
