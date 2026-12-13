# HRM as a marker scheme: one flanking pair over a short amplicon.
#
# Design rules (see R/marker_hrm.R): the short, single-domain amplicon is HRM's
# *core* requirement (Liew et al., Clin Chem 2004, 50:1156-64, "small
# amplicons"; Reed & Wittwer, Clin Chem 2004, 50:1748-54), so its gate is HARD
# and its window is exactly the marker-agnostic amplicon check's window (C5).
# The flanking pair's Tm balance is the soft gate; the ladder may widen it.  The
# variant must sit in the melt domain and under NEITHER primer - that is enforced
# structurally by the flanking geometry, not by a gate.

# the fixture every test designs against: a reproducible 600 bp template with a
# SNP at the centre
hrm_fixture <- function() snp_fixture()

test_that("design_hrm_marker_engine returns a short flanking pair with the variant inside", {
  skip_if_no_oligoarrayaux()
  f <- hrm_fixture()
  m <- design_hrm_marker_engine(f$genome, f$snp, flank = 150L)
  expect_s3_class(m, "marker_hrm")
  # the variant is inside the amplicon and under neither primer (structural):
  # the forward primer ends before it, the reverse primer starts after it
  # (`$primers$start/end` are template coordinates; the genomic footprint follows
  # from the amplicon bounds plus the primer lengths)
  fwd_end <- m$amplicon$start + nchar(m$primers$forward) - 1L
  rev_start <- m$amplicon$end - nchar(m$primers$reverse) + 1L
  expect_lt(m$amplicon$start, 300L)
  expect_gt(m$amplicon$end, 300L)
  expect_lt(fwd_end, 300L)
  expect_gt(rev_start, 300L)
  # HRM wants a *short* melt domain: the product is inside the marker-agnostic
  # amplicon window (the hard gate's window, C5)
  expect_true(dplyr::between(m$primers$product, KASP_LIMITS$amplicon[1L], KASP_LIMITS$amplicon[2L]))
  expect_true(grepl("^[ACGT]+$", m$primers$forward) && grepl("^[ACGT]+$", m$primers$reverse))
  # the strict design relaxes nothing, and the record says so
  expect_equal(m$selection$relaxed, character(0))
  # the marker carries its scheme, so a graph/report rebuilds the right tree (C12)
  expect_equal(m$scheme, "hrm")
  expect_output(print(m), "marker_hrm")
  expect_true(inherits(plot(m), c("patchwork", "ggplot")))
})

test_that("a fractional primer length is refused before the primer grid", {
  skip_if_no_oligoarrayaux()
  f <- hrm_fixture()
  # 20.9 used to build a 20 nt primer while the pair reported product 86.9 and
  # end 200.9 (ADR 0056)
  expect_error(
    design_hrm_marker_engine(f$genome, f$snp, flank = 150L, lengths = 20.9),
    "positive whole numbers of nucleotides"
  )
  expect_error(
    design_hrm_marker_engine(f$genome, f$snp, flank = 150L, lengths = c(20L, Inf)),
    "positive whole numbers of nucleotides"
  )
})

test_that("the HRM DAG shows the registry's hard gates in application order", {
  # the swap the audit asked for: HRM's core requirement (the short amplicon) is
  # a HARD gate.  The registry supplies the ids; the legacy KASP_* names stay
  # the ladder labels, not the DAG node ids.
  expect_equal(KASP_GATES_HRM, c("gate_hrm_amplicon", "gate_hrm_tm"))
  expect_equal(KASP_RELAX_HRM, "gate_hrm_tm")
  s <- marker_decision_schema("hrm")
  reg <- marker_scheme_gates("hrm")
  reg <- reg[vapply(reg, function(r) identical(r$stage, "hrm"), logical(1))]
  ids <- paste0("hrm:gate:", vapply(reg, `[[`, character(1), "name"))
  own <- s$nodes$kind == "gate" & startsWith(s$nodes$name, "hrm:gate:")
  expect_setequal(s$nodes$name[own], ids)
  expect_true(all(s$nodes$hard[own]))
  # a failed hard amplicon gate dooms (C4).  The gates are siblings that all
  # feed the `all gates pass?` decision, so the doomed edge leaves the decision:
  # a hard gate cannot be relaxed, which is asserted by the hardness column above.
  doomed <- s$edges[s$edges$kind == "doomed", ]
  expect_true(any(doomed$from == "hrm:decision" & doomed$to == "hrm:doomed"))
  # the amplicon gate's window is the acceptance check's window, so a marker the
  # gate admits is never rejected by the check (C5)
  crit <- marker_criteria(scheme = "hrm")
  lim <- crit$limit[crit$id == "hrm:gate:gate_hrm_amplicon"]
  expect_match(lim, "\\[50, 100\\] bp")
  # the gate order is the registry's declared application order (grave / cheap
  # first): the amplicon before the Tm window
  ord <- stats::setNames(s$nodes$order, s$nodes$name)
  expect_lt(ord[[ids[[1L]]]], ord[[ids[[2L]]]])
  # tiers rank what is left after the hard gate, they do not restate it (C14)
  expect_false(any(grepl("amplicon", KASP_TIERS_HRM, ignore.case = TRUE)))
})

test_that("the HRM ladder widens the Tm window and reports it", {
  skip_if_no_oligoarrayaux()
  f <- hrm_fixture()
  # a one-degree Tm window admits no pair, so the ladder must widen it by
  # HRM_TM_FLOOR and record the relaxation (the gate is evaluated, not decorative)
  m <- design_hrm_marker_engine(f$genome, f$snp, flank = 150L, tm_range = c(63, 63))
  expect_s3_class(m, "marker_hrm")
  expect_equal(m$selection$relaxed, "gate_hrm_tm")
  # the hard amplicon gate is never relaxed: an ordered but unreachable window is
  # evaluated and dooms the design; an inverted one is not a window and is
  # refused by name before the gate (ADR 0091)
  expect_message(
    expect_null(design_hrm_marker_engine(
      f$genome, f$snp,
      flank = 150L, min_product = 1000L, max_product = 1200L
    )),
    "amplicon window"
  )
})

test_that("the hrm scheme is registered with its own decision stage and is designable", {
  expect_true("hrm" %in% marker_schemes()$scheme)
  s <- marker_decision_schema("hrm")
  expect_true("hrm" %in% s$nodes$stage)
  expect_true(is_target_designable(structure(list(), class = c("marker_hrm", "marker"))))
})

test_that("the hrm DAG obeys the contract", {
  expect_dag_invariants("hrm")
})

test_that("only the leading HRM pair is screened against the genome", {
  # The shortlist is widened top-up until the *leading* pair passes, so screening
  # the rest was pure work: at n = 16 that is 31 whole-genome in-silico PCR
  # passes per locus (measured 580 s for one TAIR10 locus, 2.7 s when only the
  # leading pair is screened).  This pins the count, not the wall time.
  skip_if_no_oligoarrayaux()
  f <- hrm_fixture()
  calls <- 0L
  local_mocked_bindings(pair_screen_ok = function(...) {
    calls <<- calls + 1L
    FALSE
  })
  suppressMessages(suppressWarnings(design_hrm_marker_engine(f$genome, f$snp, flank = 150L)))
  # five shortlist doublings (1, 2, 4, 8, 16) - one screen each, not
  # 1 + 2 + 4 + 8 + 16 - plus the final check of the winner
  expect_lte(calls, 6L)
})

test_that("an HRM marker is graded on its bimorphism's measured resolvability", {
  skip_if_no_oligoarrayaux()
  f <- hrm_fixture()
  m <- design_hrm_marker_engine(f$genome, f$snp, flank = 150L)
  ev <- marker_design_checks(m, scheme = "hrm")
  row <- ev[ev$criterion == "family_hrm_resolvable", ]
  expect_equal(nrow(row), 1L)
  # the decision's row answers "is there a curve to read", from the source's own
  # per-bimorphism dTm, and it is a check (it reports), not a gate
  expect_true(row$status %in% c("pass", "unknown"))
  expect_match(row$detail, "measured \\(LightCycler 96")
  expect_equal(row$observed, 0.5886, tolerance = 1e-3) # the A/C class mean
})

test_that("plot_hrm_amplicon draws the marker and rejects other objects", {
  skip_if_no_oligoarrayaux()
  f <- hrm_fixture()
  m <- design_hrm_marker_engine(f$genome, f$snp, flank = 150L)
  expect_s3_class(plot_hrm_amplicon(m), "ggplot")
  expect_error(plot_hrm_amplicon(list()))
})

test_that("design_hrm_marker_engine judges its Tm and GC windows before the template", {
  expect_error(design_hrm_marker_engine(NULL, NULL, tm_range = c(65, 55)), "`tm_range`.*increasing")
  expect_error(design_hrm_marker_engine(NULL, NULL, gc_range = c(40, 60)), "`gc_range`.*fractions in \\[0, 1\\]")
})
