# The duplex engine: two loci in one tube + the compatibility stage.
#
# The compatibility rules and their provenance are in the header of
# R/marker_duplex.R (Wang 2025 Multi-KASP screen; Jiang 2023 dKASP; Meilink 2025
# mxKASP).  The gate-level tests isolate one rung at a time by passing explicit
# limits, so they need no genome; `design_duplex()` is exercised end-to-end at the
# bottom (it does need OligoArrayAux, like the rest of the KASP design).

# a minimal assembled-assay stub: the duplex stage reads only these four fields
mk_assay <- function(as_ref, as_alt, com, amplicon = 90L) {
  list(assay = tibble::tibble(as_ref = as_ref, as_alt = as_alt, com = com, amplicon = amplicon))
}

# Isolate the self-complementarity rung: hold the other three gates at passing
# bars (a wide Tm window, no inter-pair complementarity possible) so the ladder
# can only be moved by the soft cap.
ladder <- function(a1, a2, max_selfcomp = 5L) {
  duplex_selection(list(a1, a2),
    readout = "presence-absence", homologous = FALSE,
    tm_window = c(0, 200), min_cross_run = 100L, max_selfcomp = max_selfcomp
  )
}

# 20-mers with known self-complementarity (checked in R): run 6 / run 8, neither
# folding back at the 3' end, and a 3'-anchored 4 bp fold-back at run 4.
P_RUN6 <- "GGTAAGGAGATCTGCCCTTG"
P_RUN8 <- "ATTCGGTGACGCGTCCAGGT"
P_FOLD <- "GATCGTACCAAGTTCCGAT"
P_CLEAN <- "TGCACCATGCATCGATCAG"

test_that("duplex_selfcomp applies both halves of the multiplex self-comp rule", {
  # Wang 2025 rule 1, first half: the longest self-complementary run is capped
  expect_equal(duplex_selfcomp(P_RUN6)$run, 6L)
  expect_false(duplex_selfcomp(P_RUN6)$fold)
  expect_equal(duplex_selfcomp(P_RUN8)$run, 8L)
  # ... and the second half is a *separate* test: a 4 bp 3'-anchored fold-back
  # fails even though 4 <= 5
  expect_equal(duplex_selfcomp(P_FOLD)$run, 4L)
  expect_true(duplex_selfcomp(P_FOLD)$fold)
})

test_that("a lower-case oligo is the same oligo to the run screen (ZV192)", {
  p <- "ACGTACGTACGTACGTACGT"
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(p)))
  # reverseComplement() answers in upper case; comparing it literally with the
  # caller's lower-case spelling used to find no complementarity at all
  expect_equal(complementary_run(tolower(p), tolower(rc)), complementary_run(p, rc))
  expect_equal(duplex_selfcomp(tolower(P_FOLD)), duplex_selfcomp(P_FOLD))
  # `p` and its reverse complement are a full-length cross-dimer: the pool must
  # fail both ways, not pass silently because the input was typed in lower case
  upper <- primer_set_compatibility(c(x = p, y = rc))
  lower <- primer_set_compatibility(c(x = tolower(p), y = tolower(rc)))
  expect_equal(lower$run, upper$run)
  expect_equal(lower$pass, upper$pass)
  expect_false(any(lower$pass))
})

test_that("the duplex gates are the four computed ones, with no amplicon pseudo-gate", {
  a <- mk_assay(P_RUN6, P_RUN6, P_CLEAN)
  cc <- duplex_compatibility(list(a, a),
    readout = "presence-absence", homologous = FALSE,
    tm_window = c(0, 200), min_cross_run = 100L
  )
  expect_setequal(cc$gate, KASP_GATES_DUPLEX)
  # the multiplex <= 150 bp budget is *not* a stage gate: the per-locus KASP
  # amplicon window [50, 100] is stricter, so the budget lives in a tier instead
  expect_false(any(grepl("amplicon", cc$gate)))
  expect_gte(DUPLEX_MAX_AMPLICON, KASP_LIMITS$amplicon[2L])
})

test_that("the 3' fold-back fails gate_duplex_selfcomp inside the five-base cap", {
  a <- mk_assay(P_FOLD, P_FOLD, P_CLEAN)
  cc <- duplex_compatibility(list(a, a),
    readout = "presence-absence", homologous = FALSE,
    tm_window = c(0, 200), min_cross_run = 100L, max_selfcomp = 5L
  )
  expect_false(cc$pass[cc$gate == "gate_duplex_selfcomp"])
  expect_match(cc$detail[cc$gate == "gate_duplex_selfcomp"], "fold")
})

test_that("a hard duplex gate dooms (C4); a soft one relaxes within a bounded floor", {
  clean <- mk_assay(P_RUN6, P_RUN6, P_CLEAN)
  # the soft self-complementarity rung: run 6 against a cap of 5 is margin -1,
  # inside the floor (-2), so the ladder admits it *and* reports it as violated
  soft <- ladder(clean, clean)
  expect_false(is.null(soft$pick$best))
  expect_identical(soft$pick$violated, "gate_duplex_selfcomp")
  expect_identical(soft$pick$relaxed, "gate_duplex_selfcomp")
  # ... but the floor bounds it: run 8 is margin -3, past -2, so the pairing dooms
  beyond <- mk_assay(P_RUN8, P_RUN8, P_CLEAN)
  expect_null(ladder(beyond, beyond)$pick$best)

  # a *hard* gate dooms immediately, even with the soft cap held passing:
  # a co-dominant (shared-cassette dKASP) readout needs homologous loci
  hard <- duplex_selection(list(clean, clean),
    readout = "co-dominant", homologous = FALSE,
    tm_window = c(0, 200), min_cross_run = 100L, max_selfcomp = 20L
  )
  expect_false(hard$metrics$tgt_pass)
  expect_null(hard$pick$best)

  # ... and so does inter-pair cross-talk (Wang 2025 rule 2): locus 2's common
  # primer is the reverse complement of locus 1's, a full-length hetero-dimer
  rcp <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(P_CLEAN)))
  x1 <- mk_assay(P_RUN6, P_RUN6, P_CLEAN)
  x2 <- mk_assay(P_RUN6, P_RUN6, rcp)
  cross <- duplex_selection(list(x1, x2),
    readout = "presence-absence", homologous = FALSE,
    tm_window = c(0, 200), max_selfcomp = 20L
  )
  expect_gt(cross$metrics$cross, DUPLEX_MIN_CROSS_RUN)
  expect_null(cross$pick$best)
})

test_that("duplex_compatibility flags inter-locus complementarity and the topology", {
  a1 <- mk_assay("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGA", "TTTTGCGCGCGCGCGCGCAA")
  # locus 2's `com` is the reverse complement of locus 1's -> a long complementary run
  a2 <- mk_assay("GGGGCCCCGGGGCCCCGGGG", "GGGGCCCCGGGGCCCCGGGA", "TTGCGCGCGCGCGCGCAAAA")
  cc <- duplex_compatibility(list(a1, a2), readout = "co-dominant", homologous = TRUE)
  expect_setequal(cc$gate, KASP_GATES_DUPLEX)
  expect_true(cc$pass[cc$gate == "gate_duplex_targets"]) # co-dominant needs homologous loci
  expect_false(cc$pass[cc$gate == "gate_duplex_complement"]) # the revcomp pair
  # a co-dominant call on non-homologous loci is a targets-gate failure
  bad <- duplex_compatibility(list(a1, a2), readout = "co-dominant", homologous = FALSE)
  expect_false(bad$pass[bad$gate == "gate_duplex_targets"])
  # presence/absence accepts non-homologous loci
  pa <- duplex_compatibility(list(a1, a2), readout = "presence-absence", homologous = FALSE)
  expect_true(pa$pass[pa$gate == "gate_duplex_targets"])
})

test_that("an undeclared duplex relationship is not a silent pass", {
  a <- mk_assay(P_RUN6, P_RUN6, P_CLEAN)
  cc <- duplex_compatibility(list(a, a),
    readout = "co-dominant", homologous = NA,
    tm_window = c(0, 200), min_cross_run = 100L
  )
  tg <- cc$gate == "gate_duplex_targets"
  expect_false(cc$pass[tg])
  expect_identical(as.character(cc$status[tg]), "not_applicable")
  expect_match(cc$detail[tg], "undeclared")
  # no margin means no evidence: the pairing cannot pass on an unknown topology
  sel <- duplex_selection(list(a, a),
    readout = "co-dominant", homologous = NA,
    tm_window = c(0, 200), min_cross_run = 100L
  )
  expect_null(sel$pick$best)
})

test_that("the duplex topology gate enforces both declared readouts", {
  a <- mk_assay(P_RUN6, P_RUN6, P_CLEAN)
  # presence/absence is the mxKASP / Multi-KASP build: non-homologous loci
  wrong <- duplex_compatibility(list(a, a),
    readout = "presence-absence", homologous = TRUE,
    tm_window = c(0, 200), min_cross_run = 100L
  )
  expect_false(wrong$pass[wrong$gate == "gate_duplex_targets"])
  expect_identical(as.character(wrong$status[wrong$gate == "gate_duplex_targets"]), "fail")
})

test_that("the duplex stage computes its Tm at the duplex scheme's conditions (Z3)", {
  a <- mk_assay(P_RUN6, P_RUN6, P_CLEAN)
  assays <- list(a, a)
  set <- c(P_RUN6, P_RUN6, P_CLEAN, P_RUN6, P_RUN6, P_CLEAN) # both loci's oligos
  duplex_tm <- primer_tm(set, conditions = scheme_conditions("duplex"))
  m <- duplex_metrics(
    assays, "presence-absence", FALSE, c(0, 200), 200L, 5L, 100L,
    conditions = scheme_conditions("duplex")
  )
  expect_equal(length(m$tm), length(set))
  expect_equal(m$tm, duplex_tm)
  # the scheme reaches the gates and the ladder, and both read the same metrics
  cc <- duplex_compatibility(assays,
    readout = "presence-absence", homologous = FALSE,
    tm_window = c(0, 200), min_cross_run = 100L,
    conditions = scheme_conditions("duplex")
  )
  tg <- cc$gate == "gate_duplex_tm"
  # the two loci contribute the same oligos, so the spread is the P_RUN6/P_CLEAN gap
  expect_equal(cc$observed[tg], max(duplex_tm) - min(duplex_tm))
  sel <- duplex_selection(assays,
    readout = "presence-absence", homologous = FALSE,
    tm_window = c(0, 200), min_cross_run = 100L,
    conditions = scheme_conditions("duplex")
  )
  expect_equal(sel$metrics$tm, duplex_tm)
  # the default (no conditions) is the historical buffer, so the seam is opt-in
  legacy <- duplex_metrics(assays, "presence-absence", FALSE, c(0, 200), 200L, 5L, 100L)
  expect_equal(legacy$tm, primer_tm(set))
  # only the buffer fields of a conditions object enter the NN Tm: every scheme
  # shares them, so a duplex Tm is identical across schemes (a no-op today)
  expect_equal(
    duplex_tm,
    primer_tm(set, conditions = scheme_conditions("lamp"))
  )
})

test_that("the duplex DAG shows the registry's computed gates", {
  expect_dag_invariants("duplex")
  s <- marker_decision_schema("duplex")
  # the graph's gate nodes are the executed registry's records (ADR 0232): the
  # node id is "<stage>:gate:<record name>", not the scheme_def label
  recs <- marker_scheme_gates("duplex")
  own <- vapply(recs[vapply(recs, `[[`, character(1), "stage") == "duplex"], `[[`, character(1), "name")
  expect_setequal(
    s$nodes$name[s$nodes$kind == "gate" & s$nodes$stage == "duplex"],
    paste0("duplex:gate:", own)
  )
  # both duplex registry gates are H physics, so the stage has no soft rung
  expect_true(all(s$nodes$hard[s$nodes$kind == "gate" & s$nodes$stage == "duplex"]))
  # the self-complementarity cap is still the stage's one relaxable rule
  expect_identical(KASP_RELAX_DUPLEX, "gate_duplex_selfcomp")
  # the ladder has a numeric, negative floor behind it (it used to declare none)
  expect_true(is.numeric(KASP_GATE_FLOOR_DUPLEX))
  expect_true(all(KASP_GATE_FLOOR_DUPLEX < 0))
  # gate order is the declared application order (grave / cheap first)
  ord <- stats::setNames(s$nodes$order, s$nodes$name)
  expect_true(all(diff(ord[paste0("duplex:gate:", own)]) > 0L))
  # every gate is named, the soft one names its floor, the hard ones say why
  hard <- setdiff(KASP_GATES_DUPLEX, KASP_RELAX_DUPLEX)
  expect_false(any(is.na(scheme_label("short", KASP_GATES_DUPLEX))))
  expect_false(any(is.na(scheme_label("limit", KASP_GATES_DUPLEX))))
  expect_false(any(is.na(scheme_label("hard", hard))))
  expect_false(any(is.na(scheme_label("floor", KASP_RELAX_DUPLEX))))
})

test_that("design_duplex assembles two loci and reports a verdict", {
  skip_if_no_oligoarrayaux()
  W <- bseq(800L, 2L)
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  bases <- c(substr(W, 250L, 250L), substr(W, 550L, 550L))
  loci <- tibble::tibble(
    chrom = "Chr1", pos = c(250L, 550L), ref = bases,
    alt = vapply(bases, function(b) setdiff(c("A", "C", "G", "T"), b)[1L], character(1))
  )
  d <- suppressWarnings(design_duplex(genome, loci, flank = 150L, cores = 1L))
  expect_s3_class(d, "marker_duplex")
  expect_true(d$verdict %in% c("pass", "warn", "fail"))
  expect_length(d$assays, 2L)
  expect_output(print(d), "marker_duplex")
})

test_that("design_duplex maps compatibility to pass / fail, never a hard failure to warn (C4)", {
  # a controlled per-locus design, so the verdict depends only on the duplex stage
  # (random genomes rarely yield *two* valid KASP pairs, so this is stubbed)
  stub <- function(as_ref, as_alt, com) {
    function(genome, snp, ...) {
      list(assay = tibble::tibble(as_ref = as_ref, as_alt = as_alt, com = com, amplicon = 90L))
    }
  }
  loci <- tibble::tibble(chrom = "Chr1", pos = c(1L, 2L), ref = "A", alt = "G")
  local_mocked_bindings(
    assemble_kasp_assay = stub(
      "CCGCGTAGGTGGGCGGATTTA", "CCGCGTAGGTGGGCGGATTTA", "AGTGTGTCGGGTGGGTGTTGT"
    ),
    .package = "tidymarkers"
  )
  # a clean pair (shared Tm window, no cross-talk, within the self-comp cap) passes
  expect_identical(
    design_duplex(NULL, loci, readout = "presence-absence", homologous = FALSE)$verdict,
    "pass"
  )
  # a *hard* topology failure dooms the pairing - it must read "fail", not "warn"
  # (the defect this replaces returned warn for a failed hard gate)
  hard <- design_duplex(NULL, loci, readout = "co-dominant", homologous = FALSE)
  expect_identical(hard$verdict, "fail")
  expect_null(hard$selection$pick$best)
  expect_false(hard$compatibility$pass[hard$compatibility$gate == "gate_duplex_targets"])
  # one doomed locus dooms the whole pairing (there is no half-duplex)
  local_mocked_bindings(
    assemble_kasp_assay = function(genome, snp, ...) marker_doomed("x", "as", snp, NULL),
    .package = "tidymarkers"
  )
  expect_identical(design_duplex(NULL, loci, homologous = FALSE)$verdict, "fail")
})

test_that("design_duplex rejects anything other than two loci", {
  expect_error(design_duplex(NULL, tibble::tibble(chrom = "1", pos = 1L, ref = "A", alt = "G")))
})

# the same controlled per-locus stub as above: the duplex stage, no genome.
# The bindings are local to the *calling test*, not to this helper.
with_stubbed_assays <- function(.env = parent.frame()) {
  local_mocked_bindings(
    assemble_kasp_assay = function(genome, snp, ...) {
      list(assay = tibble::tibble(
        as_ref = "CCGCGTAGGTGGGCGGATTTA", as_alt = "CCGCGTAGGTGGGCGGATTTA",
        com = "AGTGTGTCGGGTGGGTGTTGT", amplicon = 90L
      ))
    },
    .package = "tidymarkers",
    .env = .env
  )
}

test_that("the adapter grades a pairing by its compatibility gates, NA never pass", {
  with_stubbed_assays()
  loci <- tibble::tibble(chrom = "Chr1", pos = c(1L, 2L), ref = "A", alt = "G")
  d <- design_duplex(NULL, loci, readout = "presence-absence", homologous = FALSE)
  ev <- marker_scheme_adapter("duplex")$evaluate(d)
  expect_s3_class(ev, "tbl_df")
  expect_true(all(c("gate_duplex_targets", "gate_duplex_tm") %in% ev$criterion))
  # an unevaluated gate is unknown or a failure, never a pass (ZA7)
  expect_false(any(ev$status == "pass" & is.na(ev$observed)))
  # an undeclared topology is not_applicable, which is not a pass either
  expect_warning(
    und <- design_duplex(NULL, loci, readout = "presence-absence", homologous = NA),
    "undeclared"
  )
  ev2 <- marker_scheme_adapter("duplex")$evaluate(und)
  expect_identical(
    as.character(ev2$status[ev2$criterion == "gate_duplex_targets"]), "not_applicable"
  )
  expect_false(ev2$pass[ev2$criterion == "gate_duplex_targets"])
  # a doomed pairing has no compatibility stage: an empty table, not a pass
  doomed <- structure(list(compatibility = NULL), class = c("marker_duplex", "marker"))
  expect_equal(nrow(marker_scheme_adapter("duplex")$evaluate(doomed)), 0L)
})

test_that("a duplex print says unknown, not ok, in either table layout (ADR 0205)", {
  with_stubbed_assays()
  loci <- tibble::tibble(chrom = "Chr1", pos = c(1L, 2L), ref = "A", alt = "G")
  d <- design_duplex(NULL, loci, readout = "presence-absence", homologous = FALSE)
  expect_output(print(d), "compatibility: ok", fixed = TRUE)
  # a gate nobody evaluated must not print as ok
  u <- d
  u$compatibility$status <- rep("unknown", nrow(u$compatibility))
  expect_output(print(u), "not evaluated gate_duplex_targets", fixed = TRUE)
  # a table written before statuses carries `pass = NA` for that same state
  legacy <- d
  legacy$compatibility$status <- NULL
  legacy$compatibility$pass <- rep(NA, nrow(legacy$compatibility))
  expect_output(print(legacy), "not evaluated gate_duplex_targets", fixed = TRUE)
  # a legacy FALSE is a real failure and still reads as one
  failed <- legacy
  failed$compatibility$pass[1L] <- FALSE
  expect_output(print(failed), "failed gate_duplex_targets", fixed = TRUE)
})

test_that("the duplex track spec is the two loci' own specs", {
  with_stubbed_assays()
  loci <- tibble::tibble(chrom = "Chr1", pos = c(1L, 2L), ref = "A", alt = "G")
  d <- design_duplex(NULL, loci, readout = "presence-absence", homologous = FALSE)
  tr <- marker_scheme_adapter("duplex")$tracks(d)
  expect_gt(nrow(tr), 0L)
  expect_true(all(c("feature", "start", "end", "kind") %in% names(tr)))
})

test_that("duplex is reachable through the scheme adapter, and never takes one locus", {
  a <- marker_scheme_adapter("duplex")
  # design() exists for every scheme, but a duplex needs two loci: it declines
  # rather than inventing a second one, so the single-locus ladder keeps it out
  expect_true(is.function(scheme_designer("duplex")))
  expect_null(a$design(NULL, NULL))
  expect_false("duplex" %in% per_locus_schemes())
  expect_setequal(names(a$schema()), c("nodes", "edges"))
})
