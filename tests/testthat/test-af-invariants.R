# =============================================================================
#  Phase F — the plan's invariants, parameterised over every chemistry
# =============================================================================
#  ADR 0232/0234 make four promises the solver must keep for every scheme the
#  registry declares, not for the KASP path alone:
#
#    (a) a candidate that fails a cheaper gate never reaches the genome engine;
#    (b) a duplicate primer is screened once;
#    (c) `unknown` is never a pass;
#    (d) every chemistry consumes the avoid set, the traps and the haplotypes.
#
#  Each case below loops over `marker_schemes()`, so a new chemistry is covered
#  by the registry row it must add.  A stubbed check fails the case; the
#  falsification runs are recorded in docs/metrics/af-evidence-2026-12-13.md.

af_genome <- function(seq) Biostrings::DNAStringSet(c(Chr1 = seq))

af_fixture <- function(n = 900L, pos = 400L) {
  withr::local_seed(4242)
  s <- paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
  substr(s, pos, pos) <- "A"
  f <- substr(s, pos - 49L, pos - 30L)
  r <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(substr(s, pos + 31L, pos + 50L))
  ))
  list(
    seq = s, f = f, r = r, pos = as.integer(pos),
    snp = tibble::tibble(chrom = "Chr1", pos = as.integer(pos), ref = "A", alt = "G")
  )
}

# a marker of any chemistry: the fields the layer stages read, nothing else
af_marker <- function(sc, fx) {
  structure(
    list(
      scheme = sc, snp = fx$snp,
      primers = list(forward = fx$f, reverse = fx$r),
      amplicon = tibble::tibble(start = fx$pos - 49L, end = fx$pos + 50L),
      enzyme = "EcoRI", fragments_ref = c(60L, 40L),
      fragments_alt = c(100L), site = NULL,
      inner = list(ref = list(primer = fx$f), alt = list(primer = fx$r)),
      assay = list(
        as_ref = fx$f, as_alt = fx$r, com = fx$r, as_len = 20L, strand = "+"
      ),
      probes = tibble::tibble(allele = c("REF", "ALT"), probe = c(fx$f, fx$r)),
      guide = fx$f, pam = "NGG", target = fx$f
    ),
    class = c("marker_fake", "marker")
  )
}

af_mock_designer <- function(fx) {
  function(genome, snp, scheme, ...) af_marker(scheme, fx)
}

af_traps <- function(fx) {
  tibble::tibble(
    chrom = "Chr1", start = 100L, end = 140L,
    sequence = substr(fx$seq, 100L, 140L)
  )
}

af_avoid <- function(fx) {
  tibble::tibble(
    haplotype = "off", freq = NA_real_, chrom = "Chr1", pos = 800L,
    ref = substr(fx$seq, 800L, 800L),
    alt = setdiff(c("A", "C", "G", "T"), substr(fx$seq, 800L, 800L))[[1L]]
  )
}

af_haplotypes <- function(fx, avoid) {
  tibble::tibble(
    haplotype = c("h1", "h2"), freq = c(0.5, 0.5), chrom = "Chr1",
    pos = c(fx$pos, 800L), ref = c("A", substr(fx$seq, 800L, 800L)),
    alt = c("G", avoid$alt)
  )
}

test_that("(a) every scheme stops before the genome engine at a cheaper gate", {
  skip_if_not_installed("Rsamtools")
  fx <- af_fixture()
  genome <- marker_genome(
    system.file("extdata", "example_region.fa", package = "tidymarkers"),
    build = "TEST1"
  )
  genome$blast_db <- tempfile()
  file.create(genome$blast_db)

  for (sc in marker_schemes()$scheme) {
    seen <- new.env(parent = emptyenv())
    seen$blast <- 0L
    seen$batch <- 0L
    seen$products <- 0L
    # a four-base primer fails the shared `size` gate at cost 1, below every
    # chemistry's own gates and below the genome stage
    bad <- af_marker(sc, fx)
    bad$primers <- list(forward = "ACGT", reverse = fx$r)
    out <- NULL
    testthat::with_mocked_bindings(
      {
        out <- tidymarkers:::screen_system(list(bad = bad), genome)
      },
      screen_blast_hits = function(...) {
        seen$blast <- seen$blast + 1L
        NULL
      },
      pattern_hits_batch = function(...) {
        seen$batch <- seen$batch + 1L
        NULL
      },
      pcr_products_from_hits = function(...) {
        seen$products <- seen$products + 1L
        NULL
      },
      .package = "tidymarkers"
    )
    expect_equal(seen$blast, 0L, info = sc)
    expect_equal(seen$batch, 0L, info = sc)
    expect_equal(seen$products, 0L, info = sc)
    expect_equal(out$counters$genome_screens, 0L, info = sc)
    expect_equal(out$counters$blast_calls, 0L, info = sc)
    expect_equal(out$counters$dropped, 1L, info = sc)
  }
})

test_that("(b) every scheme screens a duplicate primer once", {
  genome <- af_genome(af_fixture()$seq)
  for (sc in marker_schemes()$scheme) {
    # the screen receives only a candidate that passed this scheme's gates, so
    # the witness must be a designed candidate (`h_candidate()`), not the bare
    # layer fixture: a dropped marker never reaches the de-duplication at all.
    marker <- h_candidate(sc)$marker
    seed <- unname(tidymarkers:::system_seed_primers(marker))
    captured <- new.env(parent = emptyenv())
    captured$patterns <- NULL
    real <- tidymarkers:::pattern_hits_batch
    out <- NULL
    testthat::with_mocked_bindings(
      {
        out <- tidymarkers:::screen_system(
          list(a = marker, b = marker), genome
        )
      },
      pattern_hits_batch = function(patterns, ...) {
        captured$patterns <- patterns
        real(patterns, ...)
      },
      .package = "tidymarkers"
    )
    for (one in unique(seed)) {
      expect_equal(sum(captured$patterns == one), 1L, info = sc)
    }
    # two markers x their seed primers, each sequence once
    expect_equal(out$counters$unique_primers, length(unique(seed)), info = sc)
    expect_equal(
      out$counters$duplicates, 2L * length(seed) - length(unique(seed)),
      info = sc
    )
  }
})

test_that("(c) every scheme treats an unknown gate as a failure, never a pass", {
  fx <- af_fixture()
  genome <- af_genome(fx$seq)
  expect_identical(tidymarkers:::marker_gate_answer(NA), "unknown")
  expect_identical(
    tidymarkers:::marker_gate_status(
      marker_gate("boom", 1, function(x) stop("engine missing")), NULL
    ),
    "unknown"
  )
  for (sc in marker_schemes()$scheme) {
    plan <- marker_plan(genome) +
      marker_targets(fx$snp) +
      marker_tech(schemes = sc)
    plan$gates <- list(marker_gate("unknown_gate", 1, function(row) NA))
    solve <- marker_solve(plan, flank = 150L, cores = 1L, progress = FALSE)
    expect_false(isTRUE(solve$report$ok[[1L]]), info = sc)
    expect_true(any(grepl(
      "gate `unknown_gate` answered `unknown`", solve$attempts$cause,
      fixed = TRUE
    )), info = sc)
  }
})

test_that("(d) every scheme consumes the traps, avoid set and haplotypes", {
  fx <- af_fixture()
  genome <- af_genome(fx$seq)
  avoid <- af_avoid(fx)
  hap <- af_haplotypes(fx, avoid)

  for (sc in marker_schemes()$scheme) {
    # 1. traps: no avoid/hap killer, so every scheme returns a marker whose
    #    trap layer is recorded as consumed (scope and population size).
    p_traps <- marker_plan(genome) +
      marker_targets(fx$snp) +
      marker_tech(schemes = sc) +
      marker_traps(af_traps(fx)) +
      marker_trap_policy("penalise")
    testthat::with_mocked_bindings(
      {
        solve <- marker_solve(p_traps, flank = 150L, cores = 1L, progress = FALSE)
        m <- solve$report$marker[[1L]]
        expect_true(isTRUE(solve$report$ok[[1L]]), info = sc)
        expect_identical(m$trap_scope, "plan", info = sc)
        expect_identical(as.integer(m$trap_n), 1L, info = sc)
      },
      marker_design_at = af_mock_designer(fx),
      .package = "tidymarkers"
    )

    # 2. avoid + haplotypes: the chemistry's own readout is named either on the
    #    returned marker or in the reason the marker was rejected.  A scheme
    #    that silently skipped the layer leaves neither.
    p_layers <- marker_plan(genome) +
      marker_targets(fx$snp) +
      marker_tech(schemes = sc) +
      marker_context(avoid = avoid)
    p_layers$haplotypes <- hap
    testthat::with_mocked_bindings(
      {
        solve <- marker_solve(p_layers, flank = 150L, cores = 1L, progress = FALSE)
        m <- solve$report$marker[[1L]]
        mode <- tidymarkers:::scheme_avoid_mode(sc)
        if (!is.null(m) && isTRUE(m$avoid_used)) {
          expect_identical(m$avoid_mode, mode, info = sc)
          expect_equal(nrow(m$layer_screen$avoid), 1L, info = sc)
          expect_equal(nrow(m$layer_screen$haplotypes), nrow(hap), info = sc)
        } else {
          expect_true(any(grepl(
            paste0("layer screen (", mode, ")"), solve$attempts$cause,
            fixed = TRUE
          )), info = sc)
        }
      },
      marker_design_at = af_mock_designer(fx),
      .package = "tidymarkers"
    )
  }
})

test_that("the assembly door refuses a fail or an unknown candidate", {
  expect_true(tidymarkers:::screen_require_pass("pass", "AS_ref"))
  expect_error(
    tidymarkers:::screen_require_pass("fail", "AS_ref"),
    "AS_ref"
  )
  expect_error(
    tidymarkers:::screen_require_pass("unknown", "COM"),
    "COM"
  )
})
