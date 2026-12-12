# Wave 2026-12-12 #3: the silent drops reported by wave #2.
# Each item of the wave gets its own section; a section names the drop, the
# decision (represent it, or refuse it by name) and the observable.

## 1. marker_design_at() no longer drops a knob a designer does not declare ----

test_that("a designer without `...` refuses an undeclared knob by name", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 100L)))
  snp <- tibble::tibble(chrom = "Chr1", pos = 50L, ref = "A", alt = "C")
  expect_error(
    tidymarkers:::marker_design_at(genome, snp, "caps", not_a_caps_knob = 1L),
    "not_a_caps_knob",
    class = "marker_unused_knob"
  )
})

test_that("a designer with `...` receives every knob", {
  knobs <- tidymarkers:::design_knobs_for("arms", list(flank = 200L, custom = 1L))
  expect_identical(knobs$unsupported, character(0))
  expect_identical(knobs$used, list(flank = 200L, custom = 1L))
})

test_that("solve_one records a knob the scheme cannot take instead of dropping it", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 100L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = 50L, ref = "A", alt = "C") +
    marker_tech(schemes = "caps")
  cache <- new.env(parent = emptyenv())
  res <- testthat::with_mocked_bindings(
    tidymarkers:::solve_one(
      plan, plan$targets, "caps", list(not_a_caps_knob = 1L), cache
    ),
    marker_design_at = function(...) NULL,
    .package = "tidymarkers"
  )
  expect_true("unsupported" %in% names(res$attempts))
  expect_identical(res$attempts$unsupported[[1L]], "not_a_caps_knob")
})

## 5. Every terminal asks about the whole chain ---------------------------------

test_that("marker_export, marker_plot, marker_explain, system_graph and marker_crate refuse an unknown entry", {
  bad <- list(not_a_chain_entry = list(n = 1L))

  solved <- structure(
    list(report = tibble::tibble(), attempts = tibble::tibble(), chain = bad),
    class = "marker_solved"
  )
  expect_error(marker_export(solved), class = "marker_unrepresented_input")
  expect_error(marker_plot(solved), class = "marker_unrepresented_input")

  chk <- tibble::tibble(criterion = "AS Tm (C)", status = "pass", reason = "ok")
  attr(chk, "chain") <- bad
  expect_error(marker_explain(chk), class = "marker_unrepresented_input")

  sys <- structure(list(system = tibble::tibble(), markers = list(), chain = bad),
    class = "marker_system"
  )
  expect_error(system_graph(sys), class = "marker_unrepresented_input")

  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 100L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = 50L, ref = "A", alt = "C")
  plan$layers <- list(list(entry = "not_a_chain_entry", received = list(n = 1L)))
  expect_error(marker_crate(plan), class = "marker_unrepresented_input")
})

test_that("marker_explain carries the chain it checked", {
  chk <- tibble::tibble(criterion = "AS Tm (C)", status = "pass", reason = "ok")
  chain <- list(targets = list(n = 1L))
  attr(chk, "chain") <- chain
  out <- marker_explain(chk)
  expect_identical(attr(out, "chain"), chain)
})


## 4. design_system() merges the context avoid set, it does not drop it ---------

test_that("design_system merges the context avoid set with the allele-derived one", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  context <- marker_plan(genome) + marker_context(avoid = tibble::tibble(
    haplotype = "context_off", freq = NA_real_, chrom = "Chr4",
    pos = 2844L - 120L, ref = "A", alt = "G"
  ))
  sys <- design_system(
    alleles,
    context = context,
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_equal(nrow(sys$plan$avoid), 1L)
  expect_true((2844L - 120L) %in% sys$plan$avoid$pos)
  expect_match(sys$provenance$avoid_source, "context")
})


## 3. A trap layer a chemistry cannot screen is recorded, not silently skipped --

test_that("a non-assay marker records the trap layer it cannot screen", {
  plan <- marker_plan(Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 100L))))
  plan$traps <- list(lead = tibble::tibble(homolog_id = "hom1"))
  plan$trap_max_mismatch <- 1L
  caps <- structure(list(scheme = "caps"), class = c("marker_caps", "marker"))

  out <- tidymarkers:::marker_apply_traps(caps, plan, target_id = "lead")
  expect_identical(out$trap_scope, "target")
  expect_identical(out$trap_n, 1L)
  expect_match(out$trap_note, "not screened")
  expect_s3_class(out$trap_unrepresented, "marker_unrepresented_input")
  expect_false(out$trap_unrepresented$represented)
  expect_identical(out$trap_unrepresented$class, "marker_caps")
})


## 2. Every chemistry declares how it reads an avoid template -------------------

test_that("every scheme has a declared avoid readout mode", {
  modes <- vapply(marker_schemes()$scheme, tidymarkers:::scheme_avoid_mode, character(1))
  expect_setequal(unique(modes), c("efficiency", "fragment", "presence", "melt", "size"))
  expect_identical(tidymarkers:::scheme_avoid_mode("kasp"), "efficiency")
  expect_identical(tidymarkers:::scheme_avoid_mode("caps"), "fragment")
  expect_identical(tidymarkers:::scheme_avoid_mode("hrm"), "melt")
  expect_identical(tidymarkers:::scheme_avoid_mode("sanger"), "size")
  expect_identical(tidymarkers:::scheme_avoid_mode("taqman"), "presence")
})

test_that("a plan that names a chemistry now solves its avoid set, not refuses it", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 100L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = 50L, ref = "A", alt = "C") +
    marker_tech(schemes = "caps") +
    marker_context(avoid = tibble::tibble(
      haplotype = "other", freq = NA_real_, chrom = "Chr1",
      pos = 50L, ref = "A", alt = "G"
    ))
  res <- marker_solve(plan, progress = FALSE)
  expect_s3_class(res, "marker_solved")
  expect_false(any(res$attempts$cause %in% tidymarkers:::avoid_unread_cause()))
})

test_that("the default ladder attempts an avoid-carrying chemistry and screens it", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  loci <- tibble::tibble(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
  avoid <- tibble::tibble(
    haplotype = "paralog", freq = NA_real_, chrom = "Chr4",
    pos = 2844L - 120L, ref = "A", alt = "G"
  )
  plan <- marker_plan(genome) + marker_targets(loci) +
    marker_context(avoid = avoid)
  res <- tidymarkers:::solve_one(
    plan, plan$targets, c("kasp", "caps"),
    list(flank = 150L, strands = "+", cores = 1L),
    new.env(parent = emptyenv()),
    all = TRUE
  )
  expect_true(res$ok)
  expect_identical(res$marker$avoid, plan$avoid)
  expect_true(isTRUE(res$marker$avoid_used))
  expect_false(any(res$attempts$cause %in% tidymarkers:::avoid_unread_cause()))
  caps <- res$attempts[res$attempts$scheme == "caps", , drop = FALSE]
  expect_equal(nrow(caps), 1L)
})
