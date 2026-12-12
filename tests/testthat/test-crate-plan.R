# The crate is terminal: a plan carries the targets, their policy and the
# chemistries; marker_crate() only exports the solved run.

plan_fixture <- function(genome) {
  marker_plan(genome) +
    marker_crate_policy(dossier = scenario_file("j8_soy_dossier.tsv")) +
    marker_targets(scenario_file("j8_soy_gwas-loci.tsv")) +
    marker_targets(scenario_file("j8_soy_variants.tsv")) +
    marker_context(haplotypes = scenario_file("j8_soy_haplotypes.csv"))
}

test_that("a plan without tech defaults to KASP and keeps the lead target", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_genome.fa"))
  plan <- plan_fixture(genome)
  expect_null(plan$schemes)
  expect_false(plan$allow_linked_targets)

  dir <- withr::local_tempdir()
  marker_crate(plan, dir = dir, created = "2026-01-01T00:00:00Z")
  solved <- readRDS(file.path(dir, "artefact", "solved.rds"))
  expect_setequal(solved$schemes, tidymarkers:::KASP_TECH_PRESETS$kasp)
  expect_true(all(solved$report$scheme %in% tidymarkers:::KASP_TECH_PRESETS$kasp))

  record <- jsonlite::fromJSON(file.path(dir, "marker-crate.json"), simplifyVector = FALSE)
  expect_identical(record$selection$selected, list("soy_oc_locus"))
  selection <- utils::read.csv(file.path(dir, "selection.csv"), colClasses = "character")
  expect_identical(selection$pos[selection$status == "selected"], "100")
})

test_that("target policy and chemistries are plan layers, not crate flags", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_genome.fa"))
  plan <- marker_plan(genome) +
    marker_crate_policy(
      dossier = scenario_file("j8_soy_dossier.tsv"),
      allow_linked_targets = TRUE,
      ld_min = 0.5,
      maf_min = 0.3
    ) +
    marker_targets(scenario_file("j8_soy_gwas-loci.tsv")) +
    marker_targets(scenario_file("j8_soy_variants.tsv")) +
    marker_context(haplotypes = scenario_file("j8_soy_haplotypes.csv")) +
    marker_tech(schemes = "kasp")

  expect_true(plan$allow_linked_targets)
  expect_identical(plan$ld_min, 0.5)
  expect_identical(plan$maf_min, 0.3)
  expect_identical(tidymarkers:::plan_schemes(plan), "kasp")

  for (arg in c("allow_linked_targets", "ld_min", "maf_min", "chemistries", "schemes")) {
    args <- list(plan, dir = withr::local_tempdir())
    args[[arg]] <- if (arg == "schemes" || arg == "chemistries") "kasp" else TRUE
    expect_error(
      do.call(marker_crate, args),
      "move.*marker_targets.*marker_tech",
      info = arg
    )
  }

  dir <- withr::local_tempdir()
  marker_crate(plan, dir = dir, created = "2026-01-01T00:00:00Z")
  solved <- readRDS(file.path(dir, "artefact", "solved.rds"))
  expect_identical(solved$schemes, "kasp")
})

test_that("linked retry is opt-in through marker_crate_policy()", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_genome.fa"))
  gwas <- data.frame(
    locus = "soy_oc_locus", chrom = "Gm01", pos = 316L, ref = "G", alt = "A",
    population = "soybean_panel", genome_build = "Wm82.a4.v1",
    gwas_run = "GWAS-2026-11", maf = 0.4
  )
  variants <- data.frame(
    locus = "soy_oc_locus", chrom = "Gm01", pos = c(316L, 100L),
    ref = c("G", "C"), alt = c("A", "G"), population = "soybean_panel",
    maf = c(0.4, 0.3), ld_r2 = c(1, 1)
  )
  haplotypes <- data.frame(
    haplotype = c("H1", "H2"), freq = c(0.4, 0.6), chrom = "Gm01",
    pos = c(316L, 100L), ref = c("G", "C"), alt = c("A", "G")
  )
  build <- function(linked) {
    marker_plan(genome) +
      marker_crate_policy(allow_linked_targets = linked) +
      marker_targets(gwas) +
      marker_targets(variants) +
      marker_context(haplotypes = haplotypes)
  }

  # The lead sits in a sequence context where no AS primer survives; without
  # the opt-in the crate has no marker.  (Gm01:300 A>G used to fail here too and
  # is now designable, so the fixture moved to a locus that still does not.)
  expect_error(
    marker_crate(build(FALSE), dir = withr::local_tempdir(), created = "2026-01-01T00:00:00Z"),
    "designed no marker"
  )

  dir <- withr::local_tempdir()
  marker_crate(build(TRUE), dir = dir, created = "2026-01-01T00:00:00Z")
  solved <- readRDS(file.path(dir, "artefact", "solved.rds"))
  expect_identical(solved$report$pos, 100L)
  patent <- utils::read.csv(file.path(dir, "patent-markers.csv"), colClasses = "character")
  expect_identical(patent$target_source, "linked")
  expect_identical(patent$original_index_snp, "Gm01:316 G>A")
})

test_that("a supplied run is exported as-is, and a conflicting run is refused", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_genome.fa"))
  target <- tibble::tibble(chrom = "Gm01", pos = 100L, ref = "C", alt = "G")
  plan <- marker_plan(genome) + marker_targets(target) + marker_tech(schemes = "kasp")
  run <- marker_solve(plan, progress = FALSE)

  dir <- withr::local_tempdir()
  out <- write_marker_crate(plan, run, dir)
  expect_identical(out, dir)
  expect_true(file.exists(file.path(dir, "marker-crate.json")))
  expect_identical(readRDS(file.path(dir, "artefact", "solved.rds"))$report$ok, TRUE)

  expect_error(
    marker_crate(plan, run = run, dir = withr::local_tempdir(), flank = 10L),
    "already solved"
  )
  lax <- marker_plan(genome) + marker_targets(target) + marker_tech(schemes = "hrm")
  expect_error(
    marker_crate(lax, run = run, dir = withr::local_tempdir()),
    "supplied run used scheme"
  )
  expect_error(write_marker_crate(plan, "not a run", withr::local_tempdir()), "marker_solved")
})

test_that("the Omsk-style direct KASP call and the plan-native crate agree", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_genome.fa"))
  target <- tibble::tibble(chrom = "Gm01", pos = 100L, ref = "C", alt = "G")
  direct <- design_kasp_markers(genome, target, variants = target)

  dir <- withr::local_tempdir()
  plan <- marker_plan(genome) + marker_targets(target) + marker_tech(schemes = "kasp")
  marker_crate(plan, dir = dir, created = "2026-01-01T00:00:00Z")
  solved <- readRDS(file.path(dir, "artefact", "solved.rds"))

  expect_identical(direct$verdict[[1L]], if (solved$report$ok[[1L]]) "pass" else "fail")
  expect_identical(solved$schemes, "kasp")
  expect_identical(nrow(utils::read.csv(file.path(dir, "selection.csv"))), 1L)
})
