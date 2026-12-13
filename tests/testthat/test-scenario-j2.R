# J2: a VCF batch becomes one plan, then a solved object, checks and CSV.
# ADR 0008: the plan grammar is the only bridge from the reads to the report.

test_that("J2: VCF to a solved batch with checks and exported tables", {
  skip_if_no_oligoarrayaux()
  scenario_timer("J2")
  genome <- read_genome_fasta(scenario_file("j1_genome.fa"))
  variants <- scenario_step(
    "J2", "ingest", "variants",
    read_variants_vcf(scenario_file("j2_loci.vcf"))
  )
  expect_scenario_class(variants, "variants")
  expect_equal(nrow(variants), 2L)

  solved <- scenario_step(
    "J2", "design", "solved",
    suppressWarnings(marker_solve(
      marker_plan(genome) + marker_targets(variants) + marker_tech(schemes = "kasp"),
      flank = 150L, progress = FALSE
    ))
  )
  expect_scenario_class(solved, "marker_solved")
  expect_equal(nrow(solved$report), 2L)
  # both loci yield a marker; the relaxed pairing is reported through the warn
  # verdict, not by dropping the locus from the solved report
  expect_true(all(solved$report$ok))
  expect_equal(length(solved$report$marker), 2L)
  # A>C has no published Kwok class, so the 3' mismatch check is not
  # evaluated and ADR 0202 leaves it unknown (neither safety nor failure).
  m <- solved$report$marker[solved$report$pos == 300L][[1L]]
  status <- evaluation_row_status(marker_design_checks(m))
  expect_gte(sum(status == "unknown"), 1L)
  # R2-T.7's multiplex-clean beam picks a pairing whose COM Tm is below the
  # AS Tm at this locus, a real failing check: the verdict is `doomed`.
  expect_equal(evaluation_verdict(m), "doomed")

  checks <- scenario_step("J2", "checks", "solved", marker_design_checks(solved))
  expect_equal(
    sort(unique(checks$label)),
    sort(solved$report$label[solved$report$ok])
  )
  expect_true(all(c("label", "criterion", "pass") %in% names(checks)))
  expect_gt(nrow(checks), 0L)

  dir <- withr::local_tempdir(pattern = "scenario-j2")
  scenario_step("J2", "artefact", "tables", marker_export(solved, dir, artefact = FALSE))
  expect_true(all(c("markers.csv", "attempts.csv", "primers.csv", "solved.rds") %in% list.files(dir)))
})
