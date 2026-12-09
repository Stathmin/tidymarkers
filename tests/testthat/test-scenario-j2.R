# J2: a VCF batch report continues as a typed object, then checks and CSV.
# ADR 0008: `as_marker_solved()` is the only bridge from the report.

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

  report <- scenario_step(
    "J2", "design", "report",
    suppressWarnings(design_kasp_markers(genome, variants, flank = 150L))
  )
  expect_scenario_class(report, "marker_batch")
  expect_identical(
    names(report),
    c(
      "chrom", "pos", "ref", "alt", "type", "strand", "amplicon",
      "discrimination", "n_fail", "n_unknown",
      "trap_scope", "trap_n", "trap_hits_n", "verdict", "note",
      "reason", "reason_kind"
    )
  )
  expect_true(all(report$verdict %in% c("pass", "warn", "unknown")))
  # A>C has no published Kwok class, so the 3' mismatch check is not
  # evaluated and ADR 0202 leaves it unknown (neither safety nor failure).
  expect_equal(report$n_unknown[report$pos == 300L], 1L)
  # ...but R2-T.7's multiplex-clean beam now picks a pairing whose COM Tm is
  # below the AS Tm at this locus, a real failing check: the verdict is `warn`.
  expect_equal(report$verdict[report$pos == 300L], "warn")
  expect_equal(report$reason_kind[report$pos == 300L], "checks")
  expect_match(report$reason[report$pos == 300L], "failed check", fixed = TRUE)

  solved <- scenario_step("J2", "design", "solved", as_marker_solved(report))
  expect_scenario_class(solved, "marker_solved")
  expect_equal(nrow(solved$report), 2L)
  # both loci yield a marker; the relaxed pairing is reported through the warn
  # verdict, not by dropping the locus from the solved report
  expect_equal(sum(solved$report$ok), 2L)
  expect_equal(length(solved$report$marker), 2L)
  expect_null(solved$plan)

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
