# =============================================================================
#  The frozen cohort's primer trio does not move
# =============================================================================
#  ADR 0232: the frozen cohort (Omsk 51, KASP 60, rht-system, TAIR10) stays
#  byte-identical; a difference is a regression, not a speedup.  Phase E deleted
#  `design_common_primers(n=)`, which widened the COM pool and moved the TAIR10
#  trio by one base on every arm.  The bound is back as an internal slice; this
#  test pins the trio the cohort's oracle case returns, so a future widening
#  fails here instead of silently changing the evidence.

test_that("the TAIR10 oracle case keeps its frozen primer trio", {
  skip_if_no_oligoarrayaux()
  genome <- marker_genome(
    system.file("extdata", "example_region.fa", package = "tidymarkers"),
    build = "TEST1"
  )
  genome$bowtie_index <- marker_bowtie_index(
    genome,
    basename = tempfile("cohort-freeze-"), threads = 1L
  )
  alleles <- data.frame(
    allele = c("fixture-T", "fixture-C"),
    chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C"), role = c("ref", "alt")
  )
  plan <- marker_plan(genome) + marker_tech(schemes = "kasp")
  system <- suppressWarnings(
    design_system(alleles, context = plan, flank = 150L, cores = 1L, progress = FALSE)
  )

  expect_identical(system$ref_arm[["kasp"]], "GACGATTACTCTTGAGGTGGAGGGT")
  expect_identical(system$com[["kasp"]], "TTTGTCTTGGATCTTGGCCTTGACG")
  alt_arm <- system$arms$primer[system$arms$role == "alt"]
  expect_identical(alt_arm, "GACGATTACTCTTGAGGTGGAGGGC")
  expect_identical(
    unname(system$allele_matrix$kasp[["fixture-C"]]["fixture-C", "ALT"]), 67L
  )

  # the one screen, its de-duplication and the gate drop are the cohort's
  expect_identical(system$screen$genome_screens, 1L)
  # the cohort runs on a bowtie index: one genome screen, no BLAST query. The
  # counter is measured at the engine (25666a80), so the old literal 1 is wrong
  expect_identical(system$screen$blast_calls, 0L)
  # the batch covers every candidate's primers since the suite wave (one BLAST,
  # more patterns): 3/0 measured before it, 56/1 after; the trio above did not
  # move
  expect_identical(system$screen$unique_primers, 56L)
  expect_identical(system$screen$duplicates, 1L)
  expect_identical(system$screen$dropped, 0L)
})
