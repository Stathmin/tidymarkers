# The layer separation (wave 2026-12-12 #3, item 6): a target has a *kind*
# (substitution / indel), a chemistry is what reads it, "multi" is a system and
# "lax" is a relaxed preset.  The old ids stay as deprecated aliases.

test_that("snp, indel, multi and lax are not chemistries any more", {
  reg <- marker_schemes()
  expect_false(any(c("snp", "indel", "multi", "lax") %in% reg$scheme))
  # the chemistry registry the brief keeps
  expect_true(all(
    c(
      "kasp", "caps", "arms", "hrm", "asq", "taqman", "dpcr", "sanger",
      "snapshot", "crispr", "lamp", "rpa", "ssr", "indel_size", "duplex", "castpcr"
    ) %in% reg$scheme
  ))
  expect_true("primer" %in% reg$scheme)
  # kasp is the one KASP chemistry row
  expect_equal(sum(reg$scheme == "kasp"), 1L)
})

test_that("every old scheme id warns once and maps to a chemistry", {
  tidymarkers:::scheme_alias_reset()
  seen <- list()
  expect_warning(
    seen$snp <- tidymarkers:::resolve_scheme("snp"),
    class = "marker_scheme_deprecated"
  )
  expect_identical(seen$snp$scheme, "kasp")
  expect_identical(seen$snp$kind, "substitution")
  # the warning is once per id per session
  expect_silent(tidymarkers:::resolve_scheme("snp"))
  expect_warning(
    seen$indel <- tidymarkers:::resolve_scheme("indel"),
    class = "marker_scheme_deprecated"
  )
  expect_identical(seen$indel$kind, "indel")
  expect_warning(
    seen$multi <- tidymarkers:::resolve_scheme("multi"),
    class = "marker_scheme_deprecated"
  )
  expect_identical(seen$multi$preset, "multi")
  expect_warning(
    seen$lax <- tidymarkers:::resolve_scheme("lax"),
    class = "marker_scheme_deprecated"
  )
  expect_identical(seen$lax$preset, "lax")
  # a canonical id is returned unchanged and is not deprecated
  resolve <- NULL
  expect_silent(resolve <- tidymarkers:::resolve_scheme("kasp"))
  expect_identical(resolve$scheme, "kasp")
  expect_null(resolve$kind)
  # an unknown id is still a refusal
  expect_error(tidymarkers:::resolve_scheme("bogus"), "Unknown")
})

test_that("marker_scheme() answers an alias with the kasp row", {
  tidymarkers:::scheme_alias_reset()
  expect_warning(row <- marker_scheme("snp"), class = "marker_scheme_deprecated")
  expect_identical(row$scheme, "kasp")
  expect_identical(row$family, "kasp")
})

test_that("marker_targets() infers and stores the target kind", {
  sub <- marker_plan(
    Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 20L)))
  ) +
    marker_targets(chrom = "Chr1", pos = 1L, ref = "A", alt = "G")
  expect_identical(sub$targets$kind, "substitution")

  ins <- marker_plan(
    Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 20L)))
  ) +
    marker_targets(chrom = "Chr1", pos = 1L, ref = "A", alt = "AT")
  expect_identical(ins$targets$kind, "indel")

  explicit <- marker_plan(
    Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 20L)))
  ) +
    marker_targets(chrom = "Chr1", pos = 1L, ref = "A", alt = "G", kind = "indel")
  expect_identical(explicit$targets$kind, "indel")
})

test_that("marker_tech() maps an old scheme id to chemistry, kind and preset", {
  tidymarkers:::scheme_alias_reset()
  g <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 20L)))
  expect_warning(
    indel <- marker_plan(g) + marker_tech(schemes = "indel"),
    class = "marker_scheme_deprecated"
  )
  expect_identical(indel$schemes, "kasp")
  expect_identical(indel$kind, "indel")
  lax <- marker_plan(g) + marker_tech(preset = "lax")
  expect_identical(lax$preset, "lax")
  expect_identical(lax$schemes, "kasp")
})

test_that("preset lax is the old relaxed ladder, not a scheme", {
  p <- tidymarkers:::lax_preset()
  expect_identical(p$gates, KASP_GATES_LAX)
  expect_identical(p$relax, KASP_RELAX_LAX)
  expect_identical(p$designer, "design_lax_marker_engine")
  expect_true("lax" %in% names(KASP_TECH_PRESETS))
  expect_identical(KASP_TECH_PRESETS[["lax"]], "kasp")
})

test_that("an indel target designs on kasp with kind = 'indel'", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr4", pos = 2844L, ref = "T", alt = "TA") +
    marker_tech(schemes = "kasp")
  expect_identical(plan$targets$kind, "indel")
  solved <- marker_solve(plan, flank = 150L, cores = 1L, progress = FALSE)
  expect_true(solved$report$ok[[1L]])
  expect_identical(solved$report$scheme[[1L]], "kasp")
  expect_identical(solved$report$marker[[1L]]$kind, "indel")
})

test_that("a substitution target designs on kasp", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C") +
    marker_tech(schemes = "kasp")
  expect_identical(plan$targets$kind, "substitution")
  solved <- marker_solve(plan, flank = 150L, cores = 1L, progress = FALSE)
  expect_true(solved$report$ok[[1L]])
  expect_identical(solved$report$marker[[1L]]$kind, "substitution")
})

test_that("design_system covers the multi-allelic case that used to be 'multi'", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt_c", "alt_a"),
    chrom = "Chr4", pos = c(2844L, 2844L, 2844L),
    ref = c("T", "T", "T"), alt = c("T", "C", "A")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_s3_class(sys, "marker_system")
  expect_equal(nrow(sys$system), 3L)
  expect_true(all(c("alt_c", "alt_a") %in% sys$system$allele))
  expect_false(any(c("snp", "multi") %in% sys$system$scheme))
})
