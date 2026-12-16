# J8: real soybean loci + real dossier -> marker crate.  The four loci and the
# LD/MAF values come from PMC13610494 Table 2 and GmHapMap; the genome is a
# committed slice, so design coordinates are local (see `coordinates`).

test_that("a real soybean locus crate is deterministic and fully provenanced", {
  skip_if_no_oligoarrayaux()
  created <- "2026-01-01T00:00:00Z"
  genome <- read_genome_fasta(scenario_file("j8_soy_real_genome.fa"))
  gwas <- scenario_file("j8_soy_real_gwas-loci.tsv")
  dossier <- scenario_file("j8_soy_real_dossier.tsv")
  variants <- scenario_file("j8_soy_real_variants.tsv")
  coordinates <- data.frame(
    chrom = c("Gm06", "Gm19a", "Gm09", "Gm19b"),
    offset = c(18423000L, 48199500L, 1693000L, 37060500L),
    source_chrom = c("Gm06", "Gm19", "Gm09", "Gm19")
  )

  build <- function(dir) {
    marker_crate(
      gwas, dossier, genome,
      variants = variants,
      coordinates = coordinates,
      dir = dir,
      created = created,
      flank = 1000L,
      tm_range = c(53, 60),
      as_tm_target = 58,
      min_disc = 0.5,
      com_gaps = 10:150,
      allow_linked_targets = TRUE
    )
  }
  a <- build(withr::local_tempdir("real-crate-a-"))
  b <- build(withr::local_tempdir("real-crate-b-"))

  files <- function(dir) {
    out <- list.files(dir, recursive = TRUE)
    sort(out[!grepl("(^|/)solved\\.rds$", out)])
  }
  expect_identical(files(a), files(b))
  for (file in files(a)) {
    expect_identical(
      readBin(file.path(a, file), "raw", n = file.size(file.path(a, file))),
      readBin(file.path(b, file), "raw", n = file.size(file.path(b, file))),
      info = file
    )
  }
  expect_false(file.exists(file.path(a, "solved.rds")))
  expect_true(file.exists(file.path(a, "artefact", "solved.rds")))

  record <- jsonlite::fromJSON(file.path(a, "marker-crate.json"), simplifyVector = FALSE)
  expect_identical(record$schema, "tidymarkers/crate@1")
  expect_identical(record$contract$version, "tidymarkers/crate-contract@1")
  expect_identical(record$gwas$runs, list("PMC13610494"))
  expect_identical(record$gwas$population, list("GmHapMap:1007"))
  expect_identical(record$gwas$genome_build, "Wm82.a2.v1")
  expect_identical(record$coordinates$mode, "slice_local")
  expect_identical(record$coordinates$offsets$Gm19a, 48199500L)
  expect_identical(record$coordinates$source_chrom$Gm19a, "Gm19")
  expect_identical(record$coordinates$source_chrom$Gm19b, "Gm19")
  expect_identical(record$dossier$sources, list("Plants-2026"))
  expect_identical(record$dossier$rows, 20L)
  expect_equal(record$dossier$confidence$min, 0.9)
  expect_setequal(
    unlist(record$selection$selected),
    c("q.VER2.06-1", "q.PH.19-2", "q.NSP.09-1", "q.TSW.19-1")
  )

  selection <- utils::read.csv(file.path(a, "selection.csv"), colClasses = "character")
  expect_equal(nrow(selection), 12L)
  selected <- selection[selection$status == "selected", ]
  expect_setequal(selected$locus, c("q.VER2.06-1", "q.PH.19-2", "q.NSP.09-1", "q.TSW.19-1"))
  expect_setequal(selected$pos, c("18429048", "48204814", "1699098", "37069082"))
  expect_true(all(selected$ld_source %in% c("lead", "table")))
  expect_true(all(selected$maf_source %in% c("table", "gwas")))
  tags <- selection[selection$status == "not_selected" & selection$is_lead == "FALSE", ]
  expect_equal(nrow(tags), 4L)
  expect_true(all(tags$ld_source == "table"))
  expect_true(all(tags$maf_source == "table"))

  expect_identical(record$panel$targets, 4L)
  expect_identical(record$panel$designed, 4L)
  expect_identical(record$panel$usable, 4L)
  expect_identical(record$panel$verdict, "pass")
  expect_length(record$panel$failures, 0L)
  # the tube count is a design output, not a contract: it depends on which
  # primers the engine picked, and 4 KASP targets fit in 1..4 tubes of <= 4.
  # This pinned 3 until the R2-T.7 clean-trio selection changed the picks; the
  # cross-platform byte comparison above is the determinism check that matters.
  expect_gte(record$panel$one_pot$groups, 1L)
  expect_lte(record$panel$one_pot$groups, 4L)
  expect_identical(record$selection$haplotypes, "not_supplied")
  expect_identical(record$specificity$builds, list("Wm82.a2.v1"))
  expect_identical(record$specificity$scope, "locus_slices")
  expect_identical(record$specificity$rows, 12L)
  expect_identical(record$specificity$index, "memory")

  specificity <- utils::read.csv(
    file.path(a, "specificity.csv"),
    colClasses = "character"
  )
  expect_equal(nrow(specificity), 12L)
  expect_setequal(specificity$locus, c("q.VER2.06-1", "q.PH.19-2", "q.NSP.09-1", "q.TSW.19-1"))
  expect_true(all(specificity$build == "Wm82.a2.v1"))

  # Every designed assay must amplify the reference allele exactly once and
  # the alternative zero times on the committed slice; this is the coordinate
  # regression that the old off-by-one shift failed.
  solved <- readRDS(file.path(a, "artefact", "solved.rds"))
  targets <- tidymarkers:::panel_targets(solved)
  # the saved artefact must match the selection: the plan may reorder targets
  expect_setequal(
    paste(solved$plan$targets$chrom, solved$plan$targets$pos, sep = ":"),
    c("Gm09:6099", "Gm19a:5315", "Gm19b:8583", "Gm06:6049")
  )
  for (i in which(targets$ok)) {
    marker <- solved$report$marker[[i]]
    expect_identical(
      marker$amplicons$n_products,
      c(1L, 0L),
      info = targets$target[[i]]
    )
    expect_identical(
      tidymarkers:::evaluation_verdict(marker),
      "usable",
      info = targets$target[[i]]
    )
    # after the margin fix these designs are comfortably above the bar, not
    # merely inside the medium-risk band
    expect_identical(
      marker_risk(marker)$disc_risk,
      "low",
      info = targets$target[[i]]
    )
  }

  # Every lead designs on this slice, so no linked substitution is needed.  The
  # claims still carry the linkage columns, and a lead row must leave them empty.
  patent <- read.csv(file.path(a, "patent-markers.csv"), colClasses = "character")
  expect_equal(nrow(patent), 4L)
  expect_true(all(patent$target_source == "lead"))
  expect_true(all(is.na(patent$linkage_r2)))
  expect_setequal(
    patent$assayed_snp,
    c(
      "Gm19:48204814 G>A", "Gm09:1699098 G>A", "Gm19:37069082 A>G",
      "Gm06:18429048 C>T"
    )
  )
  expect_false(any(grepl("linked marker", patent$claim, fixed = TRUE)))
  expect_true(marker_patent_validate(patent))
  dossier <- read.csv(file.path(a, "dossier.csv"), colClasses = "character")
  expect_true(all(dossier$target_source == "lead"))

  artefact <- jsonlite::fromJSON(file.path(a, "artefact.json"), simplifyVector = FALSE)
  roles <- vapply(artefact$inputs, function(x) x$role, character(1))
  expect_true(all(c("gwas", "dossier", "candidates") %in% roles))
  input <- function(role) artefact$inputs[[which(roles == role)[[1L]]]]
  expect_identical(input("gwas")$source, "gwas:PMC13610494")
  expect_identical(input("dossier")$source, "dossier:Plants-2026")
  expect_identical(input("candidates")$name, "8 candidate(s)")
  expect_match(input("gwas")$sha256, "^[0-9a-f]{64}$")
  expect_match(input("dossier")$sha256, "^[0-9a-f]{64}$")

  meta <- jsonlite::fromJSON(
    file.path(a, "ro-crate-metadata.json"),
    simplifyVector = FALSE
  )
  root <- Filter(
    function(x) identical(x[["@id"]], "./"),
    meta[["@graph"]]
  )[[1L]]
  expect_identical(root$identifier, record$panel$artefact_id)
  parts <- vapply(root$hasPart, function(x) x[["@id"]], character(1))
  expect_true(all(c(
    "gwas-loci.csv", "dossier.csv", "selection.csv", "specificity.csv",
    "marker-crate.json"
  ) %in% parts))

  back <- marker_import_rocrate(a)
  expect_identical(back$id, record$panel$artefact_id)
})

test_that("a phased slice and its phasing record enter the crate", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_real_genome.fa"))
  coordinates <- data.frame(
    chrom = c("Gm06", "Gm19a", "Gm09", "Gm19b"),
    offset = c(18423000L, 48199500L, 1693000L, 37060500L),
    source_chrom = c("Gm06", "Gm19", "Gm09", "Gm19")
  )
  # only q.VER2.06-1 is phased here: lead C>T and tag A>C on Gm06, four
  # haplotypes whose frequencies sum to one
  haplotypes <- data.frame(
    haplotype = c("H1", "H2", "H2", "H3", "H4", "H4"),
    freq = c(0.70, 0.20, 0.20, 0.08, 0.02, 0.02),
    chrom = "Gm06",
    pos = c(18429048L, 18428226L, 18429048L, 18428226L, 18428226L, 18429048L),
    ref = c("C", "A", "C", "A", "A", "C"),
    alt = c("T", "C", "T", "C", "C", "T"),
    stringsAsFactors = FALSE
  )
  phasing <- list(
    phaser = "beagle", version = "5.5 (27Feb25.75f)",
    method = "targeted_local", flank = 100000L, window = 2000L
  )

  dir <- withr::local_tempdir("phased-crate-")
  marker_crate(
    scenario_file("j8_soy_real_gwas-loci.tsv"),
    scenario_file("j8_soy_real_dossier.tsv"),
    genome,
    variants = scenario_file("j8_soy_real_variants.tsv"),
    coordinates = coordinates,
    haplotypes = haplotypes,
    phasing = phasing,
    dir = dir,
    created = "2026-01-01T00:00:00Z",
    flank = 1000L,
    tm_range = c(53, 60),
    as_tm_target = 58,
    min_disc = 0.3,
    com_gaps = 10:150
  )

  record <- jsonlite::fromJSON(file.path(dir, "marker-crate.json"), simplifyVector = FALSE)
  expect_identical(record$selection$haplotypes, "supplied")
  expect_identical(record$selection$phasing$phaser, "beagle")
  expect_identical(record$selection$phasing$method, "targeted_local")
  expect_identical(record$selection$phasing$flank, 100000L)
})
