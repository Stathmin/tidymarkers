# =============================================================================
#  test-locus-crate.R  --  the dossier -> panel -> index -> RO-Crate chain
# =============================================================================
#  The fixture is real soybean data: two windows of GCF_000004515.6 around
#  loci from the worked panel, with dossiers in Merovingen's contract.  The
#  crate must read them, check the alleles against the genome, design both
#  markers, grade them through a genome_index, and pack the run; the second
#  half of the file pins the run's determinism and the dossier's edge cases.
#
#  Coordinates are window-relative (see the dossier gaps), so this file tests
#  the chain, not an assembly address.
# =============================================================================
# The crate runs marker_design_panel(), whose AS ranking needs OligoArrayAux
# (pcr_efficiency); without it the panel cannot choose a survivor, so the
# chain is not testable.  CI installs the tool on Linux and Windows.
skip_if_no_oligoarrayaux()

locus_crate_dir <- function() {
  system.file("extdata", "locus-crate", "soybean", package = "tidymarkers", mustWork = TRUE)
}

locus_crate_genome <- function() {
  read_genome_fasta(file.path(locus_crate_dir(), "soybean_windows.fa"))
}

# one crate serves the read-only assertions: four builds would be four times the
# cost for the same bytes
locus_crate_built <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- marker_locus_crate(
        locus_crate_dir(), locus_crate_genome(),
        dir = tempfile("locus-crate-"), created = "2026-01-01T00:00:00Z"
      )
    }
    cache
  }
})

test_that("a dossier reads into one row per locus, with its alleles", {
  dossier <- marker_locus_dossier(locus_crate_dir())
  expect_s3_class(dossier, "locus_dossiers")
  expect_equal(nrow(dossier$loci), 2L)
  expect_setequal(dossier$loci$label, c("AGP10_branch_chr6_13.30Mb", "AGP9_habit_chr19_44.43Mb"))
  expect_equal(dossier$build, "GCF_000004515.6#window")
  expect_equal(dossier$species_taxid, "3847")
  expect_true(all(nchar(dossier$loci$ref) == 1L))
  expect_true(all(nchar(dossier$loci$alt) == 1L))
  expect_equal(dossier$loci$pos, c(25001L, 25001L))
  # the FASTA and the dossier hashes are the record, not a temp path
  expect_true(all(file.exists(dossier$paths)))
})

test_that("a dossier that names no allele is refused, not completed", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$associations <- list()
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(marker_locus_dossier(path), "names no allele", class = "rlang_error")
})

test_that("a dossier position is whole in its spelling, not truncated", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$locus$bp <- 25001.5
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(marker_locus_dossier(path), "positive whole number", class = "rlang_error")

  doc$locus$bp <- 25001
  doc$associations[[1]]$bp <- 25001.5
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(marker_locus_dossier(path), "positive whole number", class = "rlang_error")
})

test_that("a dossier that disagrees about the chromosome is refused", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  path <- withr::local_tempfile(fileext = ".json")

  doc$associations[[1]]$chrom <- "19"
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(marker_locus_dossier(path), "locus chromosome", class = "rlang_error")

  # `Chr6` and `6` are the same chromosome name
  doc$associations[[1]]$chrom <- "Chr6"
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_no_error(marker_locus_dossier(path))

  # so are `chromosome6` and `6`: one normaliser, not a local prefix strip
  doc$associations[[1]]$chrom <- "chromosome6"
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_no_error(marker_locus_dossier(path))
})

test_that("a dossier that names no chromosome is refused, not compared", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  path <- withr::local_tempfile(fileext = ".json")

  # a blank statement is not a statement: the association agrees with nothing,
  # so the old path reported a disagreement that named the wrong record
  for (blank in c("", " ")) {
    doc$locus$chrom <- blank
    writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
    expect_error(
      marker_locus_dossier(path),
      "no chromosome name",
      class = "rlang_error"
    )
  }
})

test_that("a dossier with the wrong schema is refused by name", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$schema <- "gwas-locus-dossier-v0"
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(marker_locus_dossier(path), "gwas-locus-dossier-v1")
})

test_that("a dossier that holds no record is refused by its path (ZV198)", {
  path <- withr::local_tempfile(fileext = ".json")
  fs::file_create(path)
  expect_error(marker_locus_dossier(path), "is empty", fixed = TRUE)
  expect_error(marker_locus_dossier(path), fs::path_file(path), fixed = TRUE)

  readr::write_lines("{oops", path)
  expect_error(marker_locus_dossier(path), "not JSON this reader can parse", fixed = TRUE)
  expect_error(marker_locus_dossier(path), fs::path_file(path), fixed = TRUE)
})

test_that("the crate runs the chain on the soybean fixture", {
  crate <- locus_crate_built()
  expect_s3_class(crate, "marker_locus_crate")
  files <- list.files(crate$crate, recursive = TRUE)
  expect_true(all(c(
    "ro-crate-metadata.json", "artefact.json", "provenance.json",
    "specificity.csv", "specificity-verdict.csv", "multiplex.csv",
    "multiplex-policy.csv", "dossier/AGP10_branch_chr6_13.30Mb.json"
  ) %in% files))
  # both loci designed, and both graded through the index
  expect_true(all(crate$panel$targets$ok))
  expect_equal(nrow(crate$specificity$scan), 4L)
  expect_true(all(crate$specificity$scan$build == "GCF_000004515.6#window"))
  expect_equal(nrow(crate$specificity$verdict), 2L)
  expect_true(all(crate$specificity$verdict$verdict %in% c("pass", "fail", "unknown")))
  # a designed pair must be found at its own locus; the reverse-complement bug
  # in locus_pair_products() turned every verdict into "fail" with 0 tolerated.
  expect_true(any(crate$specificity$verdict$verdict == "pass"))
  # the one-pot grouping is the panel's, carried into the crate
  expect_equal(nrow(readr::read_csv(file.path(crate$crate, "multiplex.csv"), show_col_types = FALSE)), 2L)
  # provenance names the dossiers the run came from
  prov <- jsonlite::fromJSON(file.path(crate$crate, "provenance.json"), simplifyVector = FALSE)
  expect_equal(prov$contract, "gwas-locus-dossier-v1")
  expect_equal(prov$steps$dossier$n_loci, 2L)
  expect_true(prov$steps$dossier$alleles_checked)
})

test_that("the crate metadata keeps the artefact and adds the dossier", {
  crate <- locus_crate_built()
  meta <- jsonlite::fromJSON(file.path(crate$crate, "ro-crate-metadata.json"), simplifyVector = FALSE)
  graph <- meta[["@graph"]]
  ids <- vapply(graph, function(e) as.character(e[["@id"]]), character(1))
  expect_true("dossier/AGP10_branch_chr6_13.30Mb.json" %in% ids)
  root <- graph[[match("./", ids)]]
  derived <- vapply(root[[paste0(PROV_NS, "wasDerivedFrom")]], `[[`, character(1), "@id")
  expect_true(all(crate$provenance$files[grepl("^dossier/", crate$provenance$files)] %in% derived))
  # every declared member is carried and hashed
  members <- ids[!startsWith(ids, "#") & ids != "ro-crate-metadata.json" & ids != "./"]
  expect_true(all(file.exists(file.path(crate$crate, members))))
})

test_that("a crate imports back as the artefact it carries", {
  crate <- locus_crate_built()
  back <- marker_import_rocrate(crate$crate)
  expect_s3_class(back, "marker_artefact")
  expect_identical(back$id, crate$artefact$id)
})

test_that("two runs are byte-identical", {
  genome <- locus_crate_genome()
  one <- marker_locus_crate(
    locus_crate_dir(), genome,
    dir = withr::local_tempdir(), created = "2026-01-01T00:00:00Z"
  )
  two <- marker_locus_crate(
    locus_crate_dir(), genome,
    dir = withr::local_tempdir(), created = "2026-01-01T00:00:00Z"
  )
  files <- list.files(one$crate, recursive = TRUE)
  expect_identical(files, list.files(two$crate, recursive = TRUE))
  hashes <- vapply(files, function(f) hash_file(file.path(one$crate, f)), character(1))
  hashes_two <- vapply(files, function(f) hash_file(file.path(two$crate, f)), character(1))
  expect_identical(hashes, hashes_two)
})

test_that("a dossier allele the genome does not carry is refused", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$associations[[1L]]$ref <- "T"
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(
    marker_locus_crate(path, locus_crate_genome(), dir = withr::local_tempdir()),
    "does not carry the dossier's REF allele",
    class = "tidymarkers_locus_allele_error"
  )
})

test_that("a dossier in assembly coordinates is designed in the window (offset)", {
  # The fixture window starts at assembly 13278311: window base 1 is that base,
  # so the locus at assembly 13303311 is window base 25001.  Before this was
  # applied the panel designed one offset away from the allele and the pair
  # scan returned no product at all.
  genes <- marker_locus_dossier(locus_crate_dir())
  chr6 <- genes$loci[genes$loci$label == "AGP10_branch_chr6_13.30Mb", ]
  expect_equal(chr6$pos, 25001L)
  expect_equal(chr6$pos_assembly, 13303311L)
  expect_equal(chr6$pos_assembly - chr6$pos + 1L, chr6$window_start)

  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$locus$bp <- 13303311
  doc$associations[[1L]]$bp <- 13303311
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)

  assembled <- marker_locus_dossier(path)
  expect_equal(assembled$loci$pos, 25001L)
  expect_equal(assembled$loci$pos_assembly, 13303311L)

  crate <- marker_locus_crate(path, locus_crate_genome(), dir = withr::local_tempdir())
  expect_true(crate$panel$targets$ok)
  expect_gt(nrow(crate$specificity$scan), 0L)
  expect_true(crate$specificity$verdict$verdict[[1L]] %in% c("pass", "fail"))
  prov <- jsonlite::fromJSON(file.path(crate$crate, "provenance.json"), simplifyVector = FALSE)
  expect_equal(prov$dossiers[[1L]]$pos_assembly, 13303311L)
})

test_that("a dossier position outside its own window is refused", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$locus$bp <- 99000001
  doc$associations[[1L]]$bp <- 99000001
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(marker_locus_dossier(path), "outside its own window")
})

test_that("the crate records the discrimination each target carries and its band", {
  crate <- locus_crate_built()
  design <- crate$provenance$steps$design$targets
  expect_length(design, 2L)
  for (target in design) {
    expect_true(is.numeric(target$discrimination))
    expect_true(target$discrimination_band %in% c("low", "medium", "high"))
  }
  # the band is the package's own policy, not a second threshold written here
  observed <- vapply(design, `[[`, numeric(1), "discrimination")
  expect_equal(
    vapply(design, `[[`, character(1), "discrimination_band"),
    as.character(discrimination_band(observed))
  )
  # a beat below the floor is `medium`, well below it is `high`
  expect_equal(discrimination_band(KASP_LIMITS$discrimination), "low")
  expect_equal(
    discrimination_band(KASP_LIMITS$discrimination - KASP_LIMITS$discrimination_margin / 2),
    "medium"
  )
  expect_equal(discrimination_band(0.1), "high")
  expect_true(is.na(discrimination_band(NA_real_)))
})

test_that("a failed lead is replaced by its linked candidate, and only above the floor", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  # the worked panel's own proxy: r2 = 0.989 with the peak, 19.8 kb away
  doc$candidates <- list(
    list(
      index_snp = "Gm06:13323400", chrom = "6", bp = 13323400, ref = "A", alt = "G",
      r2 = 0.989, source = "soybean_worked_panel"
    ),
    list(
      index_snp = "Gm06:13325000", chrom = "6", bp = 13325000, ref = "C", alt = "T",
      r2 = 0.5, source = "soybean_worked_panel"
    )
  )
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  doss <- marker_locus_dossier(path)
  expect_equal(nrow(doss$candidates), 2L)
  expect_equal(doss$candidates$r2, c(0.989, 0.5))
  # an assembly address in a candidate is converted like the lead's
  expect_equal(doss$candidates$pos[1L], 13323400L - 13278311L + 1L)

  # a healthy lead is not replaced, even when a candidate exists
  keep <- locus_claim_plan(doss)
  expect_equal(keep$source, "lead")
  expect_true(all(is.na(keep$linkage_r2)))

  # a failed lead takes the best candidate above the floor (0.989), not 0.5
  plan <- locus_claim_plan(doss, failed = TRUE)
  expect_equal(plan$source, "linked")
  expect_equal(plan$target[[1L]], "Gm06:13323400")
  expect_equal(plan$linkage_r2[[1L]], 0.989)
  expect_equal(plan$linked_to[[1L]], "AGP10_branch_chr6_13.30Mb")
  expect_equal(plan$pos[[1L]], 13323400L - 13278311L + 1L)
})

test_that("a dossier states its alleles in index_snp when the association omits them", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  bp <- as.integer(doc$locus$bp)
  doc$associations[[1L]]$index_snp <- paste0("NC_016089.4_", bp, "_A_G")
  doc$associations[[1L]]$ref <- NULL
  doc$associations[[1L]]$alt <- NULL
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  doss <- marker_locus_dossier(path)
  expect_equal(doss$loci$ref, "A")
  expect_equal(doss$loci$alt, "G")

  # a stated allele that disagrees is refused, not silently replaced
  doc$associations[[1L]]$ref <- "C"
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_error(marker_locus_dossier(path), "disagrees with its index_snp")
})

test_that("a candidate below the linkage floor is not a substitute", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$candidates <- list(
    list(index_snp = "weak", chrom = "6", bp = 13323400, ref = "A", alt = "G", r2 = 0.5)
  )
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  plan <- locus_claim_plan(marker_locus_dossier(path), failed = TRUE)
  expect_equal(plan$source[[1L]], "lead")

  # a candidate with no r2 is not read at all: an unstated link is not a link
  doc$candidates[[1L]]$r2 <- NULL
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  expect_null(marker_locus_dossier(path)$candidates)
})

test_that("the soybean fixture keeps its leads and says so", {
  crate <- locus_crate_built()
  expect_equal(crate$plan$source, c("lead", "lead"))
  expect_equal(sort(crate$plan$locus), sort(crate$dossier$loci$label))
  design <- crate$provenance$steps$design$targets
  expect_true(all(vapply(design, `[[`, character(1), "target_source") == "lead"))
})

test_that("the crate writes claims.tsv, one row per locus, with its linkage columns", {
  crate <- locus_crate_built()
  expect_true("claims.tsv" %in% list.files(crate$crate))
  claims <- readr::read_tsv(file.path(crate$crate, "claims.tsv"), show_col_types = FALSE)
  expect_equal(nrow(claims), nrow(crate$dossier$loci))
  expect_true(all(c(
    "locus", "requested_target", "target", "target_source", "linked_to",
    "linkage_r2", "linkage_source", "discrimination", "discrimination_band",
    "specificity_verdict", "status"
  ) %in% names(claims)))
  expect_setequal(claims$locus, crate$dossier$loci$label)
  expect_true(all(claims$target_source == "lead"))
  expect_true(all(is.na(claims$linked_to)))
  expect_true(all(is.na(claims$linkage_r2)))
  expect_true(all(claims$status == "designed"))
  # the claim is the artefact's own grade, not a second opinion
  expect_equal(claims$pos_assembly, crate$dossier$loci$pos_assembly)
  expect_equal(claims$discrimination, vapply(
    crate$provenance$steps$design$targets, `[[`, numeric(1), "discrimination"
  ))
  # and it is a member of the crate, hashed like every other
  meta <- jsonlite::fromJSON(file.path(crate$crate, "ro-crate-metadata.json"), simplifyVector = FALSE)
  ids <- vapply(meta[["@graph"]], function(e) as.character(e[["@id"]]), character(1))
  expect_true("claims.tsv" %in% ids)
})

test_that("a claim table that does not hold together is refused", {
  doss <- marker_locus_dossier(locus_crate_dir())
  plan <- locus_claim_plan(doss)
  panel <- locus_crate_built()$panel
  spec <- locus_crate_built()$specificity
  good <- locus_claims(plan, panel, spec)
  expect_silent(locus_claims_validate(good, doss))

  # a substituted claim with no r2 is not a claim
  broken <- good
  broken$target_source[[1L]] <- "linked"
  broken$linked_to[[1L]] <- broken$locus[[1L]]
  expect_error(locus_claims_validate(broken, doss), "no r2", class = "tidymarkers_claims_error")

  # a lead that carries a linkage is a contradiction
  broken <- good
  broken$linkage_r2[[1L]] <- 0.989
  expect_error(locus_claims_validate(broken, doss), "carries a linkage", class = "tidymarkers_claims_error")

  # a band that disagrees with the margin beside it is not a grade
  broken <- good
  broken$discrimination_band[[1L]] <- "high"
  expect_error(locus_claims_validate(broken, doss), "policy's grade", class = "tidymarkers_claims_error")

  # one locus, one claim
  expect_error(locus_claims_validate(rbind(good, good), doss), "twice", class = "tidymarkers_claims_error")
  expect_error(locus_claims_validate(good[0, ], doss), "empty", class = "tidymarkers_claims_error")
})

test_that("dossiers from two builds cannot share one crate", {
  doc <- jsonlite::fromJSON(
    readr::read_file(file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")),
    simplifyVector = FALSE
  )
  other <- doc
  other$locus$locus_id <- "other"
  other$locus$genome_build <- "GCF_000004515.6"
  dir <- withr::local_tempdir()
  file.copy(file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json"), file.path(dir, "a.json"))
  writeLines(jsonlite::toJSON(other, auto_unbox = TRUE), file.path(dir, "b.json"))
  expect_error(marker_locus_dossier(dir), "span builds")
})

test_that("a forced linked fallback carries its full provenance into claims.tsv", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$candidates <- list(
    list(
      index_snp = "Gm06:13323400", chrom = "6", bp = 13323400, ref = "A", alt = "G",
      r2 = 0.989, source = "soybean_worked_panel"
    ),
    list(
      index_snp = "Gm06:13325000", chrom = "6", bp = 13325000, ref = "C", alt = "T",
      r2 = 0.5, source = "soybean_worked_panel"
    )
  )
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  doss <- marker_locus_dossier(path)

  # the lead is healthy: every linkage field is empty, not invented
  lead <- locus_claim_plan(doss)
  expect_true(all(is.na(lead$linked_from)))
  expect_true(all(is.na(lead$distance_bp)))
  expect_true(all(is.na(lead$search_ring_bp)))
  expect_true(all(is.na(lead$linked_reason)))

  # force the fallback the way a failed design does
  plan <- locus_claim_plan(doss, failed = TRUE, reasons = "no AS primer survived")
  expect_equal(plan$source[[1L]], "linked")
  expect_equal(plan$linked_from[[1L]], plan$locus[[1L]])
  expect_equal(plan$distance_bp[[1L]], abs(plan$pos[[1L]] - doss$loci$pos[[1L]]))
  expect_gte(plan$search_ring_bp[[1L]], plan$distance_bp[[1L]])
  expect_match(plan$linked_reason[[1L]], "no AS primer survived")

  # the claims row and the written TSV keep all six provenance columns
  panel <- list(targets = tibble::tibble(
    label = plan$target, scheme = rep("kasp", nrow(plan)),
    ok = rep(TRUE, nrow(plan)), assay = rep(list(NULL), nrow(plan))
  ))
  spec <- list(verdict = tibble::tibble(
    target = character(), verdict = character(), tier = character(),
    n_tolerated = integer()
  ))
  claims <- locus_claims(plan, panel, spec)
  expect_silent(locus_claims_validate(claims, doss))
  provenance <- c(
    "target_source", "linked_from", "linkage_r2", "distance_bp", "search_ring_bp",
    "linked_reason"
  )
  expect_true(all(provenance %in% names(claims)))
  linked <- claims[claims$target_source == "linked", , drop = FALSE]
  expect_equal(linked$distance_bp, plan$distance_bp[[1L]])
  expect_equal(linked$search_ring_bp, plan$search_ring_bp[[1L]])
  expect_equal(linked$linked_reason, plan$linked_reason[[1L]])
  tsv <- withr::local_tempfile(fileext = ".tsv")
  readr::write_tsv(claims, tsv, na = "")
  back <- readr::read_tsv(tsv, show_col_types = FALSE)
  expect_true(all(provenance %in% names(back)))
  expect_equal(back$distance_bp[back$target_source == "linked"], linked$distance_bp)
  expect_equal(back$linked_reason[back$target_source == "linked"], linked$linked_reason)
})

test_that("a link without distance, ring or reason is refused", {
  src <- file.path(locus_crate_dir(), "AGP10_branch_chr6_13.30Mb.json")
  doc <- jsonlite::fromJSON(readr::read_file(src), simplifyVector = FALSE)
  doc$candidates <- list(
    list(
      index_snp = "Gm06:13323400", chrom = "6", bp = 13323400, ref = "A", alt = "G",
      r2 = 0.989, source = "soybean_worked_panel"
    )
  )
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE), path)
  doss <- marker_locus_dossier(path)
  plan <- locus_claim_plan(doss, failed = TRUE, reasons = "no AS primer survived")
  panel <- list(targets = tibble::tibble(
    label = plan$target, scheme = rep("kasp", nrow(plan)),
    ok = rep(TRUE, nrow(plan)), assay = rep(list(NULL), nrow(plan))
  ))
  spec <- list(verdict = tibble::tibble(
    target = character(), verdict = character(), tier = character(),
    n_tolerated = integer()
  ))
  good <- locus_claims(plan, panel, spec)

  broken <- good
  broken$distance_bp[[1L]] <- NA_integer_
  expect_error(locus_claims_validate(broken, doss), "no distance", class = "tidymarkers_claims_error")

  broken <- good
  broken$search_ring_bp[[1L]] <- broken$distance_bp[[1L]] - 1L
  expect_error(locus_claims_validate(broken, doss), "search ring", class = "tidymarkers_claims_error")

  broken <- good
  broken$linked_reason[[1L]] <- NA_character_
  expect_error(locus_claims_validate(broken, doss), "why the lead", class = "tidymarkers_claims_error")

  broken <- good
  broken$linked_from[[1L]] <- "somewhere else"
  expect_error(locus_claims_validate(broken, doss), "taken from", class = "tidymarkers_claims_error")
})
