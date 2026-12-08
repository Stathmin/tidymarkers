fixture_gwas <- function() {
  test_path("fixtures", "gwas", "g-kasp-export.tsv")
}

read_gwas_fixture <- function() {
  readr::read_tsv(
    fixture_gwas(),
    col_types = readr::cols(.default = readr::col_character()),
    show_col_types = FALSE
  )
}

write_gwas_fixture <- function(x, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".tsv", .local_envir = env)
  readr::write_tsv(x, path, na = "")
  path
}

expect_handoff_refused <- function(path, row, field) {
  err <- tryCatch(panel_from_gwas(path), error = identity)
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), paste0("row ", row))
  expect_match(conditionMessage(err), field)
}

test_that("the 53-locus handoff is admitted with provenance", {
  panel <- panel_from_gwas(fixture_gwas())

  expect_s3_class(panel, "marker_panel_candidates")
  expect_equal(panel$schema, "tidymarkers/g-kasp-export@1")
  expect_equal(nrow(panel$candidates), 53L)
  expect_equal(nrow(panel$excluded), 0L)
  expect_equal(panel$provenance$n_rows, 53L)
  expect_equal(panel$provenance$n_candidates, 53L)
  expect_equal(panel$provenance$n_excluded, 0L)
  expect_equal(
    panel$provenance$sha256,
    digest::digest(file = fixture_gwas(), algo = "sha256")
  )
  expect_equal(anyDuplicated(panel$candidates$locus), 0L)
  expect_equal(panel$candidates$pos[[1L]], 18969495L)
  expect_equal(panel$candidates$ref[[1L]], "A")
  expect_equal(panel$candidates$alt[[1L]], "T")
  expect_true(all(panel$candidates$maf >= 0 & panel$candidates$maf <= 0.5))
  expect_true(all(panel$candidates$se > 0))
})

test_that("MAF, effect, locus and chromosome filters report what they removed", {
  all <- panel_from_gwas(fixture_gwas())

  maf <- panel_from_gwas(fixture_gwas(), min_maf = 0.3)
  expect_true(all(maf$candidates$maf >= 0.3))
  expect_equal(nrow(maf$candidates) + nrow(maf$excluded), 53L)
  expect_true(all(maf$excluded$reason == "maf"))
  expect_true(all(grepl("maf", maf$excluded$detail, fixed = TRUE)))
  expect_equal(maf$filters$min_maf, 0.3)

  effect <- panel_from_gwas(fixture_gwas(), min_effect = 2)
  expect_true(all(abs(effect$candidates$effect) >= 2))
  expect_equal(nrow(effect$candidates) + nrow(effect$excluded), 53L)
  expect_true(all(effect$excluded$reason == "effect"))

  wanted <- all$candidates$locus[1:3]
  loci <- panel_from_gwas(fixture_gwas(), loci = wanted)
  expect_equal(loci$candidates$locus, wanted)
  expect_equal(nrow(loci$excluded), 50L)
  expect_true(all(loci$excluded$reason == "locus"))

  chrom <- panel_from_gwas(fixture_gwas(), chrom = "4")
  expect_true(all(chrom$candidates$chrom == "4"))
  expect_equal(nrow(chrom$candidates) + nrow(chrom$excluded), 53L)
  expect_true(all(chrom$excluded$reason == "chrom"))
})

test_that("a requested locus absent from the handoff is an error", {
  err <- tryCatch(
    panel_from_gwas(fixture_gwas(), loci = c("all:L99")),
    error = identity
  )
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "absent from the handoff")
})

test_that("invalid handoff rows are refused with the row and field", {
  bad <- read_gwas_fixture()
  bad$pos[[1L]] <- "0"
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "pos")

  bad <- read_gwas_fixture()
  bad$pos[[1L]] <- "18969495.5"
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "pos")

  bad <- read_gwas_fixture()
  bad$ref[[1L]] <- "AA"
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "ref")

  bad <- read_gwas_fixture()
  bad$alt[[1L]] <- "A"
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "alt")

  bad <- read_gwas_fixture()
  bad$maf[[1L]] <- "0.6"
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "maf")

  bad <- read_gwas_fixture()
  bad$se[[1L]] <- "0"
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "se")

  bad <- read_gwas_fixture()
  bad$locus[[1L]] <- ""
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "locus")

  bad <- read_gwas_fixture()
  bad$locus[[2L]] <- bad$locus[[1L]]
  expect_handoff_refused(write_gwas_fixture(bad), 2L, "locus")

  bad <- read_gwas_fixture()
  bad$index_snp[[1L]] <- "NC_016091.4_18969495_A_G"
  expect_handoff_refused(write_gwas_fixture(bad), 1L, "index_snp")
})

test_that("a data frame is accepted and hashed as an object", {
  handoff <- as.data.frame(read_gwas_fixture())
  panel <- panel_from_gwas(handoff)

  expect_equal(nrow(panel$candidates), 53L)
  expect_true(is.na(panel$provenance$path))
  expect_equal(nchar(panel$provenance$sha256), 64L)
  expect_true(is.na(panel$provenance$bytes))
})

test_that("printing a candidate panel names the counts and schema", {
  panel <- panel_from_gwas(fixture_gwas())
  expect_output(
    print(panel),
    "<marker_panel_candidates> 53 locus\\(es\\), 53 candidate\\(s\\), 0 filtered"
  )
})
