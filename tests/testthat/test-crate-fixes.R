# Regressions for the soybean crate blockers: slice coordinates, the COM Tm
# window, the AS inverted-repeat filter and the pair screen.  Each test is one
# bug that made every q.PH/q.VER design doomed.

# The fixture variants at one slice's source coordinates, shifted to local.
local_variants <- function(prefix, offset) {
  v <- utils::read.delim(
    scenario_file("j8_soy_real_variants.tsv"),
    colClasses = "character"
  )
  v <- v[v$chrom == prefix, , drop = FALSE]
  v$pos <- as.integer(v$pos) - offset + 1L
  v[, c("chrom", "pos", "ref", "alt", "maf", "ld_r2")]
}

test_that("crate_shift maps the slice offset to local base one", {
  coordinates <- data.frame(
    chrom = "Gm19a", offset = 48199500L, source_chrom = "Gm19"
  )
  x <- data.frame(chrom = "Gm19a", pos = c(48199500L, 48204814L))
  shifted <- tidymarkers:::crate_shift(x, coordinates, arg = "variants")
  # offset is the real coordinate of local base 1: source = offset + local - 1
  expect_identical(shifted$pos, c(1L, 5315L))
})

test_that("a slice-local lead designs inside the COM Tm window", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_real_genome.fa"))
  variants <- local_variants("Gm06", 18423000L)
  # q.VER2.06-1, Gm06:18429048 C>T; the old design reused the AS window
  # c(53, 60) for COM, so every COM candidate failed when AS Tm sat at 60.
  snp <- tibble::tibble(chrom = "Gm06", pos = 6049L, ref = "C", alt = "T")
  marker <- marker_design_at(
    genome, snp, "kasp",
    variants = variants,
    flank = 1000L, tm_range = c(53, 60), as_tm_target = 58, com_gaps = 10:150
  )
  expect_identical(tidymarkers:::evaluation_verdict(marker), "usable")
  tm_gate <- marker$evaluation$observed[
    marker$evaluation$criterion == "COM Tm >= AS Tm"
  ]
  expect_gte(tm_gate, 0)
  expect_identical(marker$amplicons$n_products, c(1L, 0L))
  expect_false(any(has_palindrome(c(
    marker$assay$as_ref[[1L]], marker$assay$as_alt[[1L]], marker$assay$com[[1L]]
  ))))
})

test_that("the pair screen never replaces the winner with a gate-failing row", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_real_genome.fa"))
  variants <- local_variants("Gm19a", 48199500L)
  # q.PH.19-2, Gm19a:48204814 G>A -> local 5315.  The top pairing is
  # genome-bad, the next clean one had a 124 bp amplicon, outside [50, 100].
  snp <- tibble::tibble(chrom = "Gm19a", pos = 5315L, ref = "G", alt = "A")
  marker <- marker_design_at(
    genome, snp, "kasp",
    variants = variants,
    flank = 1000L, tm_range = c(53, 60), as_tm_target = 58, com_gaps = 10:150,
    min_disc = 0.3
  )
  expect_identical(tidymarkers:::evaluation_verdict(marker), "usable")
  # the 2026-12-01 calibration widened the SNP amplicon window to
  # KASP_SNP_LIMITS$amplicon ([50, 150]); 128 bp is inside it, so the invariant
  # is "the returned pairing clears its own window", not the old [50, 100] bar
  amp <- marker$evaluation[marker$evaluation$criterion == "amplicon length (bp)", ]
  expect_true(nrow(amp) == 1L && amp$pass)
  expect_identical(marker$amplicons$n_products, c(1L, 0L))
  # the published bar is 0.5 with an advisory 0.1 band; min_disc only screens
  disc <- marker$evaluation[marker$evaluation$criterion == "discrimination", ]
  expect_true(disc$pass)
  expect_match(disc$limit, "medium-risk band", fixed = TRUE)
})

test_that("the discrimination margin is medium risk, not a failure", {
  # a designed marker, then the observed score moved into the published band
  genome <- read_genome_fasta(scenario_file("j8_soy_real_genome.fa"))
  variants <- local_variants("Gm06", 18423000L)
  snp <- tibble::tibble(chrom = "Gm06", pos = 6049L, ref = "C", alt = "T")
  marker <- marker_design_at(
    genome, snp, "kasp",
    variants = variants,
    flank = 1000L, tm_range = c(53, 60), as_tm_target = 58, com_gaps = 10:150
  )
  for (score in c(0.423, 0.481)) {
    band <- marker
    band$efficiency$discrimination <- score
    ev <- marker_design_checks(band, limits = KASP_LIMITS)
    row <- ev[ev$criterion == "discrimination", ]
    expect_true(row$pass)
    expect_match(row$detail, "medium risk", fixed = TRUE)
    expect_identical(evaluation_verdict(ev), "usable")
  }
})

test_that("a mismatch pair with no published class is not a design failure", {
  skip_if_no_oligoarrayaux()
  genome <- read_genome_fasta(scenario_file("j8_soy_real_genome.fa"))
  variants <- local_variants("Gm19a", 48199500L)
  # q.PH's lead G>A designs, so take that marker and rewrite the ALT to the
  # G>T transversion Kwok 1990 does not classify: NA there means "unknown",
  # not "bad primer".
  snp <- tibble::tibble(chrom = "Gm19a", pos = 5315L, ref = "G", alt = "A")
  marker <- marker_design_at(
    genome, snp, "kasp",
    variants = variants,
    flank = 1000L, tm_range = c(53, 60), as_tm_target = 58, com_gaps = 10:150
  )
  marker$snp$alt[[1L]] <- "T"
  checks <- tidymarkers:::marker_design_checks(marker)
  row <- checks[
    checks$criterion == "AS 3' mismatch base pair", ,
    drop = FALSE
  ]
  # the report keeps an ungraded pair `unknown` (ADR 0202), never a claimed pass
  expect_identical(as.character(row$status), "unknown")
  expect_match(as.character(row$detail), "no published Kwok 1990 class")
  # ...but the crate keeps the target: an unpublished class is advisory, not a
  # failed design
  expect_identical(tidymarkers:::crate_usable(marker), "usable")
})

test_that("a failed lead switches to the linked candidate and records linkage", {
  selection <- tibble::tibble(
    locus = "L1", chrom = "Gm09", pos = c(1699098L, 1702673L),
    ref = c("G", "G"), alt = c("A", "T"), rank = 1:2,
    is_lead = c(TRUE, FALSE), status = c("selected", "not_selected"),
    maf = c(0.1, 0.31), ld_r2 = c(1, 0.966),
    population = "GmHapMap:1007"
  )
  selected <- selection[1L, ]
  panel <- list(targets = tibble::tibble(
    target = "L1", ok = FALSE,
    cause = list("No candidate assay survived even the relaxed constraints."),
    assay = list(NULL)
  ))
  design_panel <- function(sel) {
    usable <- identical(sel$pos[[1L]], 1702673L)
    list(targets = tibble::tibble(
      target = "L1", ok = usable, cause = list(""),
      assay = list(list(evaluation = data.frame(
        criterion = "x", status = if (usable) "pass" else "fail"
      )))
    ))
  }
  retry <- tidymarkers:::crate_retry_linked(
    panel, selected, selection,
    offsets = NULL, reasons = character(),
    design_panel = design_panel
  )
  expect_identical(retry$selected$pos, 1702673L)
  expect_identical(retry$selection$status, c("not_selected", "selected"))
  expect_match(retry$reasons[["L1"]], "no surviving primer pair")

  variants <- tibble::tibble(
    locus = "L1", chrom = "Gm09", pos = c(1699098L, 1702673L),
    ref = c("G", "G"), alt = c("A", "T"), maf = c(0.1, 0.31), ld_r2 = c(1, 0.966)
  )
  links <- tidymarkers:::patent_selection_links(
    retry$selection, variants,
    maf_min = NULL, reasons = retry$reasons
  )
  expect_identical(links$target_source, "linked")
  expect_equal(links$linkage_r2, 0.966)
  expect_identical(links$distance_bp, 3575L)
  expect_identical(links$linked_from, "Gm09:1699098 G>A")
})
