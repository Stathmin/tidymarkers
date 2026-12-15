test_that("readout_signal digests an amplicon and adverse_effect classifies it", {
  design <- list(
    enzyme = "EcoRI",
    site = tibble::tibble(
      start = 1L, end = 6L, motif = "GAATTC", cut = 1L
    )
  )
  sig <- tidymarkers:::readout_signal("GGGAATTCGG", design)
  expect_equal(sig, c(3, 7))
  expect_identical(tidymarkers:::adverse_effect(sig, c(3, 7)), "collision")
  expect_identical(tidymarkers:::adverse_effect(sig, c(4, 3, 4)), "distinct")
  expect_identical(tidymarkers:::adverse_effect(NA_real_, c(3, 7)), "no_product")
  expect_identical(tidymarkers:::adverse_effect(sig, NA_real_), "unknown")
})

caps_adverse_fixture <- function() {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  design_system(
    alleles,
    context = marker_plan(genome), chemistries = "caps",
    task = "codominant", flank = 150L, cores = 1L, progress = FALSE
  )
}

test_that("caps products carry amplicon observation and adverse classes", {
  sys <- caps_adverse_fixture()
  m <- sys$markers[["alt|caps"]]
  p <- m$products[[1L]]
  expect_true(all(c(
    "amplicon", "observation", "adverse_ref", "adverse_alt", "intended"
  ) %in% names(p)))
  expect_true(nzchar(p$amplicon[[1L]]))
  expect_identical(
    as.numeric(p$observation[[1L]]),
    as.numeric(tidymarkers:::readout_signal(p$amplicon[[1L]], m))
  )
  expect_identical(p$adverse_ref[[1L]], "collision")
  expect_identical(p$adverse_alt[[1L]], "distinct")
  expect_true(is.list(m$diagnostic_observation))
  expect_named(m$diagnostic_observation, c("REF", "ALT"))
})

test_that("caps evaluation counts amplicons and fails off-target band collisions", {
  spec <- tidymarkers:::criterion_spec()
  for (id in c(
    "family_caps_collision_ref", "family_caps_collision_alt"
  )) {
    expect_true(id %in% spec$id)
    expect_identical(spec$severity[match(id, spec$id)], "blocking")
  }
  crit <- marker_design_checks(caps_adverse_fixture()$markers[["alt|caps"]])$criterion
  expect_true("off-target amplicon band collision with REF" %in% crit)

  sys <- caps_adverse_fixture()
  m <- sys$markers[["alt|caps"]]
  ev <- marker_design_checks(m)
  prod <- ev[ev$criterion == "in-silico PCR products (n)", , drop = FALSE]
  expect_identical(as.character(prod$status[[1L]]), "pass")
  expect_equal(prod$observed[[1L]], 1)
  ref_row <- ev[ev$criterion == "off-target amplicon band collision with REF", , drop = FALSE]
  alt_row <- ev[ev$criterion == "off-target amplicon band collision with ALT", , drop = FALSE]
  expect_identical(as.character(ref_row$status[[1L]]), "pass")
  expect_identical(as.character(alt_row$status[[1L]]), "pass")
  expect_equal(ref_row$observed[[1L]], 0)
  expect_equal(alt_row$observed[[1L]], 0)

  bad <- m
  bad_products <- bad$products
  row <- bad_products[[1L]][1L, ]
  row$intended <- FALSE
  row$adverse_ref <- "collision"
  row$adverse_alt <- "distinct"
  bad_products[[1L]] <- dplyr::bind_rows(bad_products[[1L]], row)
  bad$products <- bad_products
  bad_ev <- marker_design_checks(bad)
  ref_bad <- bad_ev[bad_ev$criterion == "off-target amplicon band collision with REF", , drop = FALSE]
  expect_identical(as.character(ref_bad$status[[1L]]), "fail")
  expect_equal(ref_bad$observed[[1L]], 1)
})
