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

caps_trap_marker <- function() {
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  sys <- caps_adverse_fixture()
  m <- sys$markers[["alt|caps"]]
  ref_amp <- tidymarkers:::adverse_diagnostic_amplicon(m, genome, "REF")
  p <- tidymarkers:::marker_primers(m)
  list(marker = m, genome = genome, ref_amp = ref_amp, primers = p)
}

test_that("trap bands digest products and collisions name the trap", {
  fx <- caps_trap_marker()
  m <- fx$marker
  amp <- fx$ref_amp
  f_len <- nchar(fx$primers[["forward"]])
  r_len <- nchar(fx$primers[["reverse"]])
  m$traps <- tibble::tibble(
    homolog_id = c("HCOL", "HNOP"),
    chrom = c("chrTrap", "chrTrap"),
    start = c(1L, 1001L),
    end = c(nchar(amp), 1000L + nchar(amp)),
    sequence = c(amp, amp)
  )
  m$trap_hits <- tibble::tibble(
    primer = c("F", "R", "F"),
    homolog_id = c("HCOL", "HCOL", "HNOP"),
    chrom = "chrTrap", start = c(1L, nchar(amp) - r_len + 1L, 1001L),
    end = c(f_len, nchar(amp), 1000L + f_len),
    strand = c("+", "-", "+"),
    mismatches = 0L, class = "exact", cause = NA_character_, bind = TRUE,
    gap_position = NA_integer_, n_ins = 0L, n_del = 0L, amplicon_delta_bp = 0L
  )
  bands <- tidymarkers:::adverse_trap_bands(m, fx$genome)
  expect_equal(nrow(bands), 2L)
  col_row <- bands[bands$homolog_id == "HCOL", , drop = FALSE]
  nop_row <- bands[bands$homolog_id == "HNOP", , drop = FALSE]
  expect_true(col_row$product[[1L]])
  expect_identical(col_row$adverse_ref[[1L]], "collision")
  expect_identical(col_row$adverse_alt[[1L]], "distinct")
  expect_false(nop_row$product[[1L]])
  expect_identical(nop_row$adverse_ref[[1L]], "no_product")
  expect_identical(nop_row$adverse_alt[[1L]], "no_product")

  m$trap_bands <- bands
  ev <- marker_design_checks(m)
  row <- ev[ev$criterion == "trap diagnostic band collision", , drop = FALSE]
  expect_identical(as.character(row$status[[1L]]), "fail")
  expect_equal(row$observed[[1L]], 1)
  expect_match(row$detail[[1L]], "HCOL")

  # a no-product trap is reported, not a failure
  m$trap_bands <- bands[bands$homolog_id == "HNOP", , drop = FALSE]
  ev_ok <- marker_design_checks(m)
  row_ok <- ev_ok[ev_ok$criterion == "trap diagnostic band collision", , drop = FALSE]
  expect_identical(as.character(row_ok$status[[1L]]), "pass")
  expect_equal(row_ok$observed[[1L]], 0)

  spec <- tidymarkers:::criterion_spec()
  id <- "family_caps_trap_collision"
  expect_true(id %in% spec$id)
  expect_identical(spec$severity[match(id, spec$id)], "blocking")
})

test_that("caps names spell out melting temperature and full margins", {
  spec <- tidymarkers:::criterion_spec()
  caps <- marker_criteria(scheme = "caps")
  expect_false(any(grepl("\\bTm\\b", caps$label)))
  expect_false(any(grepl("\\bTm\\b", caps$limit)))
  caps_ids <- c(
    spec$id[grepl("^caps:", spec$id)],
    names(KASP_TIERS_CAPS), names(KASP_GATE_FLOOR_CAPS)
  )
  expect_false(any(grepl("tier[0-9]|m_site|m_resolvable|m_amplicon|m_tm", caps_ids)))
  expect_identical(
    names(KASP_TIERS_CAPS),
    c("band_gap", "melting_temperature_balance", "amplicon_length")
  )
  expect_true(all(c(
    "caps:tier:band_gap", "caps:tier:melting_temperature_balance",
    "caps:tier:amplicon_length"
  ) %in% spec$id))
  expect_true("caps:gate:gate_caps_melting_temperature" %in% caps$id)

  sys <- caps_adverse_fixture()
  m <- sys$markers[["alt|caps"]]
  expect_true(all(c(
    "forward_melting_temperature", "reverse_melting_temperature"
  ) %in% names(m$primers)))
  expect_false(any(c("tm_f", "tm_r") %in% names(m$primers)))
  expect_true(is.numeric(caps_limits()$melting_temperature))
  checks <- marker_primer_checks(m, "caps")
  tm <- checks[grepl("^melting temperature", checks$name), ]
  expect_setequal(tm$name, c(
    "melting temperature forward primer",
    "melting temperature reverse primer"
  ))
})
