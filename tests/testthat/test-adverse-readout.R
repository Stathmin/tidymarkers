# Shared readout signals and adverse evaluator for every readout class.

rc_of <- function(x) {
  as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
}

test_that("readout_signal covers every readout class and rejects unsupported designs", {
  skip_if_no_oligoarrayaux()
  f <- "ACGTACGTACGTACGTACGT"
  r <- "TGCATGCATGCATGCATGCA"
  amp <- paste0(f, strrep("C", 56L), rc_of(r))
  # primer_allele (KASP-shaped assay)
  d_ref <- structure(
    list(
      scheme = "kasp",
      assay = tibble::tibble(
        as_ref = f, as_alt = "TTTTTTTTTTTTTTTTTTTT", com = r, strand = "+"
      )
    ),
    class = c("marker_assay", "marker")
  )
  d_alt <- d_ref
  d_alt$assay$as_ref <- "AAAAAAAAAAAAAAAAAAAA"
  sig_ref <- readout_signal(amp, d_ref)
  sig_alt <- readout_signal(amp, d_alt)
  expect_length(sig_ref, 2L)
  expect_identical(adverse_effect(sig_ref, sig_ref), "collision")
  expect_identical(adverse_effect(sig_ref, sig_alt), "distinct")

  d_size <- list(scheme = "indel_size", amplicon = tibble::tibble(start = 1L, end = 100L))
  expect_equal(readout_signal(strrep("A", 100L), d_size), 100)
  expect_identical(adverse_effect(100, 100), "collision")
  expect_identical(adverse_effect(110, 100), "distinct")

  # digest (caps) keeps the enzyme fragment vector
  d_digest <- list(
    enzyme = "EcoRI",
    site = tibble::tibble(motif = "GAATTC", cut = 1L)
  )
  expect_equal(readout_signal("GGGAATTCGG", d_digest), c(3, 7))

  ref_probe <- "ACGTACGTACGTACGTACGT"
  alt_probe <- "TGCATGCATGCATGCATGCA"
  d_probe <- list(
    scheme = "taqman",
    probes = tibble::tibble(allele = c("REF", "ALT"), probe = c(ref_probe, alt_probe))
  )
  sig_ref_probe <- readout_signal(paste0("AAAA", ref_probe, "AAAA"), d_probe)
  sig_alt_probe <- readout_signal(paste0("AAAA", alt_probe, "AAAA"), d_probe)
  expect_identical(sig_ref_probe, c(1, 0))
  expect_identical(sig_alt_probe, c(0, 1))
  expect_identical(adverse_effect(sig_ref_probe, sig_alt_probe), "distinct")

  # probe class also covers snapshot extension/read observation
  d_snap <- structure(
    list(
      extension = list(primer = ref_probe),
      snp = tibble::tibble(chrom = "Chr1", pos = 5L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 1L, end = 10L)
    ),
    class = c("marker_snapshot", "marker")
  )
  snap_ref <- readout_signal("AAAATAAAAA", d_snap)
  snap_alt <- readout_signal("AAAAGAAAAA", d_snap)
  expect_identical(adverse_effect(snap_ref, snap_alt), "distinct")

  # guide (CRISPR): guide + PAM cut/no-cut
  guide <- "ACGTGCTAGCTAGCATGCAA"
  d_guide <- structure(
    list(guide = guide, pam = "TTTA", pfs = NA_character_),
    class = c("marker_crispr", "marker")
  )
  cut <- readout_signal(paste0("TTTA", guide, "AAAA"), d_guide)
  no_cut <- readout_signal(paste0("TTTA", "ACGTGCTAGCTAGCATGCAT", "AAAA"), d_guide)
  expect_equal(unname(cut[["cut"]]), 1)
  expect_equal(unname(no_cut[["cut"]]), 0)
  expect_identical(adverse_effect(cut, no_cut), "distinct")

  # melt (HRM): Tm/GC changes when the amplicon changes
  d_melt <- structure(list(snp = tibble::tibble()), class = c("marker_hrm", "marker"))
  melt_a <- readout_signal(strrep("ACGT", 15L), d_melt)
  melt_b <- readout_signal(paste0("TTTT", strrep("ACGT", 14L)), d_melt)
  expect_length(melt_a, 3L)
  expect_identical(adverse_effect(melt_a, melt_a), "collision")
  expect_identical(adverse_effect(melt_a, melt_b), "distinct")

  # isothermal (LAMP/RPA): product presence
  d_iso <- structure(list(snp = tibble::tibble()), class = c("marker_lamp", "marker"))
  iso <- readout_signal(amp, d_iso)
  expect_equal(unname(iso), 1)
  expect_identical(adverse_effect(iso, iso), "collision")
  expect_identical(adverse_effect(NA_real_, iso), "no_product")

  # sequencing (Sanger): width + variant base
  d_seq <- structure(
    list(
      scheme = "sanger",
      snp = tibble::tibble(chrom = "Chr1", pos = 5L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 1L, end = 10L)
    ),
    class = c("marker_sanger", "marker")
  )
  seq_a <- readout_signal("AAAATAAAAA", d_seq)
  seq_g <- readout_signal("AAAAGAAAAA", d_seq)
  expect_identical(adverse_effect(seq_a, seq_g), "distinct")
  expect_identical(adverse_effect(seq_a, seq_a), "collision")

  expect_true(all(is.na(readout_signal(amp, list()))))
})

test_that("shared adverse criteria fail on colliding observations across readout groups", {
  groups <- list(
    primer_allele = "arms",
    amplicon_size = "indel_size",
    probe = "taqman",
    guide = "crispr",
    melt = "hrm",
    isothermal = "lamp",
    sequencing = "sanger"
  )
  for (nm in names(groups)) {
    sc <- groups[[nm]]
    win <- marker_amplicon_window(marker_scheme(sc)$family)
    prod <- as.integer(floor(mean(win)))
    start <- 500L - prod %/% 2L
    amp <- tibble::tibble(start = start, end = start + prod - 1L, product = prod)
    snp <- tibble::tibble(chrom = "Chr1", pos = 500L, ref = "A", alt = "G")
    m <- structure(
      list(
        scheme = sc, snp = snp, amplicon = amp,
        primers = list(
          forward = "ACGTACGTACGTACGTACGT",
          reverse = "TGCATGCATGCATGCATGCA",
          start = start, end = start + prod - 1L, product = prod
        ),
        products = list(
          pair = tibble::tibble(
            chrom = "Chr1", start = start, end = start + 20L,
            n_mismatch = 0L, intended = FALSE,
            adverse_ref = "collision", adverse_alt = "collision"
          )
        )
      ),
      class = c(paste0("marker_", sc), "marker")
    )
    ref_lab <- names(MARKER_CHECK_ADVERSE)[[1L]]
    alt_lab <- names(MARKER_CHECK_ADVERSE)[[2L]]
    trap_lab <- names(MARKER_CHECK_ADVERSE)[[3L]]
    crit <- marker_criteria(scheme = sc)$label
    expect_true(ref_lab %in% crit, info = nm)
    expect_true(alt_lab %in% crit, info = nm)
    expect_true(trap_lab %in% crit, info = nm)
    ev <- marker_design_checks(m, scheme = sc)
    row_ref <- ev[ev$criterion == ref_lab, , drop = FALSE]
    row_alt <- ev[ev$criterion == alt_lab, , drop = FALSE]
    expect_identical(as.character(row_ref$status[[1L]]), "fail", info = nm)
    expect_identical(as.character(row_alt$status[[1L]]), "fail", info = nm)
    # remove the collision class -> the criterion passes
    m$products[[1L]]$adverse_ref <- "distinct"
    m$products[[1L]]$adverse_alt <- "distinct"
    ev_ok <- marker_design_checks(m, scheme = sc)
    row_ok <- ev_ok[ev_ok$criterion == ref_lab, , drop = FALSE]
    expect_identical(as.character(row_ok$status[[1L]]), "pass", info = nm)
    # a trap collision fails the shared trap criterion
    m$trap_bands <- tibble::tibble(
      homolog_id = "H1", adverse_ref = "collision", adverse_alt = "distinct"
    )
    ev_trap <- marker_design_checks(m, scheme = sc)
    row_trap <- ev_trap[ev_trap$criterion == trap_lab, , drop = FALSE]
    expect_identical(as.character(row_trap$status[[1L]]), "fail", info = nm)
    m$trap_bands$adverse_ref <- "distinct"
    ev_trap_ok <- marker_design_checks(m, scheme = sc)
    row_trap_ok <- ev_trap_ok[ev_trap_ok$criterion == trap_lab, , drop = FALSE]
    expect_identical(as.character(row_trap_ok$status[[1L]]), "pass", info = nm)
  }
})

test_that("shared trap bands read non-caps products through readout_signal", {
  skip_if_no_oligoarrayaux()
  f <- "ACGTACGTACGTACGTACGT"
  r <- "TGCATGCATGCATGCATGCA"
  mid <- "AAAATACGTAGCGATCGATCAAAA"
  s <- paste0(f, mid, rc_of(r))
  genome <- Biostrings::DNAStringSet(c(Chr1 = s))
  pos <- 27L
  ref <- substr(s, pos, pos)
  alt <- setdiff(c("A", "C", "G", "T"), ref)[1L]
  p_start <- 22L
  p_end <- 41L
  ref_probe <- substr(s, p_start, p_end)
  alt_probe <- ref_probe
  substr(alt_probe, pos - p_start + 1L, pos - p_start + 1L) <- alt
  snp <- tibble::tibble(chrom = "Chr1", pos = pos, ref = ref, alt = alt)
  m <- structure(
    list(
      scheme = "taqman", snp = snp,
      amplicon = tibble::tibble(start = 1L, end = nchar(s), product = nchar(s)),
      primers = list(
        forward = f, reverse = r, start = 1L, end = nchar(s), product = nchar(s)
      ),
      probes = tibble::tibble(
        allele = c("REF", "ALT"), probe = c(ref_probe, alt_probe),
        start = p_start, end = p_end, variant_pos = pos - p_start + 1L
      ),
      traps = tibble::tibble(
        homolog_id = "H1", chrom = "Chr1", start = 1L, sequence = s
      ),
      trap_hits = tibble::tibble(
        primer = c("F", "R"), homolog_id = "H1", chrom = "Chr1",
        start = c(1L, nchar(s) - nchar(r) + 1L),
        end = c(nchar(f), nchar(s)), strand = c("+", "-"),
        mismatches = c(0L, 0L)
      )
    ),
    class = c("marker_taqman", "marker")
  )
  bands <- tidymarkers:::adverse_trap_bands(m, genome)
  expect_equal(nrow(bands), 1L)
  expect_true(bands$product[[1L]])
  expect_identical(bands$adverse_ref[[1L]], "collision")
  m$trap_bands <- bands
  ev <- marker_design_checks(m, scheme = "taqman")
  row <- ev[ev$criterion == names(MARKER_CHECK_ADVERSE)[[3L]], , drop = FALSE]
  expect_identical(as.character(row$status[[1L]]), "fail")
})

test_that("readout_signal is the single source for selection and adverse evaluation", {
  f <- "ACGTACGTACGTACGTACGT"
  r <- "TGCATGCATGCATGCATGCA"
  amp <- paste0(f, "TTTTTGAATTCTTTTT", rc_of(r))
  off <- paste0(f, "TTTTTTTTTTTTTTTTT", rc_of(r))
  genome <- Biostrings::DNAStringSet(c(Chr1 = amp, Chr2 = off))
  pos <- 26L
  snp <- tibble::tibble(
    chrom = "Chr1", pos = pos, ref = substr(amp, pos, pos), alt = "A"
  )
  m <- structure(
    list(
      snp = snp,
      enzyme = "EcoRI",
      site = tibble::tibble(
        start = 26L, end = 31L, motif = "GAATTC", cut = 1L, enzyme = "EcoRI"
      ),
      primers = list(
        forward = f, reverse = r, start = 1L, end = nchar(amp),
        product = nchar(amp)
      ),
      amplicon = tibble::tibble(start = 1L, end = nchar(amp), product = nchar(amp)),
      products = list(
        pair = tibble::tibble(
          chrom = "Chr2", start = 1L, end = nchar(off), n_mismatch = 0L
        )
      )
    ),
    class = c("marker_caps", "marker")
  )
  chosen <- list(forward = f, reverse = r)
  win <- list(seq = amp)

  normal_m <- tidymarkers:::adverse_attach_products(m, genome)
  normal_crit <- marker_design_checks(normal_m, scheme = "caps")
  ref_col <- "off-target amplicon band collision with REF"
  normal_ref <- normal_crit$status[normal_crit$criterion == ref_col]
  normal_sel <- tidymarkers:::suite_caps_signal(m, win, chosen)
  expect_identical(as.character(normal_ref), "pass")

  testthat::local_mocked_bindings(
    readout_signal = function(amplicon, design) c(1, 1),
    .package = "tidymarkers"
  )
  mocked_m <- tidymarkers:::adverse_attach_products(m, genome)
  mocked_crit <- marker_design_checks(mocked_m, scheme = "caps")
  mocked_ref <- mocked_crit$status[mocked_crit$criterion == ref_col]
  mocked_sel <- tidymarkers:::suite_caps_signal(m, win, chosen)
  expect_identical(as.character(mocked_ref), "fail")
  expect_false(identical(mocked_sel, normal_sel))
  expect_equal(unique(mocked_sel), "1+1")
})


test_that("KASP reads through the shared router without changing stored fields", {
  f <- snp_fixture(n = 500L, seed = 4L, pos = 250L)
  W <- f$W
  as_ref <- substr(W, 231L, 250L)
  as_alt <- paste0(substr(W, 231L, 249L), f$alt)
  com <- rc_of(substr(W, 300L, 319L))
  tmpl <- Biostrings::DNAString(W)
  a <- structure(
    list(
      scheme = "kasp", kind = "substitution", snp = f$snp,
      template = list(snp_i = 250L, seq = tmpl), strand = "+",
      assay = tibble::tibble(
        as_ref = as_ref, as_alt = as_alt, com = com, strand = "+",
        as_len = 20L, amplicon = 89L, as_start = 231L, as_end = 250L,
        as_alt_start = 231L, as_alt_end = 250L, com_start = 300L, com_end = 319L
      ),
      as_variant_offset = 0L
    ),
    class = c("marker_assay", "marker")
  )
  seed <- system_seed_primers(a)
  cand <- tibble::tibble(
    as_ref = unname(seed[["AS_ref"]]),
    as_alt = unname(seed[["AS_alt"]]),
    com = unname(seed[["COM"]])
  )
  ref_seq <- adverse_diagnostic_amplicon(a, NULL, "REF")
  alt_seq <- adverse_diagnostic_amplicon(a, NULL, "ALT")
  expect_equal(
    as.numeric(readout_signal(ref_seq, a)),
    as.numeric(suite_signal_row(W, cand, "+"))
  )
  expect_identical(adverse_effect(readout_signal(ref_seq, a), readout_signal(alt_seq, a)), "distinct")
  # a shipped stabilising mismatch is ignored: the readout uses the template
  # seed, so corrupting the shipped copy changes nothing
  bad <- a
  bad$assay$as_ref[1L] <- paste0(substr(bad$assay$as_ref[1L], 1L, 18L), "TT")
  expect_identical(readout_signal(ref_seq, bad), readout_signal(ref_seq, a))

  a$products <- list(AS_ref = tibble::tibble(
    chrom = "Chr1", start = 231L, end = 319L, n_mismatch = 0L
  ))
  before_names <- names(a)
  attached <- adverse_attach_products(a, f$genome)
  expect_identical(names(a), before_names)
  p <- attached$products[[1L]]
  expect_identical(p$adverse_ref[[1L]], "collision")
  expect_identical(p$adverse_alt[[1L]], "distinct")
  expect_true(p$intended[[1L]])

  a2 <- a
  a2$traps <- tibble::tibble(
    homolog_id = "H1", chrom = "Chr1", start = 1L, sequence = W
  )
  a2$trap_hits <- tibble::tibble(
    primer = c("AS_ref", "COM"), homolog_id = "H1", chrom = "Chr1",
    start = c(231L, 300L), end = c(250L, 319L),
    strand = c("+", "-"), mismatches = c(0L, 0L)
  )
  before_a2 <- names(a2)
  bands <- tidymarkers:::adverse_trap_bands(a2, f$genome)
  expect_identical(names(a2), before_a2)
  expect_true(bands$product[[1L]])
  expect_identical(bands$adverse_ref[[1L]], "collision")
  expect_identical(bands$adverse_alt[[1L]], "distinct")
})

test_that("CAPS keeps legacy adverse ids while shared schemes use family_adverse ids", {
  spec <- criterion_spec()
  expect_true(all(c(
    "family_caps_collision_ref", "family_caps_collision_alt",
    "family_caps_trap_collision"
  ) %in% spec$id))
  expect_true(all(c(
    "family_adverse_collision_ref", "family_adverse_collision_alt",
    "family_adverse_trap_collision"
  ) %in% spec$id))
  caps_labels <- marker_criteria(scheme = "caps")$label
  expect_true("off-target amplicon band collision with REF" %in% caps_labels)
  expect_false("off-target amplicon adverse class collision with REF" %in% caps_labels)
  shared <- c(
    "off-target amplicon adverse class collision with REF",
    "off-target amplicon adverse class collision with ALT",
    "trap amplicon adverse class collision"
  )
  for (sc in c("arms", "taqman", "hrm", "indel_size", "lamp", "crispr", "sanger")) {
    labels <- marker_criteria(scheme = sc)$label
    expect_true(all(shared %in% labels), info = sc)
    expect_false("off-target amplicon band collision with REF" %in% labels, info = sc)
  }
  expect_false(any(grepl("adverse class", marker_criteria(scheme = "kasp")$label)))
})
