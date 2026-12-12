# Wave 2026-12-13 items 1-2: every chemistry reads the avoid set, the trap set
# and the haplotype table.  Each mode gets a case where ignoring the layer keeps
# the marker (marker_ok() TRUE) and the screen must reject it; a test that still
# passes with the screen stubbed out is not a test.

layer_fixture <- function() {
  withr::local_seed(4242)
  s <- paste(sample(c("A", "C", "G", "T"), 400, replace = TRUE), collapse = "")
  f <- substr(s, 51L, 70L)
  r <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(substr(s, 251L, 270L))
  ))
  # the target base is one base of the AclI site, so REF cuts and every other
  # allele loses the site: a CAPS marker that really reads this locus
  substr(s, 196L, 201L) <- "AACGTT"
  ref <- substr(s, 200L, 200L)
  alt <- setdiff(c("A", "C", "G", "T"), ref)[[1L]]
  alt2 <- setdiff(c("A", "C", "G", "T"), c(ref, alt))[[1L]]
  # ALT-specific probe on the product, with the variant base at its centre
  probe <- substr(s, 191L, 210L)
  substr(probe, 10L, 10L) <- alt
  list(
    seq = s, f = f, r = r, probe = probe,
    snp = tibble::tibble(chrom = "Chr1", pos = 200L, ref = ref, alt = alt),
    alt2 = alt2
  )
}

layer_plan <- function(fx, avoid = NULL, haplotypes = NULL) {
  p <- marker_plan(Biostrings::DNAStringSet(c(Chr1 = fx$seq)))
  if (!is.null(avoid)) p <- p + marker_context(avoid = avoid)
  if (!is.null(haplotypes)) p$haplotypes <- haplotypes
  p
}

layer_avoid <- function(fx, pos, ref, alt) {
  tibble::tibble(
    haplotype = paste0("off_", pos), freq = NA_real_, chrom = "Chr1",
    pos = as.integer(pos), ref = ref, alt = alt
  )
}

layer_marker <- function(fx, class = "marker_taqman", scheme = "taqman", ...) {
  m <- list(
    scheme = scheme,
    snp = fx$snp,
    primers = list(forward = fx$f, reverse = fx$r),
    amplicon = tibble::tibble(start = 51L, end = 270L)
  )
  m <- utils::modifyList(m, list(...))
  structure(m, class = c(class, "marker"))
}

# the ignoring implementation is the marker as designed: no screen ran
expect_layer_ignores <- function(marker) {
  expect_true(tidymarkers:::marker_ok(marker))
}

# ---- 1. efficiency (KASP/ASQ): a template the ALT arm binds as well is not
#         avoided; a far template leaves the margin untouched ------------------
layer_kasp_marker <- function(fx) {
  skip_if_no_oligoarrayaux()
  s <- fx$seq
  as_len <- 20L
  as_start <- fx$snp$pos - as_len + 1L
  as_end <- fx$snp$pos
  seg <- substr(s, as_start, as_end)
  seg_alt <- seg
  substr(seg_alt, nchar(seg_alt), nchar(seg_alt)) <- fx$snp$alt
  alt_primer <- seg_alt
  target_alt <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(seg_alt)))
  alt_on <- tidymarkers:::pcr_efficiency(alt_primer, target_alt)[[1L]]
  structure(
    list(
      scheme = "kasp", snp = fx$snp,
      assay = list(
        as_ref = alt_primer, as_alt = alt_primer, com = strrep("A", 20L),
        as_start = as_start, as_end = as_end, as_len = as_len, strand = "+"
      ),
      efficiency = tibble::tibble(alt_on = alt_on)
    ),
    class = c("marker_assay", "marker")
  )
}

test_that("efficiency avoid: the target allele on another template is rejected", {
  fx <- layer_fixture()
  m <- layer_kasp_marker(fx)
  # a paralog carrying the same ALT base: the ALT arm binds it exactly as well
  same <- layer_plan(fx, avoid = layer_avoid(fx, 200L, fx$snp$ref, fx$snp$alt))
  expect_layer_ignores(m)
  screened <- tidymarkers:::apply_layer_screen(m, same, fx$snp)
  expect_identical(tidymarkers:::marker_ok(screened), FALSE)
  expect_match(screened$layer_note, "avoid")

  # another allele at the same site: the ALT 3' base no longer matches
  other <- layer_plan(fx, avoid = layer_avoid(fx, 200L, fx$snp$ref, fx$alt2))
  expect_true(tidymarkers:::marker_ok(tidymarkers:::apply_layer_screen(m, other, fx$snp)))
})

# ---- 2. fragment (CAPS): the same digest is a false positive -----------------
layer_caps_marker <- function(fx) {
  layer_marker(fx,
    class = "marker_caps", scheme = "caps",
    enzyme = "AclI",
    fragments_ref = list(c(95L, 125L)), fragments_alt = list(c(220L))
  )
}

test_that("fragment avoid: an unchanged digest is rejected, a different one is not", {
  fx <- layer_fixture()
  m <- layer_caps_marker(fx)
  # a paralog carrying the target ALT loses the site exactly as the ALT does:
  # the digest is identical, a false positive the pair cannot reject by itself
  same <- layer_avoid(fx, 200L, fx$snp$ref, fx$snp$alt)
  expect_layer_ignores(m)
  bad <- tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, avoid = same), fx$snp
  )
  expect_identical(tidymarkers:::marker_ok(bad), FALSE)
  expect_equal(nrow(bad$avoid_hits), 1L)

  # a substitution away from the site leaves the REF digest intact: the avoid
  # template gives a different fragment set from ALT and is successfully avoided
  elsewhere <- layer_avoid(fx, 120L, substr(fx$seq, 120L, 120L), fx$alt2)
  good <- tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, avoid = elsewhere), fx$snp
  )
  expect_true(tidymarkers:::marker_ok(good))
  expect_equal(nrow(good$avoid_hits), 0L)
})

# ---- 3. presence (TaqMan/dPCR/CRISPR): a template that still lights is not
#         avoided --------------------------------------------------------------
layer_presence_marker <- function(fx) {
  layer_marker(
    fx,
    class = "marker_taqman", scheme = "taqman",
    probes = tibble::tibble(
      allele = c("REF", "ALT"),
      probe = c(substr(fx$seq, 191L, 210L), fx$probe)
    )
  )
}

test_that("presence avoid: a probe still lit rejects, a silent one does not", {
  fx <- layer_fixture()
  m <- layer_presence_marker(fx)
  # a paralog carrying the target ALT still lights the ALT probe
  same <- layer_avoid(fx, 200L, fx$snp$ref, fx$snp$alt)
  expect_layer_ignores(m)
  bad <- tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, avoid = same), fx$snp
  )
  expect_identical(tidymarkers:::marker_ok(bad), FALSE)

  # another allele under the probe gives no ALT signal: the template is avoided
  other <- layer_avoid(fx, 200L, fx$snp$ref, fx$alt2)
  good <- tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, avoid = other), fx$snp
  )
  expect_true(tidymarkers:::marker_ok(good))
})

# ---- 4. melt (HRM): a template whose amplicon is a different molecule shifts
#         the curve; a template outside the amplicon is not avoided -------------
test_that("melt avoid: an identical amplicon rejects, a shifted one does not", {
  fx <- layer_fixture()
  m <- layer_marker(fx, class = "marker_hrm", scheme = "hrm")
  # a paralog carrying the target ALT melts exactly like the ALT amplicon
  same <- layer_avoid(fx, 200L, fx$snp$ref, fx$snp$alt)
  expect_layer_ignores(m)
  bad <- tidymarkers:::apply_layer_screen(m, layer_plan(fx, avoid = same), fx$snp)
  expect_identical(tidymarkers:::marker_ok(bad), FALSE)

  # an in-amplicon substitution makes a different molecule: the curve shifts
  inside <- layer_avoid(fx, 120L, substr(fx$seq, 120L, 120L), fx$alt2)
  expect_true(tidymarkers:::marker_ok(tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, avoid = inside), fx$snp
  )))
})

# ---- 5. size (Sanger/SNaPshot): a changed peak or read rejects when it is not
#         changed --------------------------------------------------------------
test_that("size avoid: the same peak rejects, a moved band does not", {
  fx <- layer_fixture()
  m <- layer_marker(fx, class = "marker_sanger", scheme = "sanger")
  # a paralog carrying the target ALT reads exactly like the ALT product
  same <- layer_avoid(fx, 200L, fx$snp$ref, fx$snp$alt)
  expect_layer_ignores(m)
  bad <- tidymarkers:::apply_layer_screen(m, layer_plan(fx, avoid = same), fx$snp)
  expect_identical(tidymarkers:::marker_ok(bad), FALSE)

  # an indel inside the product moves the band: the template is avoided
  indel <- layer_avoid(fx, 120L, substr(fx$seq, 120L, 120L), paste0(fx$alt2, fx$alt2))
  expect_true(tidymarkers:::marker_ok(tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, avoid = indel), fx$snp
  )))
})

# ---- 6. haplotypes: a co-segregating variant that destroys the readout ------
test_that("a haplotype that reads as the wrong allele rejects", {
  fx <- layer_fixture()
  m <- layer_caps_marker(fx)
  # a REF haplotype whose co-segregating variant destroys the AclI site reads
  # as the ALT (uncut) pattern: the carrier would be called wrongly
  h <- tibble::tibble(
    haplotype = "H_ref", freq = 0.5, chrom = "Chr1",
    pos = 196L, ref = "A", alt = "C"
  )
  expect_layer_ignores(m)
  bad <- tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, haplotypes = h), fx$snp
  )
  expect_identical(tidymarkers:::marker_ok(bad), FALSE)
  expect_equal(bad$layer_haplotype_hits$haplotype, "H_ref")

  # the same carrier without the site change still reads as REF
  h_ok <- tibble::tibble(
    haplotype = "H_ref", freq = 0.5, chrom = "Chr1",
    pos = 120L, ref = substr(fx$seq, 120L, 120L), alt = fx$alt2
  )
  good <- tidymarkers:::apply_layer_screen(
    m, layer_plan(fx, haplotypes = h_ok), fx$snp
  )
  expect_true(tidymarkers:::marker_ok(good))
})

# ---- 7. traps: a non-assay chemistry screens its own primer pair -------------
test_that("a non-assay marker screens a trap on its own primers", {
  fx <- layer_fixture()
  m <- layer_caps_marker(fx)
  trap <- tibble::tibble(
    homolog_id = "hom1", sequence = paste0("TTTT", fx$f, "CCCC")
  )
  plan <- layer_plan(fx)
  plan$traps <- list(lead = trap)
  plan$trap_policy <- "reject"
  plan$trap_max_mismatch <- 1L
  # the design carries no screen: ignoring the layer accepts it
  expect_null(m$trap_hits)
  expect_true(tidymarkers:::marker_ok(m))
  screened <- tidymarkers:::marker_apply_traps(m, plan, target_id = "lead")
  expect_s3_class(screened, "marker_caps")
  expect_gt(nrow(screened$trap_hits), 0L)
  expect_identical(screened$verdict, "fail")
})

test_that("a marker with no primer pair still records the trap it cannot screen", {
  fx <- layer_fixture()
  m <- structure(list(scheme = "duplex"), class = c("marker_duplex", "marker"))
  plan <- layer_plan(fx)
  plan$traps <- list(lead = tibble::tibble(homolog_id = "hom1", sequence = fx$seq))
  out <- tidymarkers:::marker_apply_traps(m, plan, target_id = "lead")
  expect_s3_class(out$trap_unrepresented, "marker_unrepresented_input")
})

# ---- 8. solve_one applies the screen instead of refusing the chemistry ------
test_that("solve_one rejects a CAPS design whose avoid template reads like ALT", {
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  loci <- tibble::tibble(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
  run <- function(avoid) {
    plan <- marker_plan(genome) + marker_targets(loci) +
      marker_context(avoid = avoid)
    tidymarkers:::solve_one(
      plan, plan$targets, "caps", list(flank = 250L),
      new.env(parent = emptyenv())
    )
  }
  self <- tibble::tibble(
    haplotype = "paralog", freq = NA_real_, chrom = "Chr4",
    pos = 2844L, ref = "T", alt = "C"
  )
  bad <- run(self)
  expect_false(bad$ok)
  expect_match(bad$attempts$cause, "layer screen")
  expect_false(grepl("cannot use", bad$attempts$cause, fixed = TRUE))

  # a variant the digest separates from ALT leaves the CAPS assay valid
  far <- tibble::tibble(
    haplotype = "off", freq = NA_real_, chrom = "Chr4",
    pos = 2724L, ref = "G", alt = "G"
  )
  good <- run(far)
  expect_true(good$ok)
  expect_true(isTRUE(good$marker$avoid_used))
  expect_identical(good$marker$avoid_mode, "fragment")
})
