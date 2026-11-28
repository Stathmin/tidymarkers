# Allele sets and the multi-allelic (degenerate-primer) KASP criterion.

test_that("iupac_code inverts the Biostrings alphabet", {
  expect_equal(iupac_code("A"), "A")
  expect_equal(iupac_code(c("C", "G")), "S")
  expect_equal(iupac_code(c("C", "G", "T")), "B")
  expect_equal(iupac_code(c("A", "C", "G", "T")), "N")
  expect_equal(iupac_code(character()), NA_character_)
  expect_equal(iupac_code(c("A", "N")), NA_character_)
})

test_that("marker_site_class names the designable and the hopeless sites", {
  b <- marker_site_class("A", "G")
  expect_equal(b$class, "biallelic")
  expect_true(b$disc)

  # two SNP ALTs whose consensus excludes REF: one degenerate primer covers both
  d <- marker_site_class("A", c("T", "G"))
  expect_equal(d$class, "degenerate")
  expect_true(d$disc)
  expect_equal(d$code, "K")

  # a lone SNP ALT is always separable, including the A/T and C/G transversions
  # (a strong same-base mismatch on the wrong template)
  c1 <- marker_site_class("A", "T")
  expect_equal(c1$class, "biallelic")
  expect_true(c1$disc)
  expect_equal(marker_site_class("C", "G")$class, "biallelic")

  # non-SNP ALTs are the indel path's business and ARE designable there; a lone
  # REF is nothing
  ind <- marker_site_class("A", "AT")
  expect_equal(ind$class, "indel")
  expect_true(ind$disc)
  none <- marker_site_class("A", "A")
  expect_equal(none$class, "none")
  expect_false(none$disc)
})

test_that("marker_site_class judges the REF allele, not only the ALTs", {
  # a multi-base REF is a deletion: the reported class must not claim a SNP
  # site (assemble_kasp_assay() exports this class as site$class)
  del <- marker_site_class("AC", "A")
  expect_equal(del$class, "indel")
  expect_true(del$disc)
  expect_equal(marker_site_class("AC", c("A", "GT"))$class, "indel")
  # an allele is not a spelling: lowercase is the same allele as uppercase
  expect_equal(marker_site_class("a", "A")$class, "none")
  expect_false(marker_site_class("a", "A")$disc)
  expect_equal(marker_site_class("a", "g")$class, "biallelic")
  expect_equal(marker_site_class("A", c("g", "G"))$n_alt, 1L)
  # an unset REF names no site; it is not the indel path's input
  unset <- marker_site_class(NA_character_, "G")
  expect_equal(unset$class, "none")
  expect_false(unset$disc)
})

test_that("marker_snp_alts resolves an ALT roster into the set the primer must cover", {
  # a biallelic target: one ALT, nothing degenerate
  one <- marker_snp_alts(tibble::tibble(chrom = "Chr1", pos = 1L, ref = "A", alt = "G"))
  expect_false(one$degenerate)
  expect_equal(one$alt_pass, "G")
  # an all-SNP multi-allelic target: one degenerate primer must cover BOTH ALTs
  two <- marker_snp_alts(tibble::tibble(chrom = "Chr1", pos = 1L, ref = "A", alt = "G", alt2 = "C"))
  expect_true(two$degenerate)
  expect_setequal(two$alt_pass, c("G", "C"))
  # an "alt2" equal to the REF base is not an ALT: it must not enter the
  # degenerate 3' code, or the ALT primer would also extend the REF template
  ref_alt <- marker_snp_alts(tibble::tibble(chrom = "Chr1", pos = 1L, ref = "A", alt = "G", alt2 = "A"))
  expect_false(ref_alt$degenerate)
  expect_false("A" %in% ref_alt$alt_pass)
  # the same holds across case: an allele is not a spelling
  lower_ref <- marker_snp_alts(tibble::tibble(chrom = "Chr1", pos = 1L, ref = "a", alt = "G", alt2 = "A"))
  expect_false(lower_ref$degenerate)
  expect_equal(lower_ref$alt_pass, "G")
  # a lower-case ALT roster is still the degenerate site it is
  lower_alt <- marker_snp_alts(tibble::tibble(chrom = "Chr1", pos = 1L, ref = "A", alt = "g", alt2 = "C"))
  expect_true(lower_alt$degenerate)
  expect_setequal(lower_alt$alt_pass, c("G", "C"))
  # and one ALT spelled twice is one ALT, not a multi-allelic site
  expect_false(marker_snp_alts(
    tibble::tibble(chrom = "Chr1", pos = 1L, ref = "A", alt = "G", alt2 = "g")
  )$degenerate)
})
