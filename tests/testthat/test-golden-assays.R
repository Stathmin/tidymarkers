# =============================================================================
#  Golden assays  --  a published oligo set meets the package's own gates
# =============================================================================
#  Each test takes a published primer set from `inst/extdata/`, runs the
#  package's assembler or the scheme's own gate on it, and asserts the published
#  product, band set or allele discrimination.  These are the rows the evidence
#  conversion kept as bucket 2: the extract carries oligos and an outcome, so a
#  package function can be asked the same question.
#
#  Where the paper prints an equal-length AS pair the full
#  `assemble_primer_assay()` runs; where it prints unequal allele arms (the
#  common KASP design) the oligo locator and the allele-severity rule are the
#  package's own discrimination answer, not a copy of the table.

ext <- function(name) {
  readr::read_csv(tm_extdata(name),
    show_col_types = FALSE,
    na = c("", "NA")
  )
}

base3 <- function(x) toupper(substr(x, nchar(x), nchar(x)))

comp <- function(x) as.character(Biostrings::complement(Biostrings::DNAString(x)))

test_that("golden: ye2001 ARMS allele bands are resolvable", {
  y <- ext("ye2001_arms_primer_set.csv")
  for (p in unique(y$polymorphism)) {
    rows <- y[y$polymorphism == p, ]
    inner <- rows$amplicon_bp[grepl("allele$", rows$product)]
    outer <- rows$amplicon_bp[which(rows$product == "outer pair")]
    expect_length(inner, 2L)
    expect_gte(digest_gap(min(inner), outer), KASP_ARMS_WINDOW$band_gap)
  }
  fwd <- y[y$primer_role == "forward_inner", ]
  rev <- y[y$primer_role == "reverse_inner", ]
  expect_equal(base3(fwd$sequence), fwd$allele)
  expect_equal(base3(rev$sequence), unname(vapply(rev$allele, comp, character(1))))
})

test_that("golden: the Badolo KDR LAMP set passes the pool gate", {
  l <- ext("lamp_badolo_kdr2012_primers.csv")
  # the printed FIP carries a `-` linker; the pool screen treats it as N (the
  # documented convention) and warns that N has no dG, so the warning is expected
  pool <- suppressWarnings(lamp_pool_compatibility(setNames(l$sequence_as_printed, l$primer)))
  expect_s3_class(pool, "tbl_df")
  expect_true(all(pool$pass))
  expect_lte(max(pool$run), LAMP_CROSS_RUN)
  bip <- l$sequence_as_printed[grepl("^BIP", l$primer)]
  expect_length(bip, 2L)
  expect_identical(base3(bip[[1L]]), comp(base3(bip[[2L]])))
})

test_that("golden: the SARS-CoV-2 allele arms carry the default mismatch", {
  s <- ext("sars2022_dmas_primers.csv")
  as_arms <- s[grepl("allele-specific", s$role), ]
  expect_true(all(as_arms$artificial_mismatch_offset == -3L))
  expect_true(all(vapply(as_arms$artificial_mismatch_offset, arms_stab_policy, character(1)) == "default"))
  expect_true(all(nchar(as_arms$sequence) == as_arms$length_nt))
  expect_identical(base3(as_arms$sequence), as_arms$primer_3p_base)
})

test_that("golden: the SharpLab KASP arms carry the published tails and alleles", {
  s <- ext("sharplab2021_primers.csv")
  expect_true(all(startsWith(s$primer_fa, KASP_TAIL_FAM)))
  expect_true(all(startsWith(s$primer_fd, KASP_TAIL_HEX)))
  body_fa <- sub(KASP_TAIL_FAM, "", s$primer_fa, fixed = TRUE)
  body_fd <- sub(KASP_TAIL_HEX, "", s$primer_fd, fixed = TRUE)
  expect_equal(nchar(body_fa), nchar(body_fd))
  expect_equal(substr(body_fa, 1L, nchar(body_fa) - 1L), substr(body_fd, 1L, nchar(body_fd) - 1L))
  printed <- strsplit(s$snp, "/", fixed = TRUE)
  expect_true(all(vapply(seq_len(nrow(s)), function(i) {
    setequal(c(base3(body_fa[[i]]), base3(body_fd[[i]])), printed[[i]])
  }, logical(1))))
  expect_true(all(s$as_3p_differs))
})

test_that("golden: the LFD LAMP set passes the pool gate", {
  l <- ext("lamp_snp_lamp_lfd2025_primers.csv")
  seqs <- stats::setNames(l$sequence, l$primer)
  expect_false(any(grepl("[^ACGT]", seqs)))
  pool <- lamp_pool_compatibility(seqs)
  expect_s3_class(pool, "tbl_df")
  # the published set has one self-complementary arm above the pool bar; the
  # package names it rather than hiding it, and no cross-dimer fails
  expect_equal(sum(!pool$pass), 1L)
  expect_identical(pool$a[!pool$pass], "F3")
  expect_identical(pool$kind[!pool$pass], "self")
  expect_false(any(!pool$pass & pool$kind == "cross"))
})

test_that("golden: the C. elegans tetra-primer bands are resolvable", {
  c8 <- ext("celegans2018_arms_primers.csv")
  products <- unique(stats::na.omit(c8$product_bp))
  expect_length(products, 2L)
  expect_gte(digest_gap(products[[1L]], products[[2L]]), KASP_ARMS_WINDOW$band_gap)
  inner <- c8[grepl("allele-specific", c8$role), ]
  expect_true(all(inner$mismatch_offset == -2L))
  expect_true(all(vapply(inner$mismatch_offset, arms_stab_policy, character(1)) == "fallback"))
})

test_that("golden: every Liu 2012 allele pair reaches a Kwok severity class", {
  l <- ext("liu2012_primers.csv")
  pair_a <- substr(l$mismatch_pair, 1L, 1L)
  pair_b <- substr(l$mismatch_pair, 2L, 2L)
  sev <- mapply(marker_mismatch_severity, pair_a, pair_b)
  expect_gt(nrow(l), 1000L)
  expect_true(all(sev[!is.na(sev)] %in% c("severe", "moderate", "minimal", "context_dependent")))
  # the pairs the package leaves unknown are exactly those absent from Kwok
  # 1990's published mismatch table (plus the A:A match); it never guesses
  unclassified <- unique(paste0(pair_a, pair_b)[is.na(sev)])
  expect_setequal(unclassified, c("AA", "AC", "CA", "AT", "TA", "GT"))
})

test_that("golden: the restriction catalogue cuts its own printed site", {
  r <- ext("restriction_enzymes.csv")
  pick <- c("AaaI", "EcoRI", "HindIII", "TaqI")
  r <- r[r$enzyme %in% pick, ]
  expect_equal(nrow(r), length(pick))
  flank <- "GATTACAGATTACAGATTACA"
  for (i in seq_len(nrow(r))) {
    seq <- paste0(flank, r$site[[i]], flank)
    d <- caps_fragments(seq, r[i, c("enzyme", "site", "cut")])
    expect_equal(d$n_sites, 1L, info = r$enzyme[[i]])
    cut_at <- nchar(flank) + r$cut[[i]]
    expect_equal(unlist(d$fragments), c(cut_at, nchar(seq) - cut_at))
  }
})

test_that("golden: the soybean printed panel Tm is reproduced by primer_tm", {
  s <- ext("soybean_worked_panel_primers.csv")
  bodies <- unique(s$body)
  expect_length(bodies, 85L)
  printed <- s$tm_c[match(bodies, s$body)]
  keep <- !is.na(printed)
  tm <- primer_tm(bodies[keep])
  # the printed panel Tm is two-decimal real-time data; the package model is
  # held to within 5 C on every body (the dnaMATE operating-domain error bar)
  expect_lte(max(abs(tm - printed[keep])), 5)
})

test_that("golden: the published TAIR10 trio assembles the documented product", {
  skip_if_cold_demo_cache("genome")
  primers <- ext("case_published_primers.csv")
  alleles <- ext("case_alleles.csv")
  p <- primers[primers$case_id == "tair10_oracle", c("role", "sequence")]
  alt <- alleles[alleles$case_id == "tair10_oracle" & alleles$role == "alt", ]
  snp <- tibble::tibble(chrom = alt$chrom, pos = alt$pos, ref = alt$ref, alt = alt$alt)
  assay <- assemble_primer_assay(ath_genome(), snp, p)
  expect_equal(assay$assay$amplicon, 109L)
  expect_equal(assay$site$alt_covered, 1L)
  expect_equal(base3(assay$assay$as_ref), alt$ref)
  expect_equal(base3(assay$assay$as_alt), alt$alt)
})

test_that("golden: the maize KASP assays carry the printed allele arms", {
  m <- ext("maize_kasp2020_assays.csv")
  m <- m[!is.na(m$primer_allele_x) & !is.na(m$primer_allele_y), ]
  expect_gt(nrow(m), 50L)
  expect_true(all(base3(m$primer_allele_x) != base3(m$primer_allele_y)))
  comp_x <- chartr("ACGT", "TGCA", toupper(m$allele_x_lm11))
  comp_y <- chartr("ACGT", "TGCA", toupper(m$allele_y_cml25))
  want_x <- toupper(m$allele_x_lm11)
  want_y <- toupper(m$allele_y_cml25)
  expect_true(all(base3(m$primer_allele_x) %in% c(want_x, comp_x)))
  expect_true(all(base3(m$primer_allele_y) %in% c(want_y, comp_y)))
  # the printed common primer is an exact site of the published flanks
  rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
  hit <- vapply(seq_len(nrow(m)), function(i) {
    template <- paste0(m$left_flank_50bp[[i]], m$allele_x_lm11[[i]], m$right_flank_50bp[[i]])
    grepl(m$primer_common[[i]], template, fixed = TRUE) ||
      grepl(rc(m$primer_common[[i]]), template, fixed = TRUE)
  }, logical(1))
  expect_true(all(hit))
})

test_that("golden: the wheat platform KASP arms carry the bracketed alleles", {
  w <- ext("wheat_platform2019_kasp_assays.csv")
  w <- w[!is.na(w$kasp_allele1) & grepl("\\[[ACGT]/[ACGT]\\]", w$target_sequence), ]
  expect_gt(nrow(w), 10L)
  for (i in seq_len(nrow(w))) {
    bracket <- regmatches(w$target_sequence[[i]], regexpr("\\[[ACGT]/[ACGT]\\]", w$target_sequence[[i]]))
    alleles <- toupper(strsplit(gsub("\\[|\\]", "", bracket), "/")[[1L]])
    bases <- c(base3(w$kasp_allele1[[i]]), base3(w$kasp_allele2[[i]]))
    if (isTRUE(w$as_3p_is_complement[[i]])) {
      bases <- chartr("ACGT", "TGCA", bases)
    }
    expect_setequal(bases, alleles)
  }
})
