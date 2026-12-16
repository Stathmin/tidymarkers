# Haplotype model: per-position frequencies and co-segregation from haplotypes,
# and which AS primer each haplotype is expected to bind.

# target at 250 on a fixed genome; H1 carries REF, H2/H3 carry ALT at 250 and
# both share a variant at 260 (so 260 co-segregates with the ALT allele).
hap_fixture <- function() {
  W <- withr::with_seed(4L, paste(sample(c("A", "C", "G", "T"), 500L, TRUE), collapse = ""))
  ref <- substring(W, 250L, 250L)
  snp <- tibble::tibble(chrom = "Chr1", pos = 250L, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L])
  b240 <- substring(W, 240L, 240L)
  b260 <- substring(W, 260L, 260L)
  haps <- tibble::tibble(
    haplotype = c("H1", "H2", "H2", "H3", "H3"),
    freq = c(0.5, 0.3, 0.3, 0.2, 0.2),
    chrom = "Chr1", pos = c(240L, 250L, 260L, 250L, 260L),
    ref = c(b240, ref, b260, ref, b260),
    alt = c("A", snp$alt, "A", snp$alt, "A")
  )
  list(genome = Biostrings::DNAStringSet(c(Chr1 = W)), snp = snp, haps = haps)
}

test_that("haplotypes give per-position frequencies and co-segregation", {
  m <- hap_fixture()
  hv <- haplotype_variants(m$haps, m$snp)
  # the position at 260 is carried by H2+H3 -> freq 0.3 + 0.2
  expect_equal(hv$variants$pop_freq[hv$variants$pos == 260L], 0.5, tolerance = 1e-9)
  expect_equal(hv$variants$pop_freq[hv$variants$pos == 240L], 0.5, tolerance = 1e-9)
  # 260 rides the ALT haplotypes exactly -> linked to the target; 240 (H1) is not
  # an ALT ride, and is reported per haplotype
  expect_equal(unique(hv$linked$target), 250L)
  expect_equal(unique(hv$linked$linked), 260L)
  expect_setequal(hv$linked$haplotype, c("H2", "H3"))
  expect_true(all(hv$linked$shared))
  expect_setequal(hv$alt, c("H2", "H3"))
  expect_equal(hv$ref, "H1")
})

test_that("an ALT haplotype with no co-segregating position answers no linked table", {
  # a bind of nothing is a 0x0 table, never NULL: the old fallback let it
  # through and the caller saw a one-column table with no `target`/`linked`
  # (ADR 0181)
  m <- hap_fixture()
  haps <- m$haps[m$haps$pos == 250L, , drop = FALSE]
  extra <- tibble::tibble(
    haplotype = "H1", freq = 0.5, chrom = "Chr1",
    pos = 240L, ref = m$haps$ref[m$haps$pos == 240L][1L], alt = "A"
  )
  hv <- haplotype_variants(dplyr::bind_rows(haps, extra), m$snp)
  expect_null(hv$linked)
})

test_that("only the ALT haplotypes' shared variants are baked", {
  m <- hap_fixture()
  b210 <- substring(m$genome[["Chr1"]], 210L, 210L)
  haps <- dplyr::bind_rows(
    m$haps,
    tibble::tibble(haplotype = "H2", freq = 0.3, chrom = "Chr1", pos = 210L, ref = b210, alt = "A")
  )
  hv <- haplotype_variants(haps, m$snp)
  # 260 is carried by both ALT haplotypes -> shared; 210 by H2 alone -> not
  expect_true(all(hv$linked$shared[hv$linked$linked == 260L]))
  expect_false(any(hv$linked$shared[hv$linked$linked == 210L]))
})

test_that("design_as_primers bakes a linked indel length-aware", {
  skip_if_no_oligoarrayaux()
  W <- Biostrings::DNAString(paste(rep("ACGT", 40L), collapse = ""))
  plain <- design_as_primers(W, 40L, "T", "A", strands = "+", lengths = 22L, stab_ats = NA)
  b <- as.character(Biostrings::subseq(W, 30L, 30L))
  linked <- tibble::tibble(offset = 30L, ref = b, alt = "")
  baked <- design_as_primers(W, 40L, "T", "A", strands = "+", lengths = 22L, stab_ats = NA, linked = linked)
  expect_equal(nchar(baked$alt_primer), 22L)
  expect_false(identical(baked$alt_primer, plain$alt_primer)) # the deletion shifted it
})

test_that("a haplotype window is judged before the template signature", {
  m <- hap_fixture()
  # NA used to print the signature `NA:NA:NA` for every haplotype and a vector
  # was recycled per table row, so distinct templates shared one group (ADR 0103)
  for (bad in list(NA, c(5L, 10L), "5", -5L, 0L, 5.5, Inf)) {
    expect_error(haplotype_groups(m$haps, m$snp, window = bad), "`window`", fixed = TRUE)
    # the cover path refuses before it designs anything
    expect_error(
      haplotype_cover(m$haps, m$snp, function(hp) NULL, window = bad),
      "`window`",
      fixed = TRUE
    )
  }
  # a legal half-width that reaches both flanks keeps H2/H3 together and H1 apart
  g <- haplotype_groups(m$haps, m$snp, window = 12L)
  expect_equal(nrow(g), 3L)
  expect_equal(sum(g$group == g$group[g$haplotype == "H2"]), 2L)
  expect_equal(
    sort(unique(haplotype_groups(m$haps, m$snp)$group)),
    sort(unique(g$group))
  )
})

test_that("haplotype_hits says which AS primer each haplotype should bind", {
  m <- hap_fixture()
  hv <- haplotype_variants(m$haps, m$snp)
  hits <- haplotype_hits(m$haps, m$snp, as_start = 235L, as_end = 255L, alt_hap = hv$alt)
  expect_equal(nrow(hits), 3L)
  expect_equal(hits$primer[hits$haplotype == "H1"], "AS_ref")
  expect_equal(hits$primer[hits$haplotype %in% c("H2", "H3")], c("AS_alt", "AS_alt"))
  # H2/H3 carry the 260 variant, which sits OUTSIDE this footprint -> clean bind
  expect_true(all(hits$binds[hits$haplotype %in% c("H2", "H3")]))
})

test_that("any marker can carry population haplotypes and report ALT frequency", {
  snp <- tibble::tibble(chrom = "Chr1", pos = 300L, ref = "A", alt = "G")
  h <- tibble::tibble(
    haplotype = c("H1", "H1", "H2", "H0"),
    freq = c(0.55, 0.55, 0.25, 0.20),
    chrom = "Chr1", pos = c(300L, 310L, 300L, 320L),
    ref = c("A", "C", "A", "G"), alt = c("G", "T", "G", "A")
  )
  m <- marker_attach_haplotypes(list(snp = snp, amplicon = tibble::tibble(start = 250L, end = 350L)), h, snp)
  expect_equal(m$population$alt_freq, 0.8)
  expect_equal(m$population$n_haplotypes, 3L)
  expect_equal(m$population$n_alt_haplotypes, 2L)
  ch <- marker_population_checks(m)
  expect_equal(ch$value[ch$name == "ALT freq"], "80%")
  expect_equal(ch$status[ch$name == "ALT freq"], "ok")
})

test_that("a partially measured ALT frequency is unknown, not the measured part", {
  snp <- tibble::tibble(chrom = "Chr1", pos = 300L, ref = "A", alt = "G")
  h <- tibble::tibble(
    haplotype = c("H1", "H2", "H0"),
    freq = c(0.06, NA, 0.4),
    chrom = "Chr1", pos = c(300L, 300L, 320L),
    ref = c("A", "A", "G"), alt = c("G", "G", "A")
  )
  marker <- list(
    snp = snp, haplotypes = tidymarkers:::normalise_haplotypes(h),
    amplicon = tibble::tibble(start = 250L, end = 350L)
  )
  # one ALT carrier is measured (6 %), one is not: the sum is not a total
  m <- marker_attach_haplotypes(marker, h, snp)
  expect_true(is.na(m$population$alt_freq))
  expect_true(is.na(m$population$ref_freq))
  alt <- tidymarkers:::marker_alt_alleles(m)
  expect_true(is.na(alt$freq[alt$alt == "G"]))
  ch <- marker_population_checks(m)
  expect_equal(ch$value[ch$name == "ALT freq"], "-")
  expect_equal(ch$status[ch$name == "ALT freq"], "broken")
  # the gate reads a "-" as unknown, never a pass and never a fail
  g <- tidymarkers:::marker_population_gate(m)
  expect_true(is.na(g$pass[g$name == "ALT freq"]))
  # fully measured rows keep their number and their verdict
  h$freq <- c(0.06, 0.54, 0.4)
  m <- marker_attach_haplotypes(marker, h, snp)
  expect_equal(m$population$alt_freq, 0.6)
  expect_equal(
    marker_population_checks(m)$value[marker_population_checks(m)$name == "ALT freq"],
    "60%"
  )
})

test_that("a frequency floor is a proportion (ADR 0086)", {
  snp <- tibble::tibble(chrom = "Chr1", pos = 305L, ref = "C", alt = "T")
  h <- tibble::tibble(
    haplotype = c("H1", "H2"),
    freq = c(0.6, 0.4), chrom = "Chr1", pos = 305L,
    ref = "C", alt = c("T", "C")
  )
  marker <- list(snp = snp)
  expect_error(
    marker_attach_haplotypes(marker, h, snp, min_alt_freq = 5),
    "\\[0, 1\\]"
  )
  expect_error(
    marker_attach_haplotypes(marker, h, snp, min_alt_freq = NA_real_),
    "\\[0, 1\\]"
  )
  m <- marker_attach_haplotypes(marker, h, snp)
  expect_error(marker_population_checks(m, min_alt_freq = -1), "\\[0, 1\\]")
  expect_error(marker_population_checks(m, min_alt_freq = NA_real_), "\\[0, 1\\]")
  # the marker's own floor is the default and still decides the row
  expect_equal(marker_population_checks(m, min_alt_freq = 0.7)$status[1L], "broken")
})

test_that("a coverage ratio needs every weight, an unmeasured one is unknown", {
  mk <- function(freqs, binds) {
    list(
      population = tibble::tibble(
        alt_freq = sum(freqs, na.rm = TRUE), n_haplotypes = length(freqs),
        n_alt_haplotypes = 1L, min_alt_freq = 0.01
      ),
      haplotype_hits = tibble::tibble(
        haplotype = paste0("H", seq_along(freqs)), freq = freqs, binds = binds
      )
    )
  }
  row <- function(m) {
    pop <- tidymarkers:::marker_population_checks(m)
    pop[pop$name == "hap covered", ]
  }
  # every share known: the ratio is the population's coverage
  expect_equal(row(mk(c(0.05, 0.475, 0.475), c(TRUE, FALSE, FALSE)))$value, "5%")
  expect_equal(row(mk(c(0.05, 0.475, 0.475), c(TRUE, FALSE, FALSE)))$status, "broken")
  expect_equal(row(mk(c(0.98, 0.01, 0.01), c(TRUE, TRUE, TRUE)))$status, "ok")
  # an unmeasured share is not a zero-weight haplotype: dropping it from both
  # sides of the ratio reported the known part as the whole population
  # (5% + NA + NA answered "100%" and `ok`), ADR 0130
  expect_equal(row(mk(c(0.05, NA, NA), c(TRUE, FALSE, FALSE)))$value, "-")
  expect_equal(row(mk(c(0.05, NA, NA), c(TRUE, FALSE, FALSE)))$status, "broken")
  # an unresolved binding is unknown for the same reason
  expect_equal(row(mk(c(0.5, 0.5), c(TRUE, NA)))$value, "-")
  # and the gate grades that "-" as unknown, never a pass
  g <- tidymarkers:::marker_population_gate(mk(c(0.05, NA, NA), c(TRUE, FALSE, FALSE)))
  expect_true(is.na(g$pass[g$name == "hap covered"]))
})

test_that("assemble_kasp_assay accepts haplotypes and reports the hits", {
  skip_if_no_oligoarrayaux()
  m <- hap_fixture()
  a <- suppressWarnings(assemble_kasp_assay(m$genome, m$snp, haplotypes = m$haps, flank = 150L, cores = 1L))
  if (inherits(a, "marker_doomed")) skip("the synthetic haplotype did not assemble")
  expect_true(!is.null(a$haplotypes))
  expect_equal(nrow(a$haplotype_hits), 3L)
  expect_true(all(c("haplotype", "freq", "target_allele", "primer", "binds") %in% names(a$haplotype_hits)))
  a <- marker_attach_haplotypes(a, m$haps, m$snp)
  pop <- marker_population_checks(a)
  expect_true(all(c("ALT freq", "haplotypes", "ALT haplotypes", "hap covered") %in% pop$name))
  # the co-segregating variant was baked into the ALT haplotype
  expect_true(!is.null(a$selection$linked) && nrow(a$selection$linked) >= 1L)
  # the layered haplotype track renders, and the full plot still assembles
  expect_s3_class(haplotype_layers(a, m$snp, span = c(200, 300)), "ggplot")
  v <- haplotype_variants(m$haps, m$snp)$variants
  expect_s3_class(plot_primers(a, v, m$snp, genome = m$genome), "patchwork")
})

test_that("marker_run_context stores variants and haplotypes unchanged", {
  g <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 20L)))
  v <- tibble::tibble(chrom = "Chr1", pos = 10L, alt = "A")
  h <- tibble::tibble(
    haplotype = c("H1", "H2"), freq = c(0.4, 0.6), chrom = "Chr1",
    pos = c(10L, 20L), ref = c("C", "G"), alt = c("A", "T")
  )
  ctx <- marker_run_context(g, variants = v, population = h)
  expect_s3_class(ctx, "marker_run_context")
  expect_identical(ctx$genome, g)
  expect_identical(ctx$variants, v)
  expect_identical(ctx$population, h)
  expect_identical(ctx$haplotypes, h)
})

test_that("a context with no population leaves it unset", {
  g <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 20L)))
  ctx <- marker_run_context(g)
  expect_null(ctx$population)
})

test_that("a context with known haplotypes attaches $population on design", {
  f <- hap_fixture()
  ctx <- marker_run_context(f$genome, population = f$haps)
  args <- marker_run_context_args(ctx)
  expect_identical(args$haplotypes, f$haps)
  # the existing attach path computes the frequency from the haplotypes
  marker <- marker_attach_haplotypes(list(snp = f$snp), args$haplotypes, f$snp)
  expect_equal(marker$population$alt_freq, 0.5)
})

test_that("a haplotype row is admitted only with a real frequency and locus", {
  hp <- function(...) {
    tidymarkers:::normalise_haplotypes(tibble::tibble(...))
  }
  ok <- list(
    haplotype = "H1", freq = 0.5, chrom = "Chr1", pos = 250L, ref = "A", alt = "G"
  )
  expect_equal(nrow(do.call(hp, ok)), 1L)
  # NA is an unmeasured frequency, not a bad number
  expect_equal(nrow(do.call(hp, utils::modifyList(ok, list(freq = NA_real_)))), 1L)
  expect_error(do.call(hp, utils::modifyList(ok, list(freq = NaN))), "finite value")
  expect_error(do.call(hp, utils::modifyList(ok, list(freq = Inf))), "finite value")
  expect_error(do.call(hp, utils::modifyList(ok, list(freq = -0.1))), "\\[0, 1\\]")
  expect_error(do.call(hp, utils::modifyList(ok, list(pos = 0L))), "positive integer")
  # `as.integer()` would make 250.9 a locus at 250; the row is refused instead
  expect_error(do.call(hp, utils::modifyList(ok, list(pos = 250.9))), "positive integer")
  expect_error(do.call(hp, utils::modifyList(ok, list(chrom = ""))), "chromosome")
  expect_error(do.call(hp, utils::modifyList(ok, list(alt = "G?"))), "DNA alleles")
  # a proportion is judged in its spelling: the cast answers a factor as its
  # code (`0.4` became 1, a share of 100 %) and an unparseable share as `NA`,
  # which is the documented "unmeasured" value (ADR 0129).
  expect_error(
    do.call(hp, utils::modifyList(ok, list(freq = factor("0.4")))),
    "got factor 0.4"
  )
  expect_error(
    suppressWarnings(do.call(hp, utils::modifyList(ok, list(freq = "60%")))),
    "got character 60%"
  )
  expect_error(
    suppressWarnings(do.call(hp, utils::modifyList(ok, list(freq = "0,6")))),
    "got character 0,6"
  )
})

test_that("multi-chromosome haplotype tables stay per chromosome per target", {
  haps <- tibble::tibble(
    haplotype = c("chr1_H1", "chr1_H2", "chr2_H1"),
    freq = c(0.5, 0.5, 1),
    chrom = c("1", "1", "2"),
    pos = c(100L, 100L, 100L),
    ref = c("A", "A", "A"),
    alt = c("G", "A", "G")
  )
  snp <- tibble::tibble(chrom = "1", pos = 100L, ref = "A", alt = "G")
  hv <- haplotype_variants(haps, snp)
  expect_setequal(hv$alt, "chr1_H1")
  expect_setequal(names(hv$freqs), c("chr1_H1", "chr1_H2"))
  hits <- haplotype_hits(haps, snp, as_start = 90L, as_end = 110L, alt_hap = hv$alt)
  expect_setequal(hits$haplotype, c("chr1_H1", "chr1_H2"))

  target <- tibble::tibble(label = "t1", chrom = "1", pos = 100L, ref = "A", alt = "G")
  inf <- marker_informativeness(target, haplotypes = haps)
  expect_equal(inf$alt_freq, 0.5)
  expect_equal(inf$n_lines, 2L)
})
