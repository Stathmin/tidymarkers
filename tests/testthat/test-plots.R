test_that("clamp_window follows the primer's 3' end on either strand", {
  expect_equal(clamp_window(10L, 19L, forward = TRUE, n = 5L), c(15L, 19L))
  expect_equal(clamp_window(10L, 19L, forward = FALSE, n = 5L), c(10L, 14L))
})

test_that("one letter size rule covers primers and the amplicon they sit on", {
  # a short KASP product and a long Sanger read share the same scale within a
  # plot, but a long product shrinks the whole stack
  expect_equal(letter_size_for_span(c(1L, 100L)), LETTER_SIZE_DEFAULT)
  expect_lt(letter_size_for_span(c(1L, 600L)), letter_size_for_span(c(1L, 100L)))
  expect_equal(letter_size_for_span(c(1L, 600L)), 0.9)
  # ADR 0238 readability: the generic map keeps the readable letter floor (1.9)
  expect_equal(letter_size_for_map(c(1L, 600L)), LETTER_SIZE_MIN)
  expect_equal(LETTER_SIZE_MIN, 1.9)
})

test_that("every registered criterion and cap Tm row has a short tumbler label", {
  crit <- marker_criteria()
  labels <- unique(crit$label)
  expect_true(all(labels %in% names(CHECK_SHORT_MAP)))
  short <- check_short(labels)
  expect_false(anyNA(short))
  expect_true(all(nzchar(short)))
  expect_true(all(nchar(short) <= 16L))
  # the label -> short table is the single, backtraceable source
  expect_equal(check_short(names(CHECK_SHORT_MAP)), unname(CHECK_SHORT_MAP))
  expect_true(all(c(
    "melting temperature forward primer", "melting temperature reverse primer",
    "Tm F", "Tm R"
  ) %in% names(CHECK_SHORT_MAP)))

  skip_if_no_oligoarrayaux()
  x <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 300L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 250L, end = 350L),
      primers = list(
        forward = "ACGTACGTACGTACGTACGT", reverse = "TGCATGCATGCATGCATGCA"
      )
    ),
    class = c("marker_caps", "marker")
  )
  checks <- marker_primer_checks(x, "caps")
  tm <- checks[grepl("^Tm ", checks$name), ]
  expect_equal(nrow(tm), 2L)
  expect_setequal(tm$name, c("Tm F", "Tm R"))
  expect_true(all(tm$name %in% names(CHECK_SHORT_MAP)))
  expect_false(any(grepl("melting temperature", tm$name)))
})

test_that("map_spec is the only amplicon/primer row constructor", {
  m <- list(
    amplicon = tibble::tibble(start = 10L, end = 100L),
    primers = list(forward = "ACGT", reverse = "TGCA")
  )
  spec <- map_spec(
    m,
    features = map_pair_rows(m, 10L, 100L),
    sequences = list(forward = "ACGT", reverse = "TGCA")
  )
  # Shared ordering rule (ADR 0238 section 2 / user QA): oligo rows sit above
  # the amplicon, which is the last map row before variants/feature.
  expect_equal(spec$feature, c("forward", "reverse", "amplicon"))
  expect_equal(spec$seq, c("ACGT", "TGCA", NA_character_))
  expect_equal(spec$start, c(10L, 97L, 10L))
})

test_that("only primers inherit the 3' clamp", {
  expect_equal(
    feature_clamp_n(c("primer", "seq", "probe", "guide", "site", "blocker")),
    c(5L, 5L, 0L, 0L, 0L, 0L)
  )
})

test_that("primer nose carries Tm text and a status dot", {
  spec <- tibble::tibble(
    feature = c("forward", "reverse"),
    start = c(10L, 90L), end = c(29L, 109L),
    strand = c("+", "-"), kind = "primer",
    seq = c("ACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCA"),
    y = c(2L, 1L)
  )
  nose <- primer_nose_spec(spec, "caps")
  expect_equal(nrow(nose), 2L)
  expect_true(all(grepl("\u00b0C", nose$label)))
  expect_true(all(c("label_x", "dot_x", "hjust", "status") %in% names(nose)))
})

test_that("a generic map replaces the SNP strip with a haplotype track", {
  x <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 300L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 250L, end = 350L),
      primers = list(
        forward = "ACGTACGTACGTACGTACGT", reverse = "TGCATGCATGCATGCATGCA"
      ),
      site = NULL,
      haplotypes = tibble::tibble(
        haplotype = c("H1", "H2", "H1"), freq = c(0.6, 0.4, 0.6),
        chrom = "Chr1", pos = c(300L, 300L, 310L),
        ref = c("A", "A", "C"), alt = c("G", "G", "T")
      )
    ),
    class = c("marker_caps", "marker")
  )
  expect_s3_class(plot_marker_map(x, "caps"), "patchwork")
})

test_that("generic map draws amplicon letters, primer letters and site motif with cut", {
  seq <- paste0(strrep("A", 10L), "GAATTC", strrep("C", 44L))
  genome <- Biostrings::DNAStringSet(c(Chr1 = seq))
  x <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 20L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 1L, end = 60L),
      primers = list(
        forward = substr(seq, 1L, 18L),
        reverse = as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(seq, 43L, 60L))
        ))
      ),
      site = tibble::tibble(
        start = 11L, end = 16L, motif = "GAATTC", cut = 1L,
        enzyme = "EcoRI", dcaps = FALSE
      )
    ),
    class = c("marker_caps", "marker")
  )
  spec <- marker_map_spec(x, "caps")
  expect_equal(spec$seq[spec$feature == "enzyme site"], "GAATTC")
  expect_equal(spec$cut[spec$feature == "enzyme site"], 1L)

  p <- plot_marker_map(x, "caps", genome = genome)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  texts <- dplyr::bind_rows(lapply(b$data, function(d) {
    if (!all(c("label", "x", "y", "colour") %in% names(d))) {
      return(NULL)
    }
    tibble::tibble(
      label = as.character(d$label), x = as.numeric(d$x),
      y = as.numeric(d$y), colour = as.character(d$colour)
    )
  }))
  # amplicon row carries all 60 sequence letters and sits under the primers
  rows_n <- table(texts$y)
  amp_y <- as.numeric(names(rows_n)[rows_n == 60L])
  expect_length(amp_y, 1L)
  amp <- texts[texts$y == amp_y, , drop = FALSE]
  expect_equal(nrow(amp), 60L)
  expect_equal(paste(amp$label[order(amp$x)], collapse = ""), seq)
  expect_true(all(texts$y[grepl("^[ACGT]{18}$", texts$label)] > amp_y))
  # site motif letters and the cut base highlighted
  ys <- unique(texts$y)
  hit <- vapply(ys, function(yy) {
    d <- texts[texts$y == yy & texts$x >= 11 & texts$x <= 16, , drop = FALSE]
    nrow(d) == 6L && setequal(d$x, 11:16) &&
      identical(paste(d$label[order(d$x)], collapse = ""), "GAATTC")
  }, logical(1))
  expect_true(any(hit))
  site_ys <- ys[hit]
  expect_true(any(vapply(site_ys, function(yy) {
    any(texts$colour[texts$y == yy & texts$x >= 11 & texts$x <= 16] == "#d7301f")
  }, logical(1))))

  # no sequence and no genome: still a plot, never an error
  expect_s3_class(plot_marker_map(x, "caps"), "ggplot")
})

test_that("generic ideogram draws from stored screen data without a genome", {
  seq <- strrep("ACGT", 30L)
  x <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 30L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 1L, end = 120L),
      primers = list(
        forward = substr(seq, 1L, 20L),
        reverse = as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(seq, 101L, 120L))
        ))
      ),
      products = list(pair = tibble::tibble(
        chrom = "Chr1", start = 1L, end = 120L,
        amplicon = seq
      )),
      off_targets = list(
        forward = tibble::tibble(chrom = "Chr1", start = 10L, end = 29L),
        reverse = tibble::tibble(chrom = "Chr2", start = 100L, end = 119L)
      )
    ),
    class = c("marker_caps", "marker")
  )
  io <- marker_ideogram(x, NULL)
  expect_s3_class(io, "ggplot")
  expect_true(isTRUE(attr(io, "tidymarkers_ideogram")))
  b <- ggplot2::ggplot_build(io)
  chroms <- as.character(b$layout$layout$chrom)
  expect_true(all(c("Chr1", "Chr2") %in% chroms))
  io_genome <- marker_ideogram(x, Biostrings::DNAStringSet(
    c(Chr1 = seq, Chr2 = seq, Chr3 = seq)
  ))
  expect_s3_class(io_genome, "ggplot")
  b_genome <- ggplot2::ggplot_build(io_genome)
  expect_true("Chr3" %in% as.character(b_genome$layout$layout$chrom))

  # idempotent: a primary figure already carrying the panel is not wrapped again
  primary <- patchwork::wrap_plots(plot_marker_map(x, "caps"), io, ncol = 1)
  expect_true(tidymarkers:::figure_has_ideogram(primary))
  wrapped <- marker_composite(primary, x, "caps", "caps")
  expect_identical(length(wrapped$patches$plots), 1L)
})

test_that("ideogram height is one shared KASP layout rule", {
  expect_equal(tidymarkers:::MARKER_IDEOGRAM_PANEL_HEIGHT, 3)
  expect_equal(
    tidymarkers:::MARKER_BODY_PANEL_HEIGHT,
    tidymarkers:::MARKER_MAP_PANEL_HEIGHT + tidymarkers:::MARKER_VARIANT_PANEL_HEIGHT
  )
  seq <- strrep("ACGT", 30L)
  x <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 30L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 1L, end = 120L),
      primers = list(
        forward = substr(seq, 1L, 20L),
        reverse = as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(seq, 101L, 120L))
        ))
      ),
      off_targets = list(
        forward = tibble::tibble(chrom = "Chr1", start = 10L, end = 29L)
      )
    ),
    class = c("marker_caps", "marker")
  )
  w <- marker_composite(plot_marker_map(x, "caps"), x, "caps", "caps")
  inner <- w$patches$plots[[1L]]
  expect_equal(
    inner$patches$layout$heights,
    c(tidymarkers:::MARKER_BODY_PANEL_HEIGHT, tidymarkers:::MARKER_IDEOGRAM_PANEL_HEIGHT)
  )
})

test_that("map Tm nose sits outside the primer arrows", {
  seq <- paste0(strrep("A", 10L), "GAATTC", strrep("C", 256L))
  x <- structure(
    list(
      snp = tibble::tibble(chrom = "Chr1", pos = 20L, ref = "A", alt = "G"),
      amplicon = tibble::tibble(start = 1L, end = 272L),
      primers = list(
        forward = substr(seq, 1L, 24L),
        reverse = as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(seq, 249L, 272L))
        ))
      )
    ),
    class = c("marker_caps", "marker")
  )
  spec <- marker_map_spec(x, "caps")
  spec$feature <- factor(spec$feature, levels = rev(unique(spec$feature)))
  spec$y <- as.integer(spec$feature)
  spec$forward <- spec$strand == "+"
  nose <- primer_nose_spec(spec, "caps", span = c(1L, 272L))
  fwd <- nose[nose$y == spec$y[spec$feature == "forward"], , drop = FALSE]
  rev <- nose[nose$y == spec$y[spec$feature == "reverse"], , drop = FALSE]
  expect_gt(fwd$label_x, 24)
  expect_lt(rev$label_x, 249)
  expect_gt(abs(fwd$dot_x - fwd$x), abs(fwd$label_x - fwd$x))
  expect_gt(abs(rev$dot_x - rev$x), abs(rev$label_x - rev$x))
  expect_gte(abs(fwd$label_x - fwd$x), 5)
})

test_that("gel_spec owns band colour and Poisson width", {
  g <- gel_spec(c("REF", "ALT"), c(100, 120), c(TRUE, FALSE))
  expect_equal(g$col, c(GEL_DIAG, GEL_SHARED))
  expect_true(all(g$width > 0.2 & g$width <= 0.4))
  expect_equal(g$x, c(1, 2))
})

test_that("clamp_n = 0 keeps every base plain", {
  d <- oligo_letters("ACGTACGT", 1L, 8L, TRUE, "probe", clamp_n = 0L)
  expect_true(all(d$face == "plain"))
})

test_that("oligo_letters displays a non-DNA mark without DNA structure lookup", {
  d <- oligo_letters("ACGTXACGT", 1L, 9L, TRUE, "probe")
  expect_equal(nrow(d), 9L)
  expect_equal(d$letter[5L], "X")
})

test_that("oligo_letters accepts reusable span and base marks", {
  d <- oligo_letters("ACGTACGT", 10L, 17L, TRUE, "p",
    spans = tibble::tibble(from = 2L, to = 3L, colour = "#ff0000"),
    bases = tibble::tibble(pos = 2L, face = "bold")
  )
  expect_equal(d$colour[d$x == 11L], "#ff0000")
  expect_equal(d$colour[d$x == 12L], "#ff0000")
  expect_equal(d$face[d$x == 11L], "bold")
  # minus strand reads right-to-left; local sequence indices do not change
  m <- oligo_letters("ACGT", 17L, 20L, FALSE, "p",
    bases = tibble::tibble(pos = 1L, colour = "#00ff00")
  )
  expect_equal(m$x[1L], 20L)
  expect_equal(m$colour[1L], "#00ff00")
})

test_that("spec_row carries the shared status/label highlight contract", {
  r <- spec_row("probe", 10L, 20L, kind = "probe", status = "broken", label = "P")
  expect_equal(r$status, "broken")
  expect_equal(r$label, "P")
  e <- spec_bind(list())
  expect_named(
    e,
    c("feature", "start", "end", "strand", "kind", "status", "label", "cut")
  )
})

test_that("check values are monospaced, <= 4 chars, formatted per criterion", {
  expect_equal(format_check_value("AS GC", 0.444), "44%")
  expect_equal(format_check_value("COM GC", 0.571), "57%")
  expect_equal(format_check_value("AS Tm", 63.526), "63.5")
  expect_equal(format_check_value("Tm", 60.24), "60.2")
  expect_equal(format_check_value("dimer", -3.26), "-3.3")
  expect_equal(format_check_value("homodimer", -1.63), "-1.6")
  expect_equal(format_check_value("hairpin", -2.294), "-2.3")
  expect_equal(format_check_value("hairpin", 0.544), "0.5")
  expect_equal(format_check_value("COM\u2265AS Tm", 0.409), "0.4")
  expect_equal(format_check_value("COM\u2265AS Tm", -3.47), "-3.5")
  expect_equal(format_check_value("discrim.", 0.932), "93%")
  expect_equal(format_check_value("run", 3), "3")
  expect_equal(format_check_value("amplicon", 67), "67")
  expect_equal(format_check_value("PCR", 1), "1")
  expect_equal(format_check_value("PCR", NA_real_), "-")
  # extreme counts compact to dK / dM
  expect_equal(format_check_value("amplicon", 1400), "1K")
  expect_equal(format_check_value("amplicon", 2.6e6), "3M")

  names <- c("AS GC", "AS Tm", "dimer", "homodimer", "hairpin", "run", "amplicon", "COM\u2265AS Tm", "discrim.", "PCR")
  vals <- c(0.44, 63.5, -3.3, -1.6, -2.29, 3, 67, 0.4, 0.93, 1)
  expect_true(all(nchar(format_check_value(names, vals)) <= 4L))
})

test_that("the tumbler draws NA for neutral rows and codes for categorical ones", {
  # prose in `detail` must not reach the figure: it overruns the narrow column
  long <- "not evaluated: no population variant table was supplied"
  ev <- tibble::tibble(
    level = c("site", "feature"), criterion = c("ALT freq", "amplicon length (bp)"),
    status = c("neutral", "pass"), detail = c(long, NA_character_),
    observed = c(NA_real_, 80), value = c(long, "80")
  )
  p <- tumbler_plot(ev)
  expect_equal(p$data$value, c("NA", "80"))
  expect_equal(ev$detail[[1L]], long)

  # categorical rows: the site class is one word, the Kwok class its first word
  fake <- list(
    population = NULL,
    evaluation = tibble::tibble(
      level = c("feature", "feature", "feature", "site"),
      criterion = c(rep("AS 3' mismatch base pair", 3L), "target site class"),
      observed = NA_real_,
      status = c("pass", "pass", "unknown", "pass"),
      detail = c(
        "severe terminal mismatch (Kwok 1990); discrimination is kinetics, not a binary",
        "moderate terminal mismatch (Kwok 1990); discrimination is kinetics, not a binary",
        "substitution pair not in Kwok 1990's table (no published class)",
        "biallelic"
      )
    )
  )
  pc <- plot_checks(fake)
  expect_equal(pc$data$value, c("sev", "mod", "NA", "bial"))
  expect_false(any(grepl("not a binary", pc$data$value, fixed = TRUE)))
  expect_true(all(nchar(pc$data$value) <= 4L))
})

test_that("a legacy unevaluated row is drawn neutral, not broken (ADR 0205)", {
  # before statuses existed the table had only `pass`, and `NA` meant unknown
  fake <- list(
    population = NULL,
    evaluation = tibble::tibble(
      level = c("site", "feature"),
      criterion = c("target site class", "AS GC"),
      observed = c(NA_real_, 0.5),
      limit = c(NA_real_, 0.5),
      pass = c(NA, TRUE),
      detail = c("biallelic", NA_character_)
    )
  )
  pc <- plot_checks(fake)
  expect_equal(as.character(pc$data$status), c("neutral", "ok"))
})

# A tiny real assay on a random genome (skips without OligoArrayAux).  The
# assembly is deterministic and costs seconds, so build each fixture once and let
# the tests share it.
make_plot_assay <- local({
  cache <- new.env(parent = emptyenv())
  function(seed = 4L, n = 500L, pos = 250L) {
    key <- paste(seed, n, pos, sep = ":")
    if (!is.null(cache[[key]])) {
      return(cache[[key]])
    }
    for (s in seed:(seed + 19L)) {
      withr::with_seed(s, {
        w <- paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
        genome <- Biostrings::DNAStringSet(c(Chr1 = w))
      })
      ref <- as.character(Biostrings::subseq(genome[["Chr1"]], pos, pos))
      snp <- tibble::tibble(chrom = "Chr1", pos = pos, ref = ref, alt = setdiff(c("A", "C", "G", "T"), ref)[1L])
      vs <- tibble::tibble(chrom = "Chr1", pos = pos, consequence = "missense_variant", pop_freq = 0.3)
      a <- try(suppressWarnings(assemble_kasp_assay(genome, snp, variants = vs, flank = 150L)), silent = TRUE)
      if (!inherits(a, "try-error") && !inherits(a, "marker_doomed")) {
        # This test asserts exact genome hits at the target, so a design whose
        # AS carries a stabilising mismatch (the R2-T.9 retry) is not a fixture:
        # that primer deliberately differs from the template.
        h <- primer_hits(assay_primers(a), genome)
        at <- h$chrom == snp$chrom & abs(h$pos - snp$pos) < 150L
        if (!all(c("AS_ref", "COM") %in% h$primer[at])) next
        cache[[key]] <- list(assay = a, snp = snp, variants = vs, genome = genome)
        return(cache[[key]])
      }
    }
    testthat::skip("no random genome assembled into an assay")
  }
})

test_that("the assay plots render and carry the two-level vocabulary", {
  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()

  feats <- primer_features(m$assay)
  expect_setequal(feats$role, c("AS-ref", "AS-alt", "COM"))
  expect_true(all(feats$status %in% c("ok", "broken")))
  expect_true(all(feats$clamp %in% c("ok", "broken")))

  # styled letters: clamp bases are bold, motif bases are red, rest neutral
  let <- primer_letters(m$assay)
  expect_setequal(unique(let$face), c("plain", "bold"))
  expect_true("black" %in% let$colour)
  # the 3' GC-clamp is the LAST letters of the string, on either strand
  for (r in unique(let$role)) {
    sub <- let[let$role == r, ]
    expect_true(all(utils::head(sub$face, -5L) == "plain"), info = r)
    expect_true(all(utils::tail(sub$face, 5L) == "bold"), info = r)
  }

  expect_s3_class(plot_checks(m$assay), "ggplot")
  expect_s3_class(plot_primers(m$assay, m$variants, m$snp), "patchwork")
  p_plot <- plot_primers(m$assay, m$variants, m$snp, genome = m$genome)
  expect_s3_class(p_plot, "patchwork")
  scopes <- attr(p_plot, "tidymarkers_x_scopes")
  expect_identical(scopes$local$scope, "local_genomic")
  expect_identical(length(scopes$local$x_range), 2L)
  if (!is.null(scopes$context)) {
    expect_identical(scopes$context$scope, "context_categorical")
  }
  if (!is.null(scopes$haplotype)) {
    expect_identical(scopes$haplotype$scope, "context_categorical")
  }

  # an optional pop_freq weights the footprint load and sizes the markers
  expect_true("w_var" %in% names(m$assay$assay))
  # the ideogram inputs and the selection outcome are carried on the object, so
  # plotting only reads it (no genome rescan, no re-running the selection)
  expect_true(!is.null(m$assay$ideogram))
  expect_true(all(c("relaxed", "violated") %in% names(m$assay$selection)))
})

# the genome-wide ideogram (exact primer hits + in-silico PCR products)
test_that("assay_ideogram marks primer hits and in-silico products", {
  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()
  # the inputs are computed once and stored on the assay, so plotting needs no genome
  expect_s3_class(assay_ideogram(m$assay, m$snp), "ggplot")
  expect_s3_class(assay_ideogram(m$assay, m$snp, m$genome), "ggplot")
  # without stored data and without a genome there is nothing to draw
  bare <- m$assay
  bare$ideogram <- NULL
  expect_null(assay_ideogram(bare, m$snp, NULL))

  hits <- primer_hits(assay_primers(m$assay), m$genome)
  expect_setequal(names(hits), c("primer", "chrom", "pos"))
  expect_true(all(hits$primer %in% c("AS_ref", "AS_alt", "COM")))
  # on the reference the REF/common primers land at the target locus; the ALT
  # primer carries the alternate base, so it has no exact hit there (by design)
  at_target <- hits$chrom == m$snp$chrom & abs(hits$pos - m$snp$pos) < 150L
  expect_true(all(c("AS_ref", "COM") %in% hits$primer[at_target]))

  # the shared pairing helper is the one assay_amplicons() summarises
  pairs <- as_pcr_pairs(m$assay)
  expect_setequal(names(pairs), c("AS_ref", "AS_alt"))
  expect_true(all(vapply(pairs, function(p) all(c("F", "R") %in% names(p)), logical(1))))
})

test_that("the feature row draws annotation, or notes its absence", {
  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()
  # no annotation: the row says "no feature annotation", still a patchwork
  expect_s3_class(plot_primers(m$assay, m$variants, m$snp), "patchwork")
  feat <- tibble::tibble(start = m$snp$pos - 40L, end = m$snp$pos + 40L, strand = "+", name = "GENE")
  expect_s3_class(plot_primers(m$assay, m$variants, m$snp, features = feat), "patchwork")
  # a gene record (start/end/strand/symbol) works the same way
  gene <- list(symbol = "FRI", start = m$snp$pos - 30L, end = m$snp$pos + 30L, strand = "-")
  expect_s3_class(plot_primers(m$assay, m$variants, m$snp, features = gene), "patchwork")
  # a fractional or negative bound is not rounded into a neighbour (ADR 0078)
  bad <- tibble::tibble(
    start = c(m$snp$pos - 40L, m$snp$pos - 10.5),
    end = m$snp$pos + 40L,
    name = c("GENE", "GENE2")
  )
  expect_error(
    plot_primers(m$assay, m$variants, m$snp, features = bad),
    "positive whole"
  )
  bad <- tibble::tibble(start = -5L, end = m$snp$pos + 40L, name = "GENE")
  expect_error(
    plot_primers(m$assay, m$variants, m$snp, features = bad),
    "positive whole"
  )
})

test_that("the variant landscape draws a bare target without an `id` column", {
  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()
  # a bare (chrom, pos, ref, alt) target carries no `id` - the label must come
  # from the variant itself, not a column the caller never supplies
  gene <- list(symbol = "GENE", chrom = "Chr1", start = 1L, end = 500L, strand = "+")
  p <- plot_variant_landscape(gene, m$variants, m$snp, m$assay)
  expect_s3_class(p, "ggplot")
  expect_s3_class(p$facet, "FacetZoom") # the zoom is facet_zoom(), not a manual inset
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("a doomed target is a classed object and still plots its context", {
  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()
  # force the hard footprint gate to fail for every placement
  variants <- tibble::tibble(
    chrom = "Chr1", pos = c(m$snp$pos, m$snp$pos - 6L, m$snp$pos + 6L),
    ref = c(m$snp$ref, "A", "A"), alt = c(m$snp$alt, "C", "T")
  )
  d <- suppressWarnings(assemble_kasp_assay(
    m$genome, m$snp,
    variants = variants, flank = 150L, max_footprint_variants = 0L
  ))
  expect_s3_class(d, "marker_doomed")
  expect_true(nzchar(d$reason))
  expect_output(print(d), "marker_doomed")
  # plot_primers() dispatches to the context plot (a plain ggplot, not patchwork)
  p <- plot_primers(d, variants, m$snp)
  expect_s3_class(p, "ggplot")
})

test_that("plot_oligo_structure renders the primers' hairpin/SSR structure", {
  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()
  p <- plot_oligo_structure(m$assay)
  expect_s3_class(p, "ggplot")
  # one facet per oligo (its strip labels the hairpin/SSR counts)
  expect_equal(nlevels(p$data$panel), 3L)
  # it must actually build (a 0-column layer would fail only at build time)
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("plot_self_complementarity marks every Watson-Crick pairing", {
  s <- "GAAGGTGACCAAGTTCATGCT"
  p <- plot_self_complementarity(s)
  expect_s3_class(p, "ggplot")
  b <- strsplit(s, "")[[1L]]
  expect_equal(nrow(p$data), sum(outer(b, chartr("ACGT", "TGCA", b), "==")))
})

test_that("a lower-case oligo pairs and clamps like its upper-case twin", {
  s <- "GAAGGTGACCAAGTTCATGCT"
  up <- plot_self_complementarity(s)
  lo <- plot_self_complementarity(tolower(s))
  # chartr() leaves a lower-case base unchanged, so before ADR 0160 an `a`
  # paired with `a` instead of with `t` and the dot-plot drew another map
  expect_equal(lo$data, up$data)
  # a character that names no base is a gap, never a self-complementary base
  x <- plot_self_complementarity("ACGTXACGT")$data
  expect_false(any(x$x == 5L | x$y == 5L))
})

test_that("a lower-case primer keeps its SSR marks and 3' clamp", {
  up <- oligo_letters("ACGTACACACGTACGT", 1L, 16L, TRUE, "p")
  lo <- oligo_letters("acgtacacacgtacgt", 1L, 16L, TRUE, "p")
  expect_equal(lo$colour, up$colour)
  expect_true(any(up$colour == "#d7191c"))

  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()
  lower <- m$assay
  lower$assay$as_ref <- tolower(lower$assay$as_ref)
  lower$assay$as_alt <- tolower(lower$assay$as_alt)
  lower$assay$com <- tolower(lower$assay$com)
  a <- primer_features(m$assay)
  b <- primer_features(lower)
  expect_equal(b$clamp, a$clamp)
  expect_equal(b$status, a$status)
})

test_that("a lower-case assay keeps its check rows, ideogram and 3' nose", {
  skip_if_no_oligoarrayaux()
  m <- make_plot_assay()
  lower <- m$assay
  lower$assay$as_ref <- tolower(lower$assay$as_ref)
  lower$assay$as_alt <- tolower(lower$assay$as_alt)
  lower$assay$com <- tolower(lower$assay$com)

  # `marker_primer_checks()` selected the DNA set with `^[ACGT]+$`, so every
  # primer of a lower-case assay fell out and the tumbler had no row at all
  up_checks <- marker_primer_checks(m$assay, "kasp")
  expect_gt(nrow(up_checks), 0L)
  expect_equal(marker_primer_checks(lower, "kasp"), up_checks)

  # the same filter in `marker_ideogram()` answered NULL: no off-site panel
  expect_s3_class(marker_ideogram(m$assay, m$genome), "ggplot")
  expect_s3_class(marker_ideogram(lower, m$genome), "ggplot")
  expect_equal(marker_ideogram(lower, m$genome), marker_ideogram(m$assay, m$genome))

  # and in `primer_nose_spec()`: no Tm was read, so the nose row was dropped
  up_nose <- primer_nose_spec(marker_map_spec(m$assay, "kasp"), "kasp")
  expect_false(is.null(up_nose))
  expect_equal(primer_nose_spec(marker_map_spec(lower, "kasp"), "kasp"), up_nose)
})

test_that("KASP primer map figure stays byte-identical", {
  skip_if_no_oligoarrayaux()
  skip_if_not(
    identical(Sys.info()[["sysname"]], "Linux") && !nzchar(Sys.getenv("CI")),
    "the byte-identical PNG is pinned to the local Linux rasteriser and fonts"
  )
  m <- make_plot_assay()
  p <- plot_primers(m$assay, m$variants, m$snp, genome = m$genome)
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f), add = TRUE)
  ggplot2::ggsave(f, p, width = 10, height = 6, dpi = 110, bg = "white", device = "png")
  expect_identical(tools::md5sum(f)[[1]], "84705d82d977b85ef5ca09584e38c3e0")
})

test_that("multi-row ideograms adapt row height/label size/spacing for numeric and wheat chromosomes", {
  mk <- function(chroms) {
    bars <- tibble::tibble(chrom = chroms, length = rep(4e7, length(chroms)))
    hits <- tibble::tibble(
      primer = character(), chrom = character(), pos = integer(),
      signal = character()
    )
    prods <- tibble::tibble(start = integer(), end = integer(), signal = character())
    snp <- tibble::tibble(chrom = chroms[[1L]], pos = 1000L, ref = "A", alt = "G")
    assay <- list(ideogram = list(bars = bars, hits = hits, products = prods), snp = snp)
    assay_ideogram(assay, snp)
  }
  for (chroms in list(
    as.character(1:20),
    c(paste0("chr", rep(1:7, each = 3), c("A", "B", "D")), "chrUn")
  )) {
    p <- mk(chroms)
    rows <- attr(p, "tidymarkers_ideogram_rows")
    layout <- attr(p, "tidymarkers_ideogram_layout")
    expect_equal(rows, length(chroms))
    expect_false(layout$single_row)
    lab <- attr(p, "tidymarkers_ideogram_label_size_pt")
    margin <- attr(p, "tidymarkers_ideogram_strip_margin_pt")
    min_h <- attr(p, "tidymarkers_ideogram_min_row_height_pt")
    expect_lte(lab, 5.5)
    expect_gte(min_h, lab + 2 * margin)
    expect_gt(min_h, lab)
    expect_gte(ideogram_panel_height(p) / rows * 72, min_h)
    expect_true(is.finite(attr(p, "tidymarkers_ideogram_row_step_pt")))
    expect_identical(attr(p, "tidymarkers_ideogram_height"), layout$panel_height)
  }
})
