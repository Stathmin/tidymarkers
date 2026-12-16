# The generic plot bricks are shared by every chemistry: the map carries the
# amplicon letters and the scheme's own oligo/motif letters, the check column
# uses the one short-label map, and the genome ideogram sits under every
# off-target-capable scheme.

scheme_plot_fixture <- function(scheme) {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 300L)))
  amp_seq <- as.character(genome[["Chr1"]])
  snp <- tibble::tibble(chrom = "Chr1", pos = 500L, ref = "A", alt = "G")
  amp <- tibble::tibble(start = 450L, end = 550L, product = 101L)
  fwd <- substr(amp_seq, 450L, 469L)
  rev <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(substr(amp_seq, 531L, 550L))
  ))
  base <- list(
    scheme = scheme, snp = snp, amplicon = amp,
    primers = list(
      forward = fwd, reverse = rev, start = 450L, end = 550L, product = 101L
    ),
    ideogram = list(
      bars = tibble::tibble(chrom = "Chr1", length = 1200),
      hits = tibble::tibble(
        primer = character(), chrom = character(), pos = integer(),
        signal = character()
      ),
      products = tibble::tibble(
        start = integer(), end = integer(), signal = character(),
        chrom = character()
      )
    ),
    selection = list(relaxed = character(), violated = character())
  )
  m <- base
  if (scheme %in% c("primer", "kasp", "asq")) {
    m$assay <- tibble::tibble(
      as_ref = paste0(substr(amp_seq, 450L, 468L), "A"),
      as_alt = paste0(substr(amp_seq, 450L, 468L), "G"),
      com = rev, strand = "+",
      as_start = 450L, as_end = 469L,
      as_alt_start = 450L, as_alt_end = 469L,
      com_start = 531L, com_end = 550L,
      amplicon = 101L
    )
    m$primers <- NULL
    m$amplicon <- NULL
  }
  if (identical(scheme, "caps")) {
    m$enzyme <- "EcoRI"
    m$site <- tibble::tibble(
      start = 480L, end = 485L, motif = "GAATTC", cut = 1L, enzyme = "EcoRI",
      dcaps = FALSE
    )
    m$dcaps <- FALSE
  }
  if (identical(scheme, "arms")) {
    m$outer <- list(
      forward = fwd, reverse = rev, start = 450L, end = 550L, product = 101L
    )
    m$inner <- list(
      ref = list(
        primer = substr(amp_seq, 470L, 489L),
        start = 470L, end = 489L, strand = "+"
      ),
      alt = list(
        primer = as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(amp_seq, 510L, 529L))
        )),
        start = 510L, end = 529L, strand = "-"
      )
    )
    m$primers <- list(forward = fwd, reverse = rev, start = 450L, end = 550L)
    m$bands <- tibble::tibble(
      band = c("control", "REF", "ALT"), size = c(101L, 61L, 71L)
    )
  }
  if (identical(scheme, "castpcr")) {
    m$primers <- list(
      forward = fwd, reverse = rev,
      as_primer = paste0(substr(amp_seq, 450L, 468L), "G"),
      as_role = "forward", start = 450L, end = 550L
    )
    m$blocker <- list(sequence = substr(amp_seq, 470L, 489L), allele = "WT")
    m$probe <- list(
      sequence = substr(amp_seq, 495L, 514L),
      start = 495L, end = 514L
    )
  }
  if (identical(scheme, "crispr")) {
    m$cas <- "cas12a"
    m$strand <- "+"
    m$guide <- substr(amp_seq, 490L, 509L)
    m$guide_start <- 490L
    m$guide_end <- 509L
    m$pam <- substr(amp_seq, 486L, 489L)
    m$pfs <- NA_character_
    m$pfs_side <- NA_character_
    m$amplicon <- list(
      start = 450L, end = 550L, product = 101L,
      forward = fwd, reverse = rev
    )
    m$primers <- NULL
  }
  if (scheme %in% c("dpcr", "taqman")) {
    pr <- tibble::tibble(
      allele = c("REF", "ALT"),
      probe = c(substr(amp_seq, 490L, 509L), substr(amp_seq, 490L, 509L)),
      start = 490L, end = 509L, variant_pos = 11L
    )
    m$probes <- pr
  }
  if (identical(scheme, "snapshot")) {
    m$amplification <- list(
      forward = fwd, reverse = rev, start = 450L, end = 550L, product = 101L
    )
    m$extension <- list(
      primer = substr(amp_seq, 480L, 499L), strand = "+",
      start = 480L, end = 499L
    )
    m$primers <- NULL
  }
  if (identical(scheme, "sanger")) {
    m$seq_primers <- list(
      forward = substr(amp_seq, 460L, 479L),
      reverse = as.character(Biostrings::reverseComplement(
        Biostrings::DNAString(substr(amp_seq, 521L, 540L))
      )),
      nested = TRUE,
      forward_start = 460L, forward_end = 479L,
      reverse_start = 521L, reverse_end = 540L
    )
  }
  if (identical(scheme, "ssr")) {
    m[["repeat"]] <- tibble::tibble(
      start = 490L, end = 509L, unit = 2L, copies = 5L,
      motif = "ACACACACAC", unit_seq = "AC"
    )
  }
  if (identical(scheme, "indel_size")) {
    m$gap <- 10L
    m$amplicon <- tibble::tibble(
      start = 450L, end = 550L, product = 101L, ref_size = 101L, alt_size = 111L
    )
  }
  if (identical(scheme, "lamp")) {
    m$primers <- list(
      F3 = fwd, B3 = rev,
      FIP = paste0(
        as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(amp_seq, 450L, 469L))
        )),
        substr(amp_seq, 480L, 499L)
      ),
      BIP = paste0(
        as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(amp_seq, 531L, 550L))
        )),
        as.character(Biostrings::reverseComplement(
          Biostrings::DNAString(substr(amp_seq, 500L, 519L))
        ))
      )
    )
    m$loop <- tibble::tibble(start = 500L, end = 530L)
    m$lamp_arms <- list(
      FIP = list(arm5 = c(450L, 469L), arm3 = c(480L, 499L)),
      BIP = list(arm5 = c(531L, 550L), arm3 = c(500L, 519L))
    )
    m$loop_primers <- tibble::tibble(
      primer = c("LF", "LB"),
      start = c(451L, 531L), end = c(470L, 550L),
      strand = c("+", "-"),
      sequence = c(substr(amp_seq, 451L, 470L), rev)
    )
  }
  if (identical(scheme, "rpa")) {
    m$probe <- list(
      sequence = substr(amp_seq, 490L, 509L),
      start = 490L, end = 509L
    )
  }
  if (identical(scheme, "hrm")) {
    m$primers <- list(
      forward = fwd, reverse = rev, start = 450L, end = 550L, product = 101L
    )
  }
  if (identical(scheme, "duplex")) {
    assay_one <- function(start, end) {
      a <- list(
        scheme = "kasp", snp = snp,
        amplicon = tibble::tibble(start = start, end = end),
        assay = tibble::tibble(
          as_ref = substr(amp_seq, start, start + 19L),
          as_alt = substr(amp_seq, start, start + 19L),
          com = as.character(Biostrings::reverseComplement(
            Biostrings::DNAString(substr(amp_seq, end - 19L, end))
          )),
          strand = "+", start = start, end = end,
          as_start = start, as_end = start + 19L,
          as_alt_start = start, as_alt_end = start + 19L,
          com_start = end - 19L, com_end = end,
          amplicon = end - start + 1L
        )
      )
      structure(a, class = c("marker_assay", "marker"))
    }
    m$assays <- list(assay_one(450L, 550L), assay_one(460L, 560L))
    m$compatibility <- tibble::tibble(kind = "cross", pass = TRUE)
    m$amplicon <- NULL
    m$primers <- NULL
    m$evaluation <- tibble::tibble(
      stage = "assay", criterion = "amplicon length (bp)", observed = 101,
      limit = "50-150", pass = TRUE, level = "alignment", status = "pass",
      detail = NA_character_
    )
  } else if (scheme %in% c("primer", "kasp", "asq")) {
    m$evaluation <- tibble::tibble(
      stage = "assay", criterion = "amplicon length (bp)", observed = 101,
      limit = "50-150", pass = TRUE, level = "alignment", status = "pass",
      detail = NA_character_
    )
    m$thermo <- tibble::tibble(
      name = c("AS_ref", "AS_alt", "COM"), tm = c(60, 60, 60)
    )
  }
  cls <- if (scheme %in% c("primer", "kasp", "asq")) {
    c("marker_assay", "marker")
  } else {
    c(paste0("marker_", scheme), "marker")
  }
  structure(m, class = cls)
}

map_letter_rows <- function(p) {
  b <- ggplot2::ggplot_build(p)
  rows <- lapply(b$data, function(d) {
    if (!all(c("label", "x", "y") %in% names(d))) {
      return(NULL)
    }
    d <- d[nchar(as.character(d$label)) == 1L, , drop = FALSE]
    if (!nrow(d)) {
      return(NULL)
    }
    d$colour <- if ("colour" %in% names(d)) as.character(d$colour) else NA_character_
    tibble::tibble(
      label = as.character(d$label), x = as.numeric(d$x),
      y = as.numeric(d$y), colour = d$colour
    )
  }) |> purrr::list_rbind()
  rows
}

test_that("every scheme has an ideogram, short labels and sequence letters", {
  schemes <- marker_schemes()$scheme
  for (sc in schemes) {
    m <- scheme_plot_fixture(sc)
    genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 300L)))
    io <- marker_ideogram(m, genome)
    expect_s3_class(io, "ggplot")
    expect_true(isTRUE(attr(io, "tidymarkers_ideogram")), info = sc)

    map_marker <- if (sc == "duplex") m$assays[[1L]] else m
    map_scheme <- if (sc == "duplex") "kasp" else sc
    map <- plot_marker_map(map_marker, map_scheme, genome = genome)
    expect_true(inherits(map, c("ggplot", "patchwork")), info = sc)
    letters <- map_letter_rows(map)
    expect_true(nrow(letters) > 0L, info = sc)
    # the amplicon row carries the genome letters (or the assay span in duplex)
    amp_start <- if (sc == "duplex") 450L else 450L
    amp_end <- if (sc == "duplex") 550L else 550L
    expected <- substr(strrep("ACGT", 300L), amp_start, amp_end)
    seqs <- letters |>
      dplyr::group_by(.data$y) |>
      dplyr::arrange(.data$x, .groups = "drop") |>
      dplyr::summarise(seq = paste(.data$label, collapse = ""), .groups = "drop")
    expect_true(any(seqs$seq == expected), info = sc)

    feature_seq <- switch(sc,
      caps = "GAATTC",
      taqman = substr(strrep("ACGT", 300L), 490L, 509L),
      dpcr = substr(strrep("ACGT", 300L), 490L, 509L),
      castpcr = substr(strrep("ACGT", 300L), 495L, 514L),
      crispr = substr(strrep("ACGT", 300L), 490L, 509L),
      rpa = substr(strrep("ACGT", 300L), 490L, 509L),
      ssr = "ACACACACAC",
      NULL
    )
    if (!is.null(feature_seq)) {
      expect_true(any(seqs$seq == feature_seq | grepl(feature_seq, seqs$seq, fixed = TRUE)), info = sc)
    }
    if (sc %in% c("caps", "taqman", "dpcr", "castpcr", "crispr", "rpa")) {
      expect_true(any(grepl("#d7301f", letters$colour, ignore.case = TRUE)), info = sc)
    }

    checks <- marker_primer_checks(m, sc)
    expect_true(nrow(checks) > 0L, info = sc)
    allowed <- unique(c(names(CHECK_SHORT_MAP), unname(CHECK_SHORT_MAP)))
    expect_true(all(checks$name %in% allowed), info = sc)
    expect_true(all(nchar(checks$name) <= 16L), info = sc)
    is_long <- checks$name %in% marker_criteria()$label &
      !checks$name %in% unname(CHECK_SHORT_MAP)
    expect_false(any(is_long), info = sc)

    p <- if (sc %in% c("primer", "kasp", "asq")) {
      marker_composite(map, m, sc)
    } else {
      plot(m)
    }
    expect_true(figure_has_ideogram(p), info = sc)
  }
})

test_that("every scheme's primer checks draw only short tumbler labels", {
  for (sc in marker_schemes()$scheme) {
    m <- scheme_plot_fixture(sc)
    chk <- marker_primer_checks(m, sc)
    if (!nrow(chk)) next
    is_long <- chk$name %in% marker_criteria()$label &
      !chk$name %in% unname(CHECK_SHORT_MAP)
    expect_false(any(is_long), info = sc)
    bad <- setdiff(unique(chk$name), unique(c(names(CHECK_SHORT_MAP), unname(CHECK_SHORT_MAP))))
    short_names <- unique(c(names(CHECK_SHORT_MAP), unname(CHECK_SHORT_MAP)))
    expect_true(all(chk$name %in% short_names), info = paste(sc, paste(bad, collapse = ",")))
  }
})


test_that("LAMP map features loop primers and the loop feature only when carried", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 300L)))
  m <- scheme_plot_fixture("lamp")
  spec <- marker_map_spec(m, "lamp")
  expect_true(all(c("loop", "LF", "LB") %in% spec$feature))
  expect_identical(spec$seq[spec$feature == "LF"], m$loop_primers$sequence[1L])
  expect_identical(spec$seq[spec$feature == "LB"], m$loop_primers$sequence[2L])
  p <- plot_marker_map(m, "lamp", genome = genome)
  expect_true(nrow(map_letter_rows(p)) > 0L)
  m$loop_primers <- NULL
  spec0 <- marker_map_spec(m, "lamp")
  expect_false(any(c("LF", "LB") %in% spec0$feature))
  expect_true("loop" %in% spec0$feature)
})

test_that("one shared row order puts oligo rows above the amplicon and site blocks below", {
  for (sc in setdiff(marker_schemes()$scheme, "duplex")) {
    m <- scheme_plot_fixture(sc)
    spec <- marker_map_spec(m, sc)
    if (!nrow(spec) || !"amplicon" %in% spec$feature) next
    lv <- rev(unique(spec$feature))
    y <- as.integer(factor(spec$feature, levels = lv))
    names(y) <- spec$feature
    oligo <- spec$feature[spec$kind %in% c("primer", "seq", "probe", "guide", "blocker")]
    if (length(oligo)) expect_true(all(y[oligo] > y[["amplicon"]]), info = sc)
    below <- spec$feature[spec$kind %in% c("site", "tract")]
    if (length(below)) expect_true(all(y[["amplicon"]] > y[below]), info = sc)
  }
})

test_that("the primer scheme map is a two-primer pair, not a KASP triple", {
  m <- scheme_plot_fixture("primer")
  spec <- marker_map_spec(m, "primer")
  expect_setequal(spec$feature, c("forward", "reverse", "amplicon"))
  expect_false(any(c("AS-ref", "AS-alt", "COM") %in% spec$feature))
  p <- marker_primers(m)
  expect_identical(unname(p[["forward"]]), as.character(m$assay$as_ref[[1L]]))
  expect_identical(unname(p[["reverse"]]), as.character(m$assay$com[[1L]]))
  expect_identical(spec$seq[spec$feature == "forward"], unname(p[["forward"]]))
  expect_identical(spec$seq[spec$feature == "reverse"], unname(p[["reverse"]]))
})

test_that("wide maps wrap sequence letters into stacked readable lanes", {
  amp <- strrep("ACGT", 150L)
  spec <- tibble::tibble(
    feature = c("forward", "amplicon", "enzyme site"),
    kind = c("primer", "amplicon", "site"),
    seq = c("ACGTACGTACGTACGTACGT", amp, "GAATTC"),
    y = c(3L, 2L, 1L)
  )
  lanes <- tidymarkers:::map_sequence_lanes(spec)
  expect_s3_class(lanes, "ggplot")
  expect_gt(attr(lanes, "n_lines"), 3L)
  txt <- lanes$data$text
  expect_true(any(grepl("^amplicon 1-60 \\(600 bp\\): ", txt)))
  expect_true(any(grepl("^enzyme site \\(6 bp\\): GAATTC$", txt)))
  amp_chunks <- txt[grepl("^amplicon ", txt)]
  expect_identical(paste(sub("^[^:]+: ", "", amp_chunks), collapse = ""), amp)
  expect_gte(lanes$layers[[1]]$aes_params$size %||% 2.4, 2.4)
})

test_that("wide vignette figures stay within display width with readable text", {
  root <- normalizePath(testthat::test_path("..", ".."))
  for (fig in c("sanger", "arms", "ssr", "snapshot", "lamp", "crispr", "rpa", "indel_size")) {
    path <- file.path(root, "vignettes", "figures", paste0(fig, ".svg"))
    skip_if_not(file.exists(path), paste("missing rendered figure", fig))
    txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
    hdr <- regmatches(txt, regexpr("<svg[^>]*>", txt))
    w <- as.numeric(sub(".*width='([0-9.]+)pt'.*", "\\1", hdr))
    sizes <- as.numeric(sub(
      ".*font-size: ([0-9.]+)px.*", "\\1",
      regmatches(txt, gregexpr("font-size: [0-9.]+px", txt))[[1L]]
    ))
    expect_true(w <= 1000, info = fig)
    expect_true(min(sizes) * 900 / w >= 5, info = fig)
    expect_true(grepl("Sequence lanes", txt, fixed = TRUE), info = fig)
  }
})

test_that("non-KASP markers draw trap, haplotype and real feature panels generically", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 300L)))
  m <- scheme_plot_fixture("caps")
  m$traps <- tibble::tibble(
    homolog_id = c("H1", "H2"), chrom = "Chr1",
    start = c(100L, 200L), end = c(300L, 400L),
    sequence = c(
      as.character(Biostrings::subseq(genome[["Chr1"]], 100L, 300L)),
      as.character(Biostrings::subseq(genome[["Chr1"]], 200L, 400L))
    )
  )
  m$trap_hits <- tibble::tibble(
    primer = c("forward", "reverse"), homolog_id = c("H1", "H1"),
    chrom = "Chr1", start = c(120L, 130L), end = c(140L, 150L),
    strand = c("+", "-"), mismatches = c(0L, 1L),
    class = c("exact", "mismatch"), cause = NA_character_, bind = c(TRUE, FALSE)
  )
  p_trap <- tidymarkers:::trap_layers(m, m$snp, c(450L, 550L), genome)
  expect_s3_class(p_trap, "ggplot")
  expect_true(any(grepl("HIT", p_trap$data$label)))
  expect_true(any(grepl("Chr1", p_trap$data$label)))
  expect_true(any(grepl("Homolog traps", p_trap$labels$title)))
  expect_setequal(p_trap$data$col[p_trap$data$product], MARKER_STATUS[["broken"]])
  expect_s3_class(plot_marker_map(m, "caps", genome = genome), "patchwork")

  m0 <- scheme_plot_fixture("caps")
  expect_s3_class(plot_marker_map(m0, "caps", genome = genome), "ggplot")
  hap <- tibble::tibble(
    haplotype = c("H1", "H2", "H3", "H4"),
    freq = NA_real_, chrom = "Chr1",
    pos = c(500L, 510L, 500L, 520L),
    ref = c("A", "C", "A", "G"),
    alt = c("G", "T", "A", "C")
  )
  m_hap <- marker_attach_haplotypes(m0, hap, m0$snp)
  p_hap <- tidymarkers:::haplotype_layers(m_hap, m_hap$snp, c(450L, 550L))
  expect_s3_class(p_hap, "ggplot")
  ylab <- ggplot2::ggplot_build(p_hap)$layout$panel_params[[1L]]$y$get_labels()
  expect_true(all(grepl("^H[0-9] [ACGT]$", ylab)))
  expect_s3_class(plot_marker_map(m_hap, "caps", genome = genome), "patchwork")

  feat <- tibble::tibble(
    chrom = "Chr1", start = 470L, end = 530L, strand = "+", name = "FLC exon 1",
    type = "exon"
  )
  p_feat <- plot_marker_map(m0, "caps", genome = genome, features = feat)
  expect_s3_class(p_feat, "ggplot")
  has_name <- any(vapply(p_feat$layers, function(l) {
    "name" %in% names(l$data) && any(l$data$name == "FLC exon 1", na.rm = TRUE)
  }, logical(1)))
  expect_true(has_name)
})

test_that("alt2 haplotypes keep their real allele and AS_alt label", {
  snp <- tibble::tibble(chrom = "Chr1", pos = 500L, ref = "A", alt = "G", alt2 = "T")
  h <- tidymarkers:::normalise_haplotypes(tibble::tibble(
    haplotype = c("H_REF", "H_ALT", "H_ALT2"),
    freq = NA_real_, chrom = "Chr1", pos = 500L, ref = "A",
    alt = c("A", "G", "T")
  ))
  hv <- tidymarkers:::haplotype_variants(h, snp)
  expect_setequal(hv$alt, c("H_ALT", "H_ALT2"))
  hits <- tidymarkers:::haplotype_hits(h, snp, 450L, 470L, alt_hap = hv$alt)
  expect_equal(
    hits$target_allele[match(c("H_REF", "H_ALT", "H_ALT2"), hits$haplotype)],
    c("A", "G", "T")
  )
  expect_identical(hits$primer[hits$haplotype == "H_ALT2"], "AS_alt")
})

test_that("generic ideogram draws in-silico PCR products with a PCR colour", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 300L)))
  m <- scheme_plot_fixture("caps")
  io <- marker_ideogram(m, genome)
  expect_s3_class(io, "ggplot")
  has_pcr <- any(vapply(io$layers, function(l) {
    is.data.frame(l$data) && "signal" %in% names(l$data) &&
      any(l$data$signal == "PCR", na.rm = TRUE)
  }, logical(1)))
  expect_true(has_pcr)
  built <- ggplot2::ggplot_build(io)$data
  pcr_cols <- unlist(lapply(built, function(d) {
    if (is.data.frame(d) && "shape" %in% names(d) && "colour" %in% names(d)) {
      as.character(d$colour[d$shape == 18])
    } else {
      NULL
    }
  }))
  expect_true(any(tolower(pcr_cols) == "#1b9e77"))
})

test_that("haplotype panel states constructed phasing and freq = NA", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 300L)))
  m <- scheme_plot_fixture("caps")
  hap <- tibble::tibble(
    haplotype = c("H1", "H2", "H3", "H4"),
    freq = NA_real_, chrom = "Chr1",
    pos = c(500L, 510L, 500L, 520L),
    ref = c("A", "C", "A", "G"), alt = c("G", "T", "A", "C")
  )
  m_hap <- marker_attach_haplotypes(m, hap, m$snp)
  p_hap <- tidymarkers:::haplotype_layers(m_hap, m_hap$snp, c(450L, 550L))
  expect_match(p_hap$labels$title, "constructed phasing", fixed = TRUE)
  expect_match(p_hap$labels$title, "freq = NA", fixed = TRUE)
  expect_false(grepl("AS primer", p_hap$labels$title, fixed = TRUE))
})
