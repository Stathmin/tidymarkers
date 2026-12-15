test_that("design_system designs one marker per allele and reports the arms", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_s3_class(sys, "marker_system")
  expect_true(all(c("system", "markers", "ref_arm", "com", "allele_matrix", "compatibility") %in% names(sys)))
  expect_equal(nrow(sys$system), 2L)
  expect_type(sys$allele_matrix, "list")
  expect_true(is.list(sys$allele_matrix[["kasp"]]))
  expect_true(all(vapply(sys$allele_matrix[["kasp"]], is.matrix, logical(1))))
  expect_true(any(grepl("com", c(sys$compatibility$a, sys$compatibility$b))))
})

test_that("a system reports one row per allele and requested chemistry", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_equal(nrow(sys$system), nrow(alleles) * 2L)
  expect_setequal(unique(sys$system$scheme), c("kasp", "caps"))
  expect_false(anyNA(sys$system$scheme))
  expect_true("cause" %in% names(sys$system))
  expect_true(all(is.na(sys$system$cause[sys$system$ok])))
  expect_true(all(nzchar(sys$system$cause[!sys$system$ok])))
  # every usable row has a product on its own allele; the matrix is the witness
  for (sc in names(sys$allele_matrix)) {
    mm <- sys$allele_matrix[[sc]]
    rows <- sys$system[sys$system$scheme == sc & sys$system$ok, , drop = FALSE]
    for (i in seq_len(nrow(rows))) {
      if (rows$role[[i]] != "alt") next
      block <- mm[[rows$allele[[i]]]]
      col <- if ("ALT" %in% colnames(block)) "ALT" else "PRODUCT"
      expect_false(is.na(block[rows$allele[[i]], col]))
    }
  }
})

test_that("the allele matrix is one matrix per chemistry with that chemistry's arms", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_type(sys$allele_matrix, "list")
  expect_setequal(names(sys$allele_matrix), c("kasp", "caps"))
  expect_true(all(vapply(sys$allele_matrix, is.list, logical(1))))
  kb <- sys$allele_matrix$kasp[[1L]]
  cb <- sys$allele_matrix$caps[[1L]]
  expect_equal(nrow(kb), nrow(alleles))
  expect_equal(nrow(cb), nrow(alleles))
  expect_true(all(c("REF", "ALT") %in% colnames(kb)))
  expect_false(all(is.na(kb[, "REF"])))
  expect_true("PRODUCT" %in% colnames(cb))
  expect_true(all(sys$system$ok))
  expect_false("caps" %in% sys$avoid_unread)
  expect_equal(
    sys$ref_arm[["kasp"]],
    sys$arms$primer[sys$arms$scheme == "kasp" & sys$arms$role == "ref"][[1L]]
  )
  expect_equal(
    sys$com[["kasp"]],
    sys$arms$primer[sys$arms$scheme == "kasp" & sys$arms$role == "com"][[1L]]
  )
  expect_true(is.na(sys$ref_arm[["caps"]]))
  expect_true(is.na(sys$com[["caps"]]))
})

test_that("a wheat-shaped system returns alleles x schemes rows that name their scheme", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "b", "e", "p"), chrom = "Chr4",
    pos = c(2844L, 2845L, 2846L, 2847L),
    ref = "T", alt = c("T", "C", "A", "G")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_equal(nrow(sys$system), nrow(alleles) * 2L)
  expect_false(anyNA(sys$system$scheme))
  expect_setequal(unique(sys$system$scheme), c("kasp", "caps"))
  expect_setequal(sys$system$allele, alleles$allele)
  expect_true(any(!sys$system$ok))
  expect_true(all(nzchar(sys$system$cause[!sys$system$ok])))
  expect_true(all(is.na(sys$system$cause[sys$system$ok])))
  expect_true(nzchar(sys$matrix_notes[["caps"]]))
})

test_that("a named cap and the uncapped run agree on the same locus", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  run <- function(cap) {
    design_system(
      alleles,
      context = marker_plan(genome),
      chemistries = "kasp", task = "codominant",
      flank = 150L, max_footprint_variants = cap,
      cores = 1L, progress = FALSE
    )
  }
  capped <- run(1000L)
  uncapped <- run(Inf)
  expect_equal(capped$system$ok, uncapped$system$ok)
  expect_equal(capped$system$scheme, uncapped$system$scheme)
  expect_equal(capped$com[["kasp"]], uncapped$com[["kasp"]])
})

test_that("a task narrows the ladder and an explicit conflict is refused", {
  reg <- marker_schemes_for("dominant")$scheme
  expect_true("castpcr" %in% reg)
  expect_error(marker_tech(schemes = "hrm", task = "dominant"), "No scheme")
})

test_that("the batched specificity screen fills every marker", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  spec <- sys$markers[[1L]]$specificity
  expect_equal(nrow(spec), 3L)
  expect_setequal(spec$primer, c("AS_ref", "AS_alt", "COM"))
  expect_true(all(nzchar(spec$seed)))
  expect_equal(sys$screen$genome_screens, 1L)
  # the in-memory engine scans once and makes no BLAST call; the counter is
  # measured at the engine (25666a80), so the old literal 1 is wrong here
  expect_equal(sys$screen$blast_calls, 0L)
  expect_gt(sys$screen$unique_primers, 0L)
})

test_that("the MCP design_system tool publishes the entry", {
  skip_if_not_installed("jsonlite")
  env <- .mcp_env()
  spec <- env$mcp_tool_specs()[["design_system"]]
  expect_equal(spec$inputSchema$required, list("genome_path", "alleles"))
  props <- names(spec$inputSchema$properties)
  expect_true(all(c("alleles", "schemes", "task", "flank", "traps", "policy") %in% props))
  expect_equal(spec$inputSchema$properties$task$enum, list("any", "codominant", "dominant"))
  expect_equal(spec$inputSchema$properties$policy$enum, list("reject", "penalise", "report"))
  expect_equal(spec$inputSchema$properties$traps$items$required, list("sequence"))
})

test_that("every designed allele keeps its matrix column", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = c("kasp", "caps"), task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_setequal(
    colnames(sys$allele_matrix$kasp[[1L]]), c("REF", "ALT")
  )
  expect_setequal(colnames(sys$allele_matrix$caps[[1L]]), c("PRODUCT", "DIGEST"))
  expect_true(all(nzchar(sys$system$cause[!sys$system$ok])))
})

test_that("a marker the whole-primer screen rejects keeps its recorded cause", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  sys <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  m <- sys$designs[[1L]]
  # a 5 nt AS primer cannot pass the primer_length gate
  m$assay$as_len[] <- 5L
  screened <- tidymarkers:::screen_system(list(a = m), genome)
  expect_null(screened$markers$a)
  expect_identical(screened$rejected$a$cause, "marker_screened_out")
  expect_true(nzchar(screened$rejected$a$gate))
})

test_that("an allele with no variant at the marker's site is the reference there", {
  skip_if_no_oligoarrayaux()
  withr::with_seed(7, {
    w <- paste(sample(c("A", "C", "G", "T"), 400L, TRUE), collapse = "")
  })
  p <- 200L
  base1 <- substr(w, p, p)
  base2 <- substr(w, p + 12L, p + 12L)
  alt1 <- setdiff(c("A", "C", "G", "T"), base1)[1L]
  alt2 <- setdiff(c("A", "C", "G", "T"), base2)[1L]
  genome <- Biostrings::DNAStringSet(c(Chr1 = w))
  al <- data.frame(
    allele = c("ref", "alt1", "alt2"), chrom = "Chr1",
    pos = c(p, p, p + 12L), ref = c(base1, base1, base2),
    alt = c(base1, alt1, alt2), role = c("ref", "alt", "alt"),
    stringsAsFactors = FALSE
  )
  # the reverse primer binds the minus strand: its plus-strand footprint is the
  # reverse complement of the stretch downstream of the marker
  com <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(substr(w, p + 60L, p + 79L))
  ))
  design <- list(
    snp = tibble::tibble(chrom = "Chr1", pos = p, ref = base1, alt = alt1),
    assay = tibble::tibble(as_len = 20L, strand = "+", com = com),
    as_variant_offset = 0L
  )
  m <- tidymarkers:::system_marker_block(
    genome, al, "alt1", design,
    flank = 150L
  )
  # alt2's only variant is 12 bp past the marker; the REF arm does not cover
  # it, so alt2 is the reference there and the REF cell is a product
  expect_false(is.na(m["ref", "REF"]))
  expect_false(is.na(m["alt2", "REF"]))
  expect_true(is.na(m["alt1", "REF"]))
})

test_that("a rejected design is not a matrix column and is listed with its cause", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- marker_genome(fa, build = "TEST1")
  alleles <- data.frame(
    allele = c("fixture-T", "fixture-C"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C"), role = c("ref", "alt")
  )
  sys <- suppressWarnings(design_system(
    alleles,
    context = marker_plan(genome), chemistries = "caps",
    task = "codominant", flank = 150L, cores = 1L, progress = FALSE
  ))
  key <- names(sys$designs)[[1L]]
  di <- tibble::tibble(
    allele = "fixture-C", scheme = "caps", key = key, ok = FALSE, designed = TRUE,
    cause = "caps_not_allele_specific: fixture-T shows the same digest (149)",
    verdict = "fail", discrimination = NA_real_,
    design = list(sys$designs[[key]])
  )
  al <- data.frame(
    allele = c("fixture-T", "fixture-C"), chrom = "Chr4",
    pos = c(2844L, 2844L), ref = "T", alt = c("T", "C"),
    role = c("ref", "alt")
  )
  info <- tidymarkers:::system_scheme_info(genome, al, "caps", di)
  expect_length(info$blocks, 0L)
  rej <- tidymarkers:::system_rejected_designs(di)
  expect_equal(nrow(rej), 1L)
  expect_match(rej$cause, "caps_not_allele_specific")
})

test_that("each marker block has its own REF and ALT at its site", {
  skip_if_no_oligoarrayaux()
  withr::with_seed(11, {
    w <- paste(sample(c("A", "C", "G", "T"), 400L, TRUE), collapse = "")
  })
  p <- 200L
  ref_base <- substr(w, p, p)
  alt_base <- setdiff(c("A", "C", "G", "T"), ref_base)[1L]
  ref2 <- substr(w, p + 12L, p + 12L)
  alt2 <- setdiff(c("A", "C", "G", "T"), ref2)[1L]
  genome <- Biostrings::DNAStringSet(c(Chr1 = w))
  al <- data.frame(
    allele = c("ref", "altA", "altB"), chrom = "Chr1",
    pos = c(p, p + 12L, p), ref = c(ref_base, ref2, ref_base),
    alt = c(ref_base, alt2, alt_base), role = c("ref", "alt", "alt"),
    stringsAsFactors = FALSE
  )
  com <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(substr(w, p + 60L, p + 79L))
  ))
  design <- list(
    snp = tibble::tibble(chrom = "Chr1", pos = p, ref = ref_base, alt = alt_base),
    assay = tibble::tibble(as_len = 20L, strand = "+", com = com),
    as_variant_offset = 0L
  )
  b <- tidymarkers:::system_marker_block(genome, al, "altB", design, NULL, 150L)
  expect_false(is.na(b["ref", "REF"]))
  # altA carries no variant at this site: it is the reference there
  expect_false(is.na(b["altA", "REF"]))
  expect_false(is.na(b["altB", "ALT"]))
  expect_true(is.na(b["ref", "ALT"]))
  expect_true(is.na(b["altA", "ALT"]))
  sep <- tidymarkers:::system_block_separation(b, "altB", "kasp")
  expect_true(sep$separates)
  expect_match(sep$ref_on, "altA")
})

test_that("a dCAPS primer's introduced base is not counted as a mismatch", {
  skip_if_no_oligoarrayaux()
  withr::with_seed(21, {
    w <- paste(sample(c("A", "C", "G", "T"), 400L, TRUE), collapse = "")
  })
  p <- 200L
  ref_base <- substr(w, p, p)
  alt_base <- setdiff(c("A", "C", "G", "T"), ref_base)[1L]
  # the forward primer sits upstream of the marker and introduces two bases
  f_start <- p - 35L
  f_end <- p - 16L
  var_pos <- p - 20L
  var_base <- setdiff(c("A", "C", "G", "T"), substr(w, var_pos, var_pos))[1L]
  var_pos2 <- p - 25L
  var_base2 <- setdiff(c("A", "C", "G", "T"), substr(w, var_pos2, var_pos2))[1L]
  genome <- Biostrings::DNAStringSet(c(Chr1 = w))
  al <- data.frame(
    allele = c("ref", "own", "other"), chrom = "Chr1",
    pos = c(p, p, var_pos),
    ref = c(ref_base, ref_base, substr(w, var_pos, var_pos)),
    alt = c(ref_base, alt_base, var_base),
    role = c("ref", "alt", "alt"), stringsAsFactors = FALSE
  )
  f <- substr(w, f_start, f_end)
  substr(f, 8L, 8L) <- setdiff(c("A", "C", "G", "T"), substr(f, 8L, 8L))[1L]
  substr(f, 10L, 10L) <- setdiff(c("A", "C", "G", "T"), substr(f, 10L, 10L))[1L]
  r <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(substr(w, p + 30L, p + 49L))
  ))
  design <- list(
    snp = tibble::tibble(chrom = "Chr1", pos = p, ref = ref_base, alt = alt_base),
    primers = list(forward = f, reverse = r),
    dcaps = TRUE
  )
  # the other haplotype's second real variant is under the same primer
  haps <- data.frame(
    haplotype = c("ref", "own", "other", "other"),
    freq = NA_real_, chrom = "Chr1",
    pos = c(p, p, var_pos, var_pos2),
    ref = c(
      ref_base, ref_base, substr(w, var_pos, var_pos),
      substr(w, var_pos2, var_pos2)
    ),
    alt = c(ref_base, alt_base, var_base, var_base2),
    stringsAsFactors = FALSE
  )
  b <- tidymarkers:::system_marker_block(genome, al, "own", design, haps, 150L)
  expect_false(is.na(b["own", "PRODUCT"]))
  # two real mismatches under the primer: no product on the other allele
  expect_true(is.na(b["other", "PRODUCT"]))
})

test_that("a CAPS design is accepted only when its digest separates the alleles", {
  alleles <- c("a", "b", "c")
  monomorphic <- matrix(
    c(272L, 272L, 272L, "272", "272", "272"),
    nrow = 3L,
    dimnames = list(alleles, c("PRODUCT", "DIGEST"))
  )
  got <- tidymarkers:::caps_acceptance(monomorphic, "b")
  expect_false(got$ok)
  expect_match(got$cause, "caps_not_allele_specific")
  expect_match(got$cause, "272")

  missing <- monomorphic
  missing["c", "PRODUCT"] <- NA_integer_
  got <- tidymarkers:::caps_acceptance(missing, "b")
  expect_false(got$ok)
  expect_match(got$cause, "caps_amplicon_missing")

  specific <- monomorphic
  specific["b", "DIGEST"] <- "149"
  specific["a", "DIGEST"] <- "126+23"
  specific["c", "DIGEST"] <- "270"
  got <- tidymarkers:::caps_acceptance(specific, "b")
  expect_true(got$ok)
  expect_true(is.na(got$cause))
})

test_that("the system counts refusals beside screen drops", {
  di <- tibble::tibble(
    scheme = c("kasp", "kasp", "caps", "caps"),
    designed = c(TRUE, TRUE, TRUE, FALSE),
    ok = c(TRUE, FALSE, FALSE, FALSE)
  )
  got <- tidymarkers:::system_rejection_counts(di)
  expect_identical(got$rejected_by_system, 2L)
  expect_identical(got$rejected_by_scheme$kasp, 1L)
  expect_identical(got$rejected_by_scheme$caps, 1L)
})
test_that("the haplotype label carries the base, not a missing frequency", {
  expect_identical(
    as.character(tidymarkers:::haplotype_label("Rht-B1a", "C", NA_real_, "AS_ref")),
    "Rht-B1a C -> AS_ref"
  )
  expect_identical(
    as.character(tidymarkers:::haplotype_label("Rht-B1a", "T", 0.25, "AS_alt")),
    "Rht-B1a T (0.25) -> AS_alt"
  )
})

test_that("an off-target count excludes the intended site, even when absent", {
  hits <- tibble::tibble(
    chrom = c("Chr1", "Chr5"), start = c(100L, 900L), end = c(120L, 920L)
  )
  intended <- c(TRUE, FALSE)
  got <- tidymarkers:::exact_off_targets(hits, intended)
  expect_identical(got$count, 1L)
  expect_true(got$intended)

  one <- tidymarkers:::exact_off_targets(hits[1L, ], TRUE)
  expect_identical(one$count, 0L)

  # the intended site is absent: every site counts and the flag says so
  none <- tidymarkers:::exact_off_targets(hits, c(FALSE, FALSE))
  expect_identical(none$count, 2L)
  expect_false(none$intended)
})


test_that("haplotype_label takes one frequency per haplotype, or recycles one", {
  labs <- as.character(tidymarkers:::haplotype_label(
    c("Rht-B1a", "Rht-B1b"), c("C", "T"), c(0.25, NA_real_), c("REF", "ALT")
  ))
  expect_identical(labs, c("Rht-B1a C (0.25) -> REF", "Rht-B1b T -> ALT"))
  one <- as.character(tidymarkers:::haplotype_label(
    c("Rht-B1a", "Rht-B1b"), c("C", "T"), 0.25, c("REF", "ALT")
  ))
  expect_identical(one, c("Rht-B1a C (0.25) -> REF", "Rht-B1b T (0.25) -> ALT"))
})

test_that("a CAPS digest shared with another allele is not a marker", {
  # a 272 bp band on every allele is not allele identity: the digest must differ
  sig <- c(Rht.B1a = "129+143", Rht.B1b = "272", Rht.B1e = "149")
  expect_true(is.na(tidymarkers:::caps_clash(sig, "Rht.B1b")))
  clash <- c(Rht.B1a = "149", Rht.B1b = "272", Rht.B1e = "149")
  expect_identical(tidymarkers:::caps_clash(clash, "Rht.B1b"), NA_character_)
  expect_identical(tidymarkers:::caps_clash(clash, "Rht.B1a"), "Rht.B1e")
})

test_that("a per-locus time budget that cuts a design is a bounded chain", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  alleles <- tibble::tibble(
    allele = c("ref", "alt"), chrom = "Chr4", pos = c(2844L, 2844L),
    ref = "T", alt = c("T", "C")
  )
  cut <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE,
    max_seconds_per_locus = 1e-9
  )
  expect_true(cut$chain$bounded$cut)
  expect_true(any(grepl("max_seconds_per_locus", cut$chain$bounded$reasons)))

  free <- design_system(
    alleles,
    context = marker_plan(genome),
    chemistries = "kasp", task = "codominant",
    flank = 150L, cores = 1L, progress = FALSE
  )
  expect_false(free$chain$bounded$cut)
})

test_that("CAPS separation reads the digest, not the amplicon width", {
  block <- matrix(
    c("272", "272", "272", "129+143", "149", "128+142"),
    nrow = 3L,
    dimnames = list(c("a", "b", "c"), c("PRODUCT", "DIGEST"))
  )
  sep <- tidymarkers:::system_block_separation(block, "b", "caps")
  expect_true(sep$separates)
  shared <- block
  shared[, "DIGEST"] <- c("272", "272", "272")
  expect_false(tidymarkers:::system_block_separation(shared, "b", "caps")$separates)
})
