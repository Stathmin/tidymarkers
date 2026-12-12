# Batch design: one row per locus with a verdict; a bad locus must not abort.

test_that("variant_type labels SNV, MNP and indels", {
  expect_equal(variant_type("A", "G"), "SNP")
  expect_equal(variant_type("AC", "GT"), "MNP")
  expect_equal(variant_type("A", "AGG"), "insertion")
  expect_equal(variant_type("AGG", "A"), "deletion")
})

test_that("design_kasp_markers returns a tidy per-locus verdict without aborting", {
  skip_if_no_oligoarrayaux()
  W <- Biostrings::DNAString(bseq(500, 4))
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  cand <- seq(160L, 340L, by = 1L)
  clean <- cand[vapply(cand, function(p) {
    !has_run(as.character(Biostrings::subseq(W, p - 35L, p + 35L)))
  }, logical(1))]
  p1 <- clean[1L]
  p2 <- clean[which(abs(clean - p1) > 60L)[1L]]
  ref1 <- as.character(Biostrings::subseq(W, p1, p1))
  alt1 <- setdiff(c("A", "C", "G", "T"), ref1)[1L]
  ref2 <- as.character(Biostrings::subseq(W, p2, p2))
  loci <- tibble::tibble(
    chrom = c("Chr1", "Chr1", "Chr1"),
    pos   = c(p1, p2, 5L), # last one is out of range (an error, not a design)
    ref   = c(ref1, ref2, "A"),
    alt   = c(alt1, paste0(ref2, "GG"), "G")
  )
  res <- design_kasp_markers(genome, loci, flank = 150L)
  expect_equal(nrow(res), 3L)
  expect_true(all(c("chrom", "pos", "ref", "alt", "type", "verdict", "note") %in% names(res)))
  expect_equal(res$type, c("SNP", "insertion", "SNP"))
  # the out-of-range locus is captured as an error, not thrown and not confused
  # with a design that ran and failed ...
  expect_equal(res$verdict[3L], "error")
  expect_true(is.na(res$strand[3L]))
  expect_true(nzchar(res$note[3L]))
  # ... and the verdict wiring is consistent: an assay exists iff the locus
  # produced a verdict, with finite coordinates and discrimination.  `unknown`
  # still has a built assay: a criterion nobody could evaluate (ADR 0202, e.g.
  # A>C has no published Kwok class) is not the same as a failed design.
  built <- res$verdict %in% c("pass", "warn", "unknown")
  expect_gte(sum(built), 1L)
  expect_false(any(is.na(res$strand[built])))
  expect_true(all(is.finite(res$discrimination[built])))
  expect_false(any(is.na(res$amplicon[built])))
})

test_that("a batch row counts failed checks, not checks nobody ran (ADR 0205)", {
  skip_if_no_oligoarrayaux()
  W <- Biostrings::DNAString(bseq(500, 4))
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  cand <- seq(160L, 340L, by = 1L)
  clean <- cand[vapply(cand, function(p) {
    !has_run(as.character(Biostrings::subseq(W, p - 35L, p + 35L)))
  }, logical(1))]
  pos <- clean[1L]
  ref <- as.character(Biostrings::subseq(W, pos, pos))
  loci <- tibble::tibble(
    chrom = "Chr1", pos = pos, ref = ref,
    alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  # `variants = NULL` leaves the footprint rows unevaluated on purpose
  res <- suppressWarnings(design_kasp_markers(genome, loci, variants = NULL, flank = 150L))
  assay <- suppressWarnings(assemble_kasp_assay(
    genome, tidymarkers:::locus_row(loci),
    variants = NULL, flank = 150L
  ))
  status <- evaluation_row_status(marker_design_checks(assay))
  expect_gt(sum(status == "unknown"), 0L)
  expect_equal(res$n_fail, sum(status == "fail"))
  expect_equal(res$n_unknown, sum(status == "unknown"))
  expect_equal(
    res$verdict,
    if (any(status == "fail")) {
      "warn"
    } else if (any(status == "unknown")) {
      "unknown"
    } else {
      "pass"
    }
  )
  # an unevaluated criterion is named as such, never as a failed one
  note <- strsplit(res$note, "; ", fixed = TRUE)[[1L]]
  failed <- marker_design_checks(assay)$criterion[status == "fail"]
  unknown <- marker_design_checks(assay)$criterion[status == "unknown"]
  expect_true(all(failed %in% note))
  expect_false(any(unknown %in% note))
  expect_true(all(paste0("not evaluated: ", unknown) %in% note))
})

# The decision graph a design carries is a `tbl_graph` whose print carries a
# per-build address and a random node id, so two identical builds are not
# `identical()`.  Compare the graph by its vertices and edges, then the rest.
batch_payload <- function(x) {
  if (inherits(x, "tbl_graph")) {
    return(list(
      v = as.data.frame(tidygraph::as_tibble(x, active = "nodes")),
      e = as.data.frame(tidygraph::as_tibble(x, active = "edges"))
    ))
  }
  if (is.list(x)) {
    out <- lapply(x, batch_payload)
    names(out) <- names(x)
    return(out)
  }
  x
}

test_that("a BiocParallel backend gives the same batch verdicts", {
  skip_if_no_oligoarrayaux()
  skip_if_not_installed("BiocParallel")
  W <- Biostrings::DNAString(bseq(400, 4))
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ref <- as.character(Biostrings::subseq(W, 210L, 210L))
  loci <- tibble::tibble(
    chrom = "Chr1", pos = 210L, ref = ref,
    alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
  )
  serial <- suppressWarnings(design_kasp_markers(genome, loci, flank = 150L))
  skip_on_os("windows")
  skip_if_not_full()
  # an explicit SerialParam must agree with the default, and a SOCK pool with both
  par <- suppressWarnings(design_kasp_markers(genome, loci,
    flank = 150L,
    BPPARAM = BiocParallel::SerialParam()
  ))
  expect_equal(batch_payload(par), batch_payload(serial))
  bp <- BiocParallel::SnowParam(2L, type = "SOCK")
  on.exit(BiocParallel::bpstop(bp), add = TRUE)
  sock <- suppressWarnings(design_kasp_markers(genome, loci, flank = 150L, BPPARAM = bp))
  expect_equal(batch_payload(sock), batch_payload(serial))
  expect_equal(batch_payload(sock), batch_payload(par))
})

# -- design_marker_batch() --------------------------------------------------
# two SNPs that both design (260 was checked to be designable in this fixture),
# so the equivalence test is not vacuously comparing two doomed loci
batch_loci <- function() {
  fx <- snp_fixture(600L, seed = 2L, pos = 300L)
  tibble::tibble(
    chrom = c("Chr1", "Chr1"), pos = c(300L, 260L),
    ref = c(fx$ref, substr(fx$W, 260L, 260L)),
    alt = c(fx$alt, setdiff(c("A", "C", "G", "T"), substr(fx$W, 260L, 260L))[1L])
  )
}

# one fixture and one batch, reused by the tests below: a design is the
# expensive unit here, so each locus is designed once per comparison.  The
# batch carries an out-of-range locus in the middle so the same run also proves
# that a failing locus is captured and the batch goes on.
batch_cache <- new.env(parent = emptyenv())

batch_shared <- function() {
  if (is.null(batch_cache$batch)) {
    fx <- snp_fixture(600L, seed = 2L, pos = 300L)
    loci <- batch_loci()
    bad <- tibble::tibble(chrom = "Chr1", pos = 5L, ref = "A", alt = "G")
    batch_cache$fx <- fx
    batch_cache$loci <- loci
    # the good rows are distinguishable, so the ordering proves the resume
    batch_cache$mixed <- rbind(loci[1L, ], bad, loci[2L, ])
    batch_cache$batch <- design_marker_batch(fx$genome, batch_cache$mixed, design = "kasp", flank = 100L)
  }
  batch_cache
}

test_that("design_marker_batch runs over many loci and keeps the design", {
  skip_if_no_oligoarrayaux()
  res <- batch_shared()$batch
  expect_s3_class(res, "tbl_df")
  expect_equal(nrow(res), 3L)
  expect_true(all(c("chrom", "pos", "ref", "alt", "status", "scheme", "message", "elapsed", "result") %in% names(res)))
  expect_equal(res$status, c("ok", "fail", "ok"))
  expect_equal(res$scheme, rep("kasp", 3L))
  expect_true(all(is.finite(res$elapsed)) && all(res$elapsed >= 0))
  # the design object itself comes back, not a summary of it
  expect_true(all(vapply(res$result[c(1L, 3L)], is_target_designable, logical(1))))
  expect_s3_class(res$result[[1L]], "marker_assay")
  expect_true(nzchar(res$result[[1L]]$assay$as_ref[1L]))
})

test_that("a locus that errors is captured, not thrown, and the batch goes on", {
  skip_if_no_oligoarrayaux()
  res <- batch_shared()$batch
  # the batch returns a row per locus rather than stopping at the error
  expect_equal(res$status, c("ok", "fail", "ok"))
  expect_true(nzchar(res$message[2L]))
  expect_null(res$result[[2L]])
  # the loci on both sides of the bad one still produced designs
  expect_true(is_target_designable(res$result[[1L]]))
  expect_true(is_target_designable(res$result[[3L]]))
})

test_that("design_marker_batch equals the same calls run one by one", {
  skip_if_no_oligoarrayaux()
  shared <- batch_shared()
  fx <- shared$fx
  batch <- shared$batch
  # the two good rows, run by hand on the canonical row the batch builds
  one_by_one <- lapply(c(1L, 3L), function(i) {
    locus <- tidymarkers:::locus_row(shared$mixed[i, , drop = FALSE])
    suppressWarnings(marker_design_at(fx$genome, locus, "kasp", flank = 100L, cores = 1L))
  })
  expect_equal(batch_payload(batch$result[c(1L, 3L)]), batch_payload(one_by_one))
})

test_that("the default ladder matches a hand-run ladder", {
  skip_if_no_oligoarrayaux()
  shared <- batch_shared()
  locus <- shared$loci[1L, , drop = FALSE]
  ladder <- design_marker_batch(shared$fx$genome, locus, flank = 100L)
  # the batch hands the designer a canonical row (`alt2`/`strand` filled in), so
  # the hand run must start from the same row to be the same design
  hand <- suppressWarnings(
    design_auto_marker(shared$fx$genome, tidymarkers:::locus_row(locus), flank = 100L, cores = 1L)
  )
  # a ladder answer is an answer, so the row is always ok and carries the scheme
  expect_equal(ladder$status, "ok")
  expect_equal(ladder$scheme, hand$scheme)
  expect_true(nzchar(ladder$scheme))
  expect_equal(batch_payload(ladder$result[[1L]]), batch_payload(hand))
})

# -- one locus shape for every entry point ----------------------------------
# The multi-allelic row of the shipped panel: the one row whose `alt2` decides a
# design, so a path that drops it cannot pass by luck.
multi_locus <- function() {
  ex <- marker_example()
  ex[!is.na(ex$alt2), c("chrom", "pos", "ref", "alt", "alt2")][1L, ]
}

test_that("the batch and design_markers() design a multi-allelic locus the same", {
  skip_if_no_oligoarrayaux()
  skip_if_cold_demo_cache("genome")
  genome <- ath_genome()
  locus <- multi_locus()
  batch <- design_marker_batch(genome, locus, design = "kasp", flank = 150L)
  ref <- design_markers(genome, locus, scheme = "kasp", flank = 150L)
  expect_equal(batch$status, "ok")
  expect_equal(ref$ok, TRUE)
  # the second ALT reaches the design as the degenerate site it is, in both
  expect_equal(batch$result[[1L]]$site$class[1L], "degenerate")
  expect_equal(batch$result[[1L]]$site$n_alt[1L], 2L)
  expect_setequal(marker_snp_alts(locus)$alt_pass, c(locus$alt, locus$alt2))
  expect_equal(ref$scheme, "kasp")
})

test_that("a locus table without alt2/strand is the same as one that names them", {
  skip_if_no_oligoarrayaux()
  skip_if_cold_demo_cache("genome")
  genome <- ath_genome()
  bare <- multi_locus()[, c("chrom", "pos", "ref", "alt")]
  named <- bare
  named$alt2 <- NA_character_
  named$strand <- "+"
  expect_identical(design_markers(genome, bare, flank = 150L), design_markers(genome, named, flank = 150L))
  # and the batch sees the same row either way
  a <- design_marker_batch(genome, bare, flank = 150L)$result[[1L]]
  b <- design_marker_batch(genome, named, flank = 150L)$result[[1L]]
  expect_equal(batch_payload(a), batch_payload(b))
})

test_that("design_kasp_markers' verdict schema does not see alt2/strand", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  res <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  # one row, and the same columns in the same order as before, with the
  # machine reason appended -- the canonical row adds `alt2`/`strand` for the
  # designer, but neither reaches this output
  expect_identical(
    names(res),
    c(
      "chrom", "pos", "ref", "alt", "type", "strand", "amplicon",
      "discrimination", "n_fail", "n_unknown",
      "trap_scope", "trap_n", "trap_hits_n", "verdict", "note",
      "reason", "reason_kind"
    )
  )
  expect_equal(nrow(res), 1L)
  expect_equal(res$chrom, fx$snp$chrom)
  expect_equal(res$pos, fx$snp$pos)
  expect_equal(res$type, "SNP")
  # R2-T.7 walks the AS beam to the first multiplex-clean trio; on this fixture
  # that trio is the minus-strand placement, whose COM Tm is not above the AS Tm.
  # A failing check is a `warn`, not `unknown` - the schema is what this test
  # pins, and it is unchanged; the value pin now records the clean-trio pick.
  expect_equal(res$strand, "-")
  expect_equal(res$verdict, "warn")
  expect_equal(res$n_fail, 1L)
  # the 3' mismatch class is still not evaluated (ADR 0202)
  expect_equal(res$n_unknown, 1L)
  # the warn names the failed check, so a report does not have to guess
  expect_equal(res$reason_kind, "checks")
  expect_match(res$reason, "COM Tm >= AS Tm", fixed = TRUE)
})

test_that("bp_lapply preserves order, groups chunks and can collect errors", {
  skip_if_not_installed("BiocParallel")
  X <- 1:7
  serial <- tidymarkers:::bp_lapply(X, function(x) x * 2L, BiocParallel::SerialParam())
  chunked <- tidymarkers:::bp_lapply(
    X, function(x) x * 2L, BiocParallel::SerialParam(),
    chunksize = 3L
  )
  expect_identical(serial, as.list(X * 2L))
  expect_identical(chunked, serial)

  collected <- tidymarkers:::bp_lapply(
    X,
    function(x) if (x == 3L) stop("boom") else x,
    BiocParallel::SerialParam(),
    on_error = "collect"
  )
  expect_length(collected, 7L)
  expect_s3_class(collected[[3L]], "tidymarkers_task_error")
  expect_match(collected[[3L]]$message, "boom", fixed = TRUE)
  expect_identical(collected[[1L]], 1L)
  expect_identical(collected[[7L]], 7L)
})

test_that("design_markers is the summary of the same batch run", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture(600L, seed = 2L, pos = 300L)
  loci <- batch_loci()[1L, ]
  summary <- design_marker_batch(
    fx$genome, loci,
    design = "kasp", flank = 100L, keep = "summary"
  )
  expect_identical(
    names(summary),
    c("chrom", "pos", "ref", "alt", "scheme", "ok")
  )
  expect_identical(
    design_markers(fx$genome, loci, scheme = "kasp", flank = 100L),
    summary
  )
})

test_that("as_marker_solved refuses an object it cannot continue", {
  expect_error(as_marker_solved(1), "must be a marker_batch")
  solved <- structure(list(report = tibble::tibble()), class = "marker_solved")
  expect_identical(as_marker_solved(solved), solved)
})

test_that("a locus row refuses a position that is not whole", {
  ok <- tibble::tibble(chrom = "Chr1", pos = 10L, ref = "A", alt = "G")
  expect_identical(locus_row(ok)$pos, 10L)
  fractional <- tibble::tibble(chrom = "Chr1", pos = 10.9, ref = "A", alt = "G")
  expect_error(locus_row(fractional), "positive whole")
  negative <- tibble::tibble(chrom = "Chr1", pos = -5, ref = "A", alt = "G")
  expect_error(locus_row(negative), "positive whole")
})

test_that("a misspelt chemistry is refused, not reported as undesignable", {
  # ADR 0188: `design_markers(scheme = "bogus")` answered a row per locus with
  # `scheme = "bogus"` and `ok = FALSE`, i.e. a typo read as a design failure;
  # the answer is refused before the loop, and the summary drops messages
  expect_error(design_markers(NULL, NULL, scheme = "bogus"), "Unknown marker scheme")
  expect_error(design_markers(NULL, NULL, scheme = "HRM"), "Unknown marker scheme")
  expect_error(design_markers(NULL, NULL, scheme = ""), "Unknown marker scheme")
  expect_error(design_markers(NULL, NULL, scheme = NA_character_), "must be one scheme id")
  expect_error(design_markers(NULL, NULL, scheme = c("hrm", "caps")), "must be one scheme id")
  expect_error(design_marker_batch(NULL, NULL, design = 1), "must be one scheme id")
})
