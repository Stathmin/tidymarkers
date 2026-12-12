# Competitive homologs: find the other copies and keep a primer off them.

swap_base <- function(seq, pos) {
  b <- substr(seq, pos, pos)
  substr(seq, pos, pos) <- setdiff(c("A", "C", "G", "T"), b)[[1L]]
  seq
}

homolog_fixture <- function() {
  fx <- snp_fixture(600L, 2L)
  fx$homologs <- Biostrings::DNAStringSet(c(
    Chr1 = fx$W,
    Chr2 = swap_base(fx$W, 300L),
    Chr3 = swap_base(fx$W, 100L),
    Chr4 = swap_base(fx$W, 500L)
  ))
  fx
}

test_that("competitive_homologs returns a homolog_set with provenance", {
  fx <- homolog_fixture()
  genome <- fx$homologs
  genome <- c(genome, Biostrings::DNAStringSet(stats::setNames(bseq(600L, 99L), "Chr9")))
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(genome, fa)
  indexed <- marker_genome(fa, build = "TEST1")
  res <- competitive_homologs(
    data.frame(chrom = "Chr1", start = 1L, end = 600L),
    indexed,
    method = "kmer"
  )
  expect_s3_class(res, "homolog_set")
  expect_equal(nrow(res), 3L)
  expect_false(any(res$chrom == "Chr1"))
  expect_true(all(c(
    "homolog_id", "chrom", "start", "end", "strand", "identity",
    "source", "build", "sequence"
  ) %in% names(res)))
  expect_true(all(res$build == "TEST1"))
  expect_true(all(res$source == "kmer"))
  expect_true(all(res$identity >= 0.9))
  expect_true(all(nchar(res$sequence) == 600L))
  expect_equal(attr(res, "method"), "kmer")
  expect_equal(attr(res, "target")$chrom, "Chr1")
})

test_that("competitive_homologs honours min_identity and max_homologs", {
  fx <- homolog_fixture()
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(fx$homologs, fa)
  indexed <- marker_genome(fa, build = "TEST1")
  target <- data.frame(chrom = "Chr1", start = 1L, end = 600L)
  expect_equal(nrow(competitive_homologs(target, indexed, method = "kmer", max_homologs = 2L)), 2L)
  expect_equal(nrow(competitive_homologs(target, indexed, method = "kmer", min_identity = 0.999)), 0L)
})

test_that("homolog_trap_hits honours trap_max_mismatch", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture(600L, 2L)
  base <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  skip_if(base$verdict[[1L]] == "error", "the fixture did not design")
  assay <- attr(base, "markers")[[1L]]
  skip_if(is.null(assay), "the fixture did not design")
  primer <- assay$assay$com[[1L]]
  mutated <- swap_base(primer, 10L)
  trap <- data.frame(
    homolog_id = "H1", chrom = "ChrX", start = 100L,
    sequence = paste0("GGGGGGGGGG", mutated, "CCCCCCCCCC")
  )
  expect_equal(nrow(tidymarkers:::homolog_trap_hits(assay, trap, 0L)), 0L)
  expect_gt(nrow(tidymarkers:::homolog_trap_hits(assay, trap, 1L)), 0L)
  expect_error(tidymarkers:::homolog_trap_hits(assay, trap, -1L))
})

test_that("trap policies reject, penalise or only report", {
  hits <- tibble::tibble(primer = "COM", homolog_id = "H1", mismatches = 0L)
  judge <- tidymarkers:::apply_trap_verdict
  expect_equal(judge("pass", 0L, hits, "reject"), list(verdict = "fail", n_fail = 1L))
  expect_equal(judge("pass", 0L, hits, "penalise"), list(verdict = "warn", n_fail = 0L))
  expect_equal(judge("pass", 0L, hits, "report"), list(verdict = "pass", n_fail = 0L))
  expect_equal(judge("warn", 0L, hits, "penalise"), list(verdict = "warn", n_fail = 0L))
  empty <- hits[0, ]
  expect_equal(judge("pass", 0L, empty, "reject"), list(verdict = "pass", n_fail = 0L))
})

test_that("a primer that lands on a homolog trap fails the locus", {
  skip_if_no_oligoarrayaux()
  fx <- homolog_fixture()
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(fx$homologs, fa)
  indexed <- marker_genome(fa, build = "TEST1")
  traps <- competitive_homologs(
    data.frame(chrom = "Chr1", start = 1L, end = 600L),
    indexed,
    method = "kmer"
  )
  expect_equal(nrow(traps), 3L)

  base <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  skip_if(base$verdict[[1L]] == "error", "the fixture did not design")
  # every primer of this assay matches at least one >99% copy
  rejected <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L,
    traps = traps, trap_policy = "reject"
  ))
  expect_equal(rejected$verdict[[1L]], "fail")
  expect_match(rejected$note[[1L]], "homolog trap")
  expect_gte(rejected$n_fail[[1L]], 1L)
})

test_that("an empty declared trap set is unknown, not clean", {
  skip_if_no_oligoarrayaux()
  fx <- homolog_fixture()
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(fx$homologs, fa)
  indexed <- marker_genome(fa, build = "TEST1")
  traps <- competitive_homologs(
    data.frame(chrom = "Chr1", start = 1L, end = 600L),
    indexed,
    method = "kmer"
  )
  base <- suppressWarnings(design_kasp_markers(fx$genome, fx$snp, flank = 150L))
  skip_if(base$verdict[[1L]] == "error", "the fixture did not design")
  same <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L,
    traps = traps[0, , drop = FALSE], trap_policy = "reject"
  ))
  # the design itself ran, so its coordinates survive ...
  expect_equal(same$strand, base$strand)
  expect_equal(same$amplicon, base$amplicon)
  # ... but nothing was screened, so the verdict cannot stay a pass/warn
  expect_equal(same$verdict, "unknown")
  expect_equal(same$reason_kind, "trap_empty")
  expect_match(same$reason, "declared set is empty", fixed = TRUE)
  expect_equal(same$trap_scope, "empty")
  expect_equal(same$trap_n, 0L)
  expect_equal(same$trap_hits_n, 0L)
})

test_that("the external engines find the same synthetic homologs", {
  skip_on_cran()
  skip_if(!nzchar(Sys.which("minimap2")) && !nzchar(Sys.which("blastn")))
  fx <- homolog_fixture()
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(fx$homologs, fa)
  indexed <- marker_genome(fa, build = "TEST1")
  target <- data.frame(chrom = "Chr1", start = 1L, end = 600L)
  for (engine in c("minimap2", "blast")) {
    if (!nzchar(Sys.which(if (engine == "blast") "blastn" else engine))) next
    res <- competitive_homologs(target, indexed, method = engine)
    expect_equal(sort(res$chrom), c("Chr2", "Chr3", "Chr4"))
    expect_true(all(res$identity > 0.99))
    expect_true(all(res$build == "TEST1"))
    expect_true(all(nchar(res$sequence) == 600L))
  }
})

test_that("trap layers write the plan and validate their arguments", {
  fx <- snp_fixture()
  plan <- marker_plan(fx$genome) +
    marker_traps(max_mismatch = 2L) +
    marker_trap_policy("report")
  expect_s3_class(plan, "marker_plan")
  expect_true(all(c("traps", "policies") %in% tidymarkers:::plan_layer_names(plan)))
  expect_equal(plan$trap_max_mismatch, 2L)
  expect_equal(plan$trap_policy, "report")
  expect_null(plan$traps)
  expect_error(marker_traps(data.frame(x = 1L)), "sequence")
  expect_error(marker_traps(max_mismatch = -1L), "non-negative")
  expect_error(marker_traps(max_mismatch = 1.5), "non-negative")
  expect_error(marker_trap_policy("nope"))
})

test_that("plan trap layers and the batch wrapper agree", {
  skip_if_no_oligoarrayaux()
  fx <- homolog_fixture()
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(fx$homologs, fa)
  indexed <- marker_genome(fa, build = "TEST1")
  traps <- competitive_homologs(
    data.frame(chrom = "Chr1", start = 1L, end = 600L),
    indexed,
    method = "kmer"
  )
  plan <- marker_plan(fx$genome) +
    marker_targets(fx$snp) +
    marker_tech(schemes = "kasp") +
    marker_traps(traps) +
    marker_trap_policy("reject")
  solved <- marker_solve(plan, progress = FALSE)
  expect_false(solved$report$ok[[1L]])
  expect_match(solved$attempts$cause[[1L]], "homolog trap")

  batch <- suppressWarnings(design_kasp_markers(
    fx$genome, fx$snp,
    flank = 150L,
    traps = traps, trap_policy = "reject"
  ))
  expect_equal(batch$verdict[[1L]], "fail")

  report_plan <- marker_plan(fx$genome) +
    marker_targets(fx$snp) +
    marker_tech(schemes = "kasp") +
    marker_traps(traps) +
    marker_trap_policy("report")
  reported <- marker_solve(report_plan, progress = FALSE)
  expect_true(reported$report$ok[[1L]])
  marker <- reported$report$marker[[1L]]
  expect_gt(nrow(marker$trap_hits), 0L)
  expect_match(marker$trap_note, "homolog trap")
  # the wrapper's trap clause is the same bytes as the one-target plan's note
  expect_true(endsWith(batch$note[[1L]], marker$trap_note))
})

test_that("an empty trap layer leaves the plan-native verdict unchanged", {
  skip_if_no_oligoarrayaux()
  fx <- snp_fixture()
  plain <- marker_plan(fx$genome) +
    marker_targets(fx$snp) +
    marker_tech(schemes = "kasp")
  trapped <- plain +
    marker_traps(data.frame(homolog_id = character(0), sequence = character(0))) +
    marker_trap_policy("reject")
  a <- marker_solve(plain, progress = FALSE)
  b <- marker_solve(trapped, progress = FALSE)
  expect_equal(b$report$ok, a$report$ok)
  expect_equal(b$report$scheme, a$report$scheme)
})
