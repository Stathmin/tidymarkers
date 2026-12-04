# Batching the whole-genome passes of `assemble_kasp_assay()`: the counted
# primitive is `pattern_hits_batch()` (one call = one grouped genome pass), so
# the test pins the pass count and that the batched paths answer what the
# per-pair calls they replace answer.

# the tracer evaluates inside the traced function's frames, so the counter lives
# in the package's own (unlocked) state environment
with_pass_counter <- function(code) {
  ns <- asNamespace("tidymarkers")
  state <- get(".marker_state", envir = ns)
  counter <- new.env()
  counter$n <- 0L
  state$pass_counter <- counter
  on.exit(
    {
      untrace("pattern_hits_batch", where = ns)
      rm("pass_counter", envir = state)
    },
    add = TRUE
  )
  trace("pattern_hits_batch",
    tracer = quote(.marker_state$pass_counter$n <- .marker_state$pass_counter$n + 1L),
    print = FALSE, where = ns
  )
  force(code)
  counter$n
}

test_that("one KASP design issues a fixed, batched number of genome passes", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  # the first design warms the per-pattern hit cache, so the counted one is the
  # steady state (a cold run issues more passes, never fewer)
  m <- assemble_kasp_assay(f$genome, f$snp)
  n <- with_pass_counter(assemble_kasp_assay(f$genome, f$snp))
  # the pair screen's exact pool, the final assay PCR's exact pool and the
  # ideogram's one grouped scan; one pass per pairing would be far more.
  expect_lte(n, 8L)
})

test_that("the pooled virtual PCR equals the per-pair calls it replaces", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  m <- suppressWarnings(assemble_kasp_assay(f$genome, f$snp))
  pairs <- as_pcr_pairs(m)
  # the pool carries the same near-match advisory the design already raised;
  # this test compares the products, so the advisory would only be noise
  pooled <- suppressWarnings(in_silico_pcr_pool(pairs, f$genome))
  one <- suppressWarnings(lapply(pairs, function(p) {
    in_silico_pcr(p[["F"]], p[["R"]], f$genome, max_mismatch = 0L)
  }))
  expect_identical(pooled, stats::setNames(one, names(pooled)))
})

test_that("a BiocParallel backend reaches the pooled virtual PCR (ZV141)", {
  skip_if_no_oligoarrayaux()
  skip_if_not_installed("BiocParallel")
  f <- snp_fixture()
  m <- suppressWarnings(assemble_kasp_assay(f$genome, f$snp))
  pairs <- as_pcr_pairs(m)
  serial <- suppressWarnings(in_silico_pcr_pool(pairs, f$genome))
  par <- suppressWarnings(in_silico_pcr_pool(pairs, f$genome,
    BPPARAM = BiocParallel::SerialParam()
  ))
  expect_identical(par, serial)
  # a backend the pool cannot use must fail in `bp_lapply()`, not be dropped: an
  # ignored BPPARAM is the silent serial path ADR 0106 refuses, and ADR 0149 puts
  # the refusal at the argument instead of inside `bplapply()`'s dispatch
  bad <- structure(list(), class = "not_a_bpparam")
  expect_error(
    suppressWarnings(in_silico_pcr_pool(pairs, f$genome, BPPARAM = bad)),
    "not a `BiocParallel` backend"
  )
})

test_that("the batched ideogram hits equal the per-primer scan", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  m <- suppressWarnings(assemble_kasp_assay(f$genome, f$snp))
  primers <- c(AS_ref = m$assay$as_ref[1], AS_alt = m$assay$as_alt[1], COM = m$assay$com[1])
  per_primer <- primer_hits(primers, f$genome)
  expect_identical(m$ideogram$hits[c("primer", "chrom", "pos")], per_primer)
  # one grouped pass answers all of them (the two allele-specific primers are two
  # distinct patterns, so a pass is per distinct pattern, not per primer)
  n <- with_pass_counter(suppressWarnings(batch_primer_hits(primers, f$genome)))
  expect_equal(n, 1L)
})

test_that("a batch hit table reads only the hit footprints, never the chromosome", {
  gen <- syn_genome(seed = 11L, n = 1200L)
  path <- withr::local_tempfile(fileext = ".fa")
  write_fasta(path, c(gen$seq, gen$seq), names = c("Chr1", "Chr2"))
  g <- marker_genome(path)
  chroms <- genome_chroms(g)
  pattern <- substr(gen$seq, 400L, 419L)
  hits <- pattern_hits_batch(pattern, g, 0L)[[pattern]]
  # one exact copy in each chromosome, so the per-chromosome walk is not vacuous
  expect_equal(unname(vapply(hits, length, integer(1))), c(1L, 1L))

  direct <- primer_hit_table(pattern, g, 0L, "kasp", side = "f")
  direct_r <- primer_hit_table(pattern, g, 0L, "kasp", side = "r")

  ns <- asNamespace("tidymarkers")
  state <- get(".marker_state", envir = ns)
  counter <- new.env()
  counter$n <- 0L
  state$genome_seq_counter <- counter
  on.exit(
    {
      untrace("genome_seq", where = ns)
      rm("genome_seq_counter", envir = state)
    },
    add = TRUE
  )
  trace("genome_seq",
    tracer = quote(.marker_state$genome_seq_counter$n <- .marker_state$genome_seq_counter$n + 1L),
    print = FALSE, where = ns
  )

  from_hits <- primer_hit_table_from_hits(pattern, hits, g, 0L, "kasp", side = "f")
  expect_identical(from_hits, direct)
  # the reverse side is searched as the reverse complement, and still matches
  expect_identical(
    primer_hit_table_from_hits(pattern, hits, g, 0L, "kasp", side = "r"),
    direct_r
  )
  # the whole-chromosome accessor is not reached at all: the footprints come from
  # the hits' own intervals (37% of a wheat locus used to be this read)
  expect_equal(counter$n, 0L)
  expect_setequal(unique(from_hits$chrom), chroms)
})
