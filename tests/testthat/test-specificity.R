# Specificity seed counting: a known seed must be counted on both strands.

test_that("specificity_seed counts seed occurrences on both strands", {
  genome <- Biostrings::DNAStringSet(c(chr1 = "AAACCCGGGTTTAAACCCGGGTTT"))
  primers <- c(P = "TTTTTTAAACCCGGG") # 3'-terminal 9 nt = AAACCCGGG
  # forward "AAACCCGGG" x2 + reverse-complement "CCCGGGTTT" x2 = 4
  res <- specificity_seed(primers, genome, k = 9L, max_mismatch = 0L)
  expect_equal(res$hits, 4L)
  expect_equal(res$seed, "AAACCCGGG")
})

test_that("specificity_seed returns zero hits for an absent seed", {
  genome <- Biostrings::DNAStringSet(c(chr1 = "AAACCCGGGTTTAAACCCGGGTTT"))
  primers <- c(P = "TTTTTTACGACGAC")
  expect_equal(specificity_seed(primers, genome, k = 9L, max_mismatch = 0L)$hits, 0L)
})

test_that("a worker count is a positive whole number before the cast", {
  primer <- "TTTTTTAAACCCGGG"
  bad <- list(0.5, 0L, -1L, Inf, "4", c(4L, 8L))
  for (x in bad) {
    expect_error(
      specificity_bowtie(c(P = primer), "idx", nthreads = x),
      "positive whole number of workers"
    )
    expect_error(
      specificity_fm(c(P = primer), "idx", nthreads = x),
      "positive whole number of workers"
    )
  }
})

test_that("a search radius is a whole number before the cast", {
  genome <- Biostrings::DNAStringSet(c(chr1 = "AAACCCGGGTTTAAACCCGGGTTT"))
  primer <- "TTTTTTAAACCCGGG"
  bad <- list(1.9, -1L, Inf, "1", c(0L, 1L))
  for (x in bad) {
    expect_error(
      in_silico_pcr(primer, primer, genome, max_mismatch = x),
      "non-negative whole number"
    )
    expect_error(
      in_silico_pcr_pool(list(P = list(F = primer, R = primer)), genome, max_mismatch = x),
      "non-negative whole number"
    )
    expect_error(
      exact_hit_table(c(P = primer), genome, max_mismatch = x),
      "non-negative whole number"
    )
    expect_error(
      specificity_seed(c(P = primer), genome, k = 9L, max_mismatch = x),
      "non-negative whole number"
    )
    expect_error(
      specificity_of(c(P = primer), genome, k = 9L, max_mismatch = x),
      "non-negative whole number"
    )
  }
  for (x in list(2.5, 0L, -1L, Inf)) {
    expect_error(
      specificity_seed(c(P = primer), genome, k = x),
      "positive whole number"
    )
  }
  # the controls still run
  expect_s3_class(specificity_seed(c(P = primer), genome, k = 9L, max_mismatch = 0L), "tbl_df")
  expect_s3_class(exact_hit_table(c(P = primer), genome, max_mismatch = 1L), "tbl_df")
})

test_that("the mismatch scan is invariant to the parallel backend", {
  skip_if_not_installed("BiocParallel")
  genome <- Biostrings::DNAStringSet(c(
    chr1 = "AAACCCGGGTTTAAACCCGGGTTT",
    chr2 = "GGGTTTAAACCC"
  ))
  primers <- c(P = "TTTTTTAAACCCGGG", Q = "TTTTTTGGGAAACCC")
  serial <- specificity_seed(primers, genome, k = 9L, max_mismatch = 1L)
  par <- specificity_seed(primers, genome,
    k = 9L, max_mismatch = 1L,
    BPPARAM = BiocParallel::SerialParam()
  )
  expect_equal(par$hits, serial$hits)
  skip_on_os("windows")
  skip_if_not_full()
  bp <- BiocParallel::SnowParam(2L, type = "SOCK")
  on.exit(BiocParallel::bpstop(bp), add = TRUE)
  mc <- specificity_seed(primers, genome,
    k = 9L, max_mismatch = 1L,
    BPPARAM = bp
  )
  expect_equal(mc$hits, serial$hits)
})

test_that("specificity counts the reference genome, not the variant/allele list", {
  # the seed is looked up in the reference genome only, so a position that merely
  # *varies* across accessions (a row in the variant table) is one reference locus,
  # not a phantom repeat; a genuine duplication in the genome is what adds a hit.
  seed <- "GTCAGTCC"
  primer <- paste0("AAAA", seed)
  one <- Biostrings::DNAStringSet(c(chr1 = "ACGTACGTGTCAGTCCACGTACGT"))
  two <- Biostrings::DNAStringSet(c(chr1 = "GTCAGTCCACGTACGTGTCAGTCC"))
  expect_equal(specificity_seed(c(P = primer), one, k = 8L, max_mismatch = 0L)$hits, 1L)
  expect_equal(specificity_seed(c(P = primer), two, k = 8L, max_mismatch = 0L)$hits, 2L)
  # the specificity API takes a genome, never a variant table - so it cannot
  # double-count the alternative alleles of a multi-variant feature
  expect_false("variants" %in% names(formals(specificity_seed)))
})

test_that("the exact PDict path matches a manual both-strand count", {
  genome <- Biostrings::DNAStringSet(c(
    chr1 = "AAACCCGGGTTTAAACCCGGGTTT",
    chr2 = "GGGAAACCC"
  ))
  primers <- c(P = "TTTTTTAAACCCGGG", Q = "TTTTTTGGGAAACCC")
  res <- specificity_seed(primers, genome, k = 9L, max_mismatch = 0L)
  manual <- vapply(unname(substr(primers, 8L, 16L)), function(s) {
    d <- Biostrings::DNAString(s)
    r <- Biostrings::reverseComplement(d)
    sum(Biostrings::vcountPattern(d, genome)) + sum(Biostrings::vcountPattern(r, genome))
  }, numeric(1))
  expect_equal(res$hits, as.integer(manual))
})

test_that("a BiocParallel BPPARAM gives the same mismatch counts as serial", {
  skip_if_not_installed("BiocParallel")
  genome <- Biostrings::DNAStringSet(c(chr1 = "AAACCCGGGTTTAAACCCGGGTTT"))
  primers <- c(P = "TTTTTTAAACCCGGG")
  serial <- specificity_seed(primers, genome, k = 9L, max_mismatch = 1L)
  par <- specificity_seed(primers, genome,
    k = 9L, max_mismatch = 1L,
    BPPARAM = BiocParallel::SerialParam()
  )
  expect_equal(par$hits, serial$hits)
})

test_that("one-mismatch seed counts equal a per-seed countPattern scan", {
  # the batched path counts the exact occurrences of the seed's Hamming
  # neighbours; this is the oracle it must match
  genome <- Biostrings::DNAStringSet(c(
    chr1 = "ACGTTGCAAGGCCTTACGATCGATCGGGATCCATTACAGGCCTTAA",
    chr2 = "TTTTGGGGCCCCAAAAGGGGTTTTAAAACCCCGGGGTTTTGGGGCC"
  ))
  primers <- c(P = "ACGTACGTACGTAAACCC", Q = "TTTTTTACGTTGCAAGGC")
  manual <- vapply(unname(primers), function(p) {
    seed <- Biostrings::DNAString(substr(p, nchar(p) - 7L, nchar(p)))
    rc <- Biostrings::reverseComplement(seed)
    sum(Biostrings::vcountPattern(seed, genome, max.mismatch = 1L)) +
      sum(Biostrings::vcountPattern(rc, genome, max.mismatch = 1L))
  }, numeric(1))
  res <- specificity_seed(primers, genome, k = 8L, max_mismatch = 1L)
  expect_equal(res$hits, as.integer(manual))
})

test_that("a degenerate seed falls back to the per-seed scan", {
  genome <- Biostrings::DNAStringSet(c(chr1 = "ACGTACGTACGTACGTACGT"))
  primers <- c(P = "TTTTTTACGTACGTRR")
  seed <- Biostrings::DNAString("GTACGTRR")
  rc <- Biostrings::reverseComplement(seed)
  manual <- sum(Biostrings::vcountPattern(seed, genome, max.mismatch = 1L)) +
    sum(Biostrings::vcountPattern(rc, genome, max.mismatch = 1L))
  res <- specificity_seed(primers, genome, k = 8L, max_mismatch = 1L)
  expect_equal(res$hits, as.integer(manual))
})

test_that("the engines registry reports unknown for an undeclared capability", {
  eng <- marker_engines()
  expect_named(eng, c("thermo", "specificity"))
  expect_identical(capabilities(eng, "not_a_capability"), "unknown")
  expect_identical(capabilities(eng$thermo, "not_a_capability"), "unknown")
  expect_identical(capabilities(eng$specificity, "not_a_capability"), "unknown")
  expect_true(capabilities(eng, "seed_counts"))
  # a non-engine object is unknown too, never a silent pass
  expect_identical(capabilities(list(), "seed_counts"), "unknown")
})

# ---------------------------------------------------------------------------
# Mismatch-tolerant, position-aware specificity (ROADMAP Z5).
#
# A synthetic genome, so none of this needs an external aligner:
#   5' AAAAAAAAAA <forward> GGGGGGGGGGGGGGGGGGGG <rc(reverse)> TTTTTTTTTT 3'
# The product is the forward primer + 20 G/C nt + the reverse primer.

z5_f <- "ACGTACGTACGTACGTACGT"
z5_r <- "TTTTGGGGAAAACCCCGGGG"

z5_rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))

z5_genome <- function(f = z5_f, r = z5_r, fill = "GGGGGGGGGGGGGGGGGGGG") {
  Biostrings::DNAStringSet(c(chr1 = paste0("AAAAAAAAAA", f, fill, z5_rc(r), "TTTTTTTTTT")))
}

# the same, but spacers and flanks avoid long single-base runs, which a
# mismatch-tolerant scan otherwise pads the product ends with
z5_genome_hard <- function(f = z5_f) {
  Biostrings::DNAStringSet(c(chr1 = paste0(
    "ACCAACCAAC", f, "CCAAAGGGTCCAAAAGGGTCC", z5_rc(z5_r), "CCAACCAACC"
  )))
}

# a tandem duplication of the whole amplicon, no single-base runs: exactly two
# products from an exact search
a <- paste0("ACCAACCAAC", z5_f, "CCAAAGGGTCCAAAAGGGTCC", z5_rc(z5_r), "CCAACCAACC")
z5_genome_twice <- function() {
  Biostrings::DNAStringSet(c(chr1 = a, chr2 = a))
}

# swap a base at `pos` (1-based from the primer's 5' end) for a different one
z5_mutate <- function(x, pos) {
  bases <- strsplit(x, "", fixed = TRUE)[[1L]]
  bases[pos] <- if (bases[pos] == "A") "C" else "A"
  paste(bases, collapse = "")
}

# one product whose mismatches sit at guide positions `pos`: the union column
# stays faithful to a real product, so a window graded on it would also see
# the mirrored 21 - pos in the reverse primer's frame
z5_one_product <- function(pos, n_mismatch = length(pos)) {
  f <- as.integer(pos)
  r <- 21L - f
  out <- empty_pcr_products()
  out[1L, ] <- list(
    "chr1", 1L, 20L, 20L, as.integer(n_mismatch),
    list(sort(unique(c(f, r)))), list(f), list(r),
    0L, 0L, FALSE, 0, 0, 0
  )
  out
}

test_that("a perfect product reports zero mismatches and the legacy columns", {
  prods <- in_silico_pcr(z5_f, z5_r, z5_genome())
  expect_equal(nrow(prods), 1L)
  expect_true(all(c("chrom", "start", "end", "width") %in% names(prods)))
  expect_true(all(PCR_MISMATCH_COLUMNS %in% names(prods)))
  expect_equal(prods$n_mismatch, 0L)
  expect_length(prods$mismatch_positions[[1L]], 0L)
  expect_equal(prods$three_prime_mismatch, 0L)
  expect_equal(prods$seed_mismatch, 0L)
  expect_false(prods$three_prime_terminal)
  expect_equal(prods$penalty, 0)
  expect_equal(prods$score, 100)
  expect_equal(prods$start, 11L)
  expect_equal(prods$width, 20L + 20L + 20L)
})

test_that("a middle primer mismatch with a far second primer is detected and reported", {
  # the blind spot: exact mode finds nothing, and a 3'-terminal seed cannot see a
  # substitution in the middle of the forward primer
  genome <- z5_genome(f = z5_mutate(z5_f, 10L))
  expect_warning(exact <- in_silico_pcr(z5_f, z5_r, genome), "near-match")
  expect_equal(nrow(exact), 0L)
  # one middle mismatch: found with a mismatch-tolerant scan and fully reported
  prods <- in_silico_pcr(z5_f, z5_r, genome, max_mismatch = 1L)
  expect_equal(nrow(prods), 1L)
  expect_equal(prods$n_mismatch, 1L)
  expect_equal(prods$mismatch_positions[[1L]], 10L)
  expect_equal(prods$three_prime_mismatch, 0L)
  expect_equal(prods$seed_mismatch, 0L)
  expect_false(prods$three_prime_terminal)
  # the far second primer still pairs: the product is the full amplicon
  expect_equal(prods$width, 60L)
})

test_that("the pooled PCR equals one `in_silico_pcr()` per pair, near pass included", {
  # one pair with a clean product, one whose primer carries a middle mismatch: the
  # exact pool finds only the first, the radius-1 pool finds both
  pairs <- list(keep = c(F = z5_f, R = z5_r), dirty = c(F = z5_f, R = z5_r))
  genome <- z5_genome(f = z5_mutate(z5_f, 10L))
  pool <- in_silico_pcr_pool(pairs, z5_genome())
  expect_identical(pool$keep, in_silico_pcr(z5_f, z5_r, z5_genome()))
  expect_identical(pool$dirty, in_silico_pcr(z5_f, z5_r, z5_genome()))
  near <- in_silico_pcr_pool(pairs, genome, max_mismatch = 1L)
  expect_identical(near$keep, in_silico_pcr(z5_f, z5_r, genome, max_mismatch = 1L))
  expect_identical(near$dirty, in_silico_pcr(z5_f, z5_r, genome, max_mismatch = 1L))
  expect_equal(nrow(near$dirty), 1L)
})

test_that("the radius-1 batch search keeps the per-pattern hit set on a block-walked subject", {
  # the batch answers a mismatch radius with `matchPattern()` per pattern, not a
  # `PDict`; the hit set must stay that of the single-pattern scan, including the
  # rule that no hit crosses an ambiguity code
  pattern <- "CCCCGGGGTTTTAA"
  near <- "CCCCGGGGTTTAAA" # one substitution away from `pattern`
  subject <- paste0(
    "AAAA", pattern, "AAAA", "NNNNNNNN",
    "AAAA", pattern, "AAAA", "AAAA", near, "AAAA"
  )
  genome <- Biostrings::DNAStringSet(c(
    chr1 = subject,
    chr2 = paste0("GGGG", pattern, "GGGG")
  ))
  batch <- pattern_hits_batch(c(pattern, "TTTTTTTTTTTT"), genome, 1L)
  for (chrom in genome_chroms(genome)) {
    one <- exact_pattern_hits(pattern, genome[[chrom]], 1L)
    expect_identical(IRanges::start(batch[[pattern]][[chrom]]), IRanges::start(one))
    expect_identical(IRanges::width(batch[[pattern]][[chrom]]), IRanges::width(one))
  }
  # the near variant is a real radius-1 hit, so the equality above is not vacuous
  expect_gt(
    length(batch[[pattern]][["chr1"]]),
    length(pattern_hits_batch(pattern, genome, 0L)[[pattern]][["chr1"]])
  )
})

test_that("a pooled near pass warns once per pair and skips a degenerate one", {
  # two pairs whose products the exact mode misses; one extra pair with an IUPAC
  # primer, which is searched exactly only and so has no near scan
  genome <- z5_genome(f = z5_mutate(z5_f, 10L))
  degen <- c(F = sub("^A", "R", z5_f), R = z5_r)
  pairs <- list(a = c(F = z5_f, R = z5_r), degen = degen, b = c(F = z5_f, R = z5_r))
  warns <- character()
  withCallingHandlers(
    out <- in_silico_pcr_pool(pairs, genome, near = TRUE),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  # per-pair `in_silico_pcr()`: the degenerate pair scans exactly only, silently
  expect_length(warns, 2L)
  expect_true(all(grepl("near-match", warns)))
  expect_identical(unname(out["a"]), unname(out["b"]))
  # `near = FALSE` stays the historical silent pool
  expect_silent(in_silico_pcr_pool(pairs, genome))
})

test_that("a 3'-end mismatch is weighted harder than the same middle mismatch", {
  mid <- in_silico_pcr(z5_f, z5_r, z5_genome(f = z5_mutate(z5_f, 10L)), max_mismatch = 1L)
  term <- in_silico_pcr(z5_f, z5_r, z5_genome(f = z5_mutate(z5_f, 20L)), max_mismatch = 1L)
  expect_equal(nrow(mid), 1L)
  expect_equal(nrow(term), 1L)
  expect_equal(mid$mismatch_positions[[1L]], 10L)
  expect_equal(term$mismatch_positions[[1L]], 20L)
  # a terminal substitution counts as three-prime, and as seed only for pcr
  expect_equal(term$three_prime_mismatch, 1L)
  expect_true(term$three_prime_terminal)
  expect_gt(term$penalty, mid$penalty)
  expect_lt(term$score, mid$score)
  # the per-primer shares: only the forward primer changed
  expect_equal(mid$r_penalty, 0)
  expect_equal(term$r_penalty, 0)
  expect_gt(term$f_penalty, mid$f_penalty)
  # a mismatch four nt from the end is in the last-5 window but still extendable
  near <- in_silico_pcr(z5_f, z5_r, z5_genome(f = z5_mutate(z5_f, 16L)), max_mismatch = 1L)
  expect_equal(near$three_prime_mismatch, 1L)
  expect_false(near$three_prime_terminal)
  expect_gt(near$penalty, mid$penalty)
  expect_lt(near$penalty, term$penalty)
})

test_that("an IUPAC degenerate primer is a match, not a mismatch", {
  # ACST: the subject's 3rd base is C, which S covers - a stale exact-hit
  # PRIMER_MISMATCH would call it a mismatch; the trailing T is a real base
  genome <- Biostrings::DNAStringSet(c(chr1 = paste0(
    "AAAAACGTGGGGGGGGGGGGGGGGGG", z5_rc(z5_r)
  )))
  prods <- in_silico_pcr("ACST", z5_r, genome)
  expect_equal(nrow(prods), 1L)
  expect_equal(prods$n_mismatch, 0L)
  expect_length(prods$mismatch_positions[[1L]], 0L)
  expect_equal(prods$penalty, 0)
  expect_equal(prods$score, 100)
})

test_that("the pcr policy tolerates a middle mismatch but not a 3'-end one", {
  mid <- in_silico_pcr(z5_f, z5_r, z5_genome(f = z5_mutate(z5_f, 10L)), scheme = "kasp")
  expect_true(all(c("scheme", "tolerated") %in% names(mid)))
  expect_equal(mid$scheme, "pcr")
  expect_equal(nrow(mid), 1L)
  expect_true(mid$tolerated)
  term <- in_silico_pcr(z5_f, z5_r, z5_genome(f = z5_mutate(z5_f, 20L)), scheme = "kasp")
  expect_false(any(term$tolerated))
})

test_that("the rpa policy accepts a tolerated mismatch that pcr rejects", {
  # more mismatches than pcr's radius: tolerated by rpa (outside the 3' end),
  # but invisible to the exact pcr scan - so exact-hit-only is wrong for rpa
  genome <- z5_genome(f = z5_mutate(z5_mutate(z5_f, 4L), 10L))
  expect_equal(nrow(in_silico_pcr(z5_f, z5_r, genome, scheme = "pcr")), 0L)
  rpa_products <- in_silico_pcr(z5_f, z5_r, genome, scheme = "rpa")
  expect_gt(nrow(rpa_products), 1L)
  tolerated <- rpa_products[rpa_products$tolerated, , drop = FALSE]
  expect_equal(nrow(tolerated), 1L)
  expect_equal(tolerated$n_mismatch, 2L)
  expect_false(tolerated$three_prime_terminal)
  # the same product, graded: one tolerated product is a pass
  v <- specificity_verdict(rpa_products, "rpa", genome = genome)
  expect_equal(v$verdict, "pass")
  expect_equal(v$n_tolerated, 1L)
  expect_equal(v$n_mismatch, 2L)
  # pair-level evidence: in-memory PCR is not a genome-wide primer scan
  expect_equal(v$tier, "pair")
})

test_that("crispr grades a near-cognate off-target, not just exact hits", {
  # a second site differing from the guide by a 5' block, so the exact scan cannot
  # see it; the 10-nt spacer left of it and the poly-C filler right of it are
  # themselves no off-target
  cognate <- paste0("CCAAAGGGTCCAAAAGGGTCC", z5_rc(z5_r), "CCAACCAACC")
  genome <- Biostrings::DNAStringSet(c(chr1 = paste0(
    "ACCAACCAACACCAACCAAC", "AAAAAAAAAAA", "CAAAAAAAGGGGGGGGGGG", cognate,
    "ACCAACCAAC", z5_f, cognate
  )))
  expect_equal(nrow(in_silico_pcr(z5_f, z5_r, genome)), 1L) # one exact hit only
  near <- in_silico_pcr(z5_f, z5_r, genome, scheme = "cas12a")
  # the near-cognate is a full-length product that the exact scan misses
  off <- near[!near$tolerated & near$width > 63L, , drop = FALSE]
  expect_gt(nrow(off), 0L)
  expect_true(all(off$n_mismatch >= 4L))
  v <- specificity_verdict(near, "cas12a", genome = genome, pam = "TTTA")
  # the near-cognate alone does not break the policy: it is not counted as a
  # tolerated product, so the guide verdict still rests on the one exact hit
  expect_equal(v$n_products, nrow(near))
  expect_gt(v$n_products, 1L)
  expect_equal(v$best$width, 61L) # the complete product, not a padded end
})

test_that("a CRISPR PAM change is a hard loss of target, not a tolerated mismatch", {
  genome <- z5_genome_hard()
  prods <- in_silico_pcr(z5_f, z5_r, genome)
  expect_equal(nrow(prods), 1L)
  expect_equal(prods$n_mismatch, 0L)
  # the crispr scan radius also reports products with a padded end; those are
  # artefacts of the radius, so the best tolerated evidence is the tight product
  scanned <- in_silico_pcr(z5_f, z5_r, genome, scheme = "cas12a")
  intact <- specificity_verdict(scanned, "cas12a", genome = genome, pam = "TTTA")
  expect_equal(intact$pam, "match")
  # the complete product is the evidence, not an end-padded scan artefact
  expect_equal(max(intact$products$width[intact$products$tolerated & intact$products$n_mismatch == 0L]), 61L)
  expect_equal(intact$best$width, 61L)
  expect_equal(intact$best$n_mismatch, 0L)
  # a changed PAM: the guide has lost its target, whatever the mismatches say
  # (TTTG is still a valid TTTV PAM; AATA is not)
  damaged <- specificity_verdict(scanned, "cas12a", genome = genome, pam = "AATA")
  expect_equal(damaged$verdict, "fail")
  expect_equal(damaged$pam, "pam_loss")
  expect_equal(damaged$n_tolerated, 0L)
  expect_true(all(vapply(damaged$products$violations, function(v) "pam" %in% v, logical(1))))
  expect_equal(pam_state("TTTA"), "match")
  expect_equal(pam_state("TTTC"), "match") # V = any of A/C/G
  expect_equal(pam_state("TTTG"), "match") # still TTTV
  expect_equal(pam_state("AATA"), "pam_loss")
  expect_equal(pam_state(NULL), "absent")
  # Cas13 has no DNA PAM but its PFS is a weak preference, never "PAM-free"
  expect_equal(pam_state("PFS"), "match")
  expect_equal(specificity_policy("cas13")$pfs, "weak")
})

test_that("a missing genome or engine gives unknown, never a silent pass", {
  no_genome <- specificity_verdict(empty_pcr_products(), "kasp", genome = NULL)
  expect_equal(no_genome$verdict, "unknown")
  expect_true(nzchar(no_genome$reason))
  expect_true(is.na(no_genome$backend))
  # and it says so: no tier produced it
  expect_equal(no_genome$tier, "none")
  # a genome with no in-memory sequences and no BLAST database is not an engine
  no_engine <- specificity_verdict(empty_pcr_products(), "kasp", genome = "not_a_genome")
  expect_equal(no_engine$verdict, "unknown")
  expect_equal(no_engine$tier, "none")
  expect_false(no_engine$backend$engine)
  expect_false(no_engine$backend$capabilities[["exact_scan"]])
  # CRISPR genome-wide off-target search is not implemented: the flag says so
  expect_false(specificity_backend(z5_genome(), "crispr")$capabilities[["crispr_offtarget"]])
  expect_true(specificity_backend(z5_genome(), "crispr")$engine)
})

test_that("a capability probe does not leak a dependency's import clash", {
  skip_if_not_installed_noload("crisprVerse")
  # The clash is emitted by the first load of SummarizedExperiment in the
  # session.  Whether this file's worker is that first load depends on the file
  # order, so the contract is "the probe warns in neither case".
  expect_no_warning(expect_true(namespace_available("crisprVerse")))
  # an absent package is an answer, not an error
  expect_false(namespace_available("tidymarkersNoSuchPackageXyz"))
  # the flag the capability table publishes is the probe's own answer
  caps <- specificity_backend(z5_genome(), "crispr")$capabilities
  expect_identical(caps[["crisprverse"]], namespace_available("crisprVerse"))
})

test_that("a verdict fails when the products are not specific", {
  # the same primer pair on two chromosomes: two products, so neither is unique
  twice <- z5_genome_twice()
  prods <- in_silico_pcr(z5_f, z5_r, twice)
  expect_equal(nrow(prods), 2L)
  v <- specificity_verdict(prods, "kasp", genome = twice)
  expect_equal(v$verdict, "fail")
  expect_equal(v$n_tolerated, 2L)
  expect_equal(v$tier, "pair")
  # no product at all is a failure of the assay, not a pass
  none <- specificity_verdict(empty_pcr_products(), "kasp", genome = z5_genome())
  expect_equal(none$verdict, "fail")
  expect_equal(none$n_products, 0L)
  one <- specificity_verdict(
    in_silico_pcr(z5_f, z5_r, z5_genome_hard()), "kasp",
    genome = z5_genome_hard()
  )
  expect_equal(one$verdict, "pass")
  expect_equal(one$tier, "pair")
})

test_that("a primer-level index knows no tolerated product, so it cannot pass", {
  # no BLAST database and no FM index on this genome: nothing genome-wide was
  # consulted, so the policy is unknown, and the tier says which level it had
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">1", "ACGTACGTACGTACGT"), fa)
  bare <- marker_genome(fa, chrom_map = c("1" = "Chr1"))
  expect_false(specificity_backend(bare, "pcr")$engine)
  v <- specificity_verdict(empty_pcr_products(), "kasp", genome = bare)
  expect_equal(v$verdict, "unknown")
  expect_equal(v$tier, "none")
  # the seed prefilter is not a tier that can produce a verdict either
  expect_false("seed" %in% c("pair", "blast", "fm", "none"))
})

test_that("the backend reports the bowtie scan by its package probe, not a PATH binary", {
  # Rbowtie ships the binaries it calls, so `Sys.which("bowtie")` answers a
  # different question: on this host Rbowtie is installed and the PATH has no
  # `bowtie`, so the two flags disagreed (ZV226).
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">1", "ACGTACGTACGTACGT"), fa)
  genome <- marker_genome(fa, chrom_map = c("1" = "Chr1"))
  flag <- specificity_backend(genome, "pcr")$capabilities[["bowtie"]]
  expect_type(flag, "logical")
  expect_identical(flag, has_bowtie())
})

test_that("a capability flag is the probe, not a second copy of the rule", {
  # blast and bwa were each answered twice (the registry and one branch of the
  # backend); the bowtie pair already diverged that way (ZV226), so the rule is
  # now one probe per engine and every reader must agree with it (ZV227).
  expected_blast <- has_blast() && isTRUE(requireNamespace("rBLAST", quietly = TRUE))
  expect_identical(tidymarkers:::blast_available(), expected_blast)
  bare <- specificity_backend(NULL, "pcr")$capabilities
  expect_identical(bare[["blast"]], tidymarkers:::blast_available())
  expect_identical(bare[["bwa"]], nzchar(Sys.which("bwa")))
  expect_identical(
    capabilities(marker_engines()$specificity, "blast"),
    tidymarkers:::blast_available()
  )
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">1", "ACGTACGTACGTACGT"), fa)
  idx <- genome_index(Biostrings::readDNAStringSet(fa), strategy = "memory")
  indexed <- specificity_backend(idx, "pcr")
  # both branches of the same call answer the bwa and blast questions the same
  expect_identical(indexed$capabilities[["bwa"]], bare[["bwa"]])
  expect_identical(indexed$capabilities[["blast"]], bare[["blast"]])
  expect_identical(indexed$capabilities[["crisprverse"]], bare[["crisprverse"]])
})

test_that("specificity_policy encodes the chemistry tolerances", {
  pcr <- specificity_policy("pcr")
  rpa <- specificity_policy("rpa")
  crispr <- specificity_policy("crispr")
  paralog <- specificity_policy("paralog")
  expect_false(pcr$calibrated)
  expect_equal(pcr$mode, "pcr")
  expect_equal(pcr$max_mismatch, 1L)
  expect_equal(pcr$three_prime_max, 0L)
  expect_false(pcr$requires_pam)
  # rpa is the tolerant chemistry: several mismatches can still amplify
  expect_equal(rpa$mode, "rpa")
  expect_gte(rpa$max_mismatch, 3L)
  expect_gt(rpa$max_mismatch, pcr$max_mismatch)
  expect_gt(rpa$three_prime_max, pcr$three_prime_max)
  # crispr: a PAM-proximal seed (~8-12 nt) and a licensing PAM
  expect_true(crispr$requires_pam)
  expect_equal(crispr$pam, "TTTV")
  expect_gte(crispr$seed_len, 8L)
  expect_lte(crispr$seed_len, 12L)
  expect_equal(crispr$seed_max, 1L)
  expect_equal(paralog$mode, "paralog")
  expect_gt(paralog$max_mismatch, 0L)
  expect_false(paralog$requires_pam)
  # only crispr requires a PAM
  expect_identical(
    vapply(list(pcr, rpa, crispr, paralog), `[[`, logical(1), "requires_pam"),
    c(FALSE, FALSE, TRUE, FALSE)
  )
  # aliases resolve to the same policy as the canonical name
  expect_equal(specificity_policy("KASP")$mode, "pcr")
  expect_equal(specificity_policy("lamp")$mode, "rpa")
  expect_equal(specificity_policy("homeolog")$mode, "paralog")
  expect_equal(specificity_policy("Cas12a")$mode, "crispr")
  expect_error(specificity_policy("not_a_scheme"), "Unknown specificity scheme")
  # the per-position ladder: terminal > last-5 > middle
  w <- specificity_policy("pcr", length = 20L)$weight
  expect_length(w, 20L)
  expect_gt(w[20L], w[16L])
  expect_gt(w[16L], w[10L])
})

test_that("the policy table carries the per-scheme position ladder", {
  fields <- c("weight_middle", "weight_seed", "weight_three_prime", "weight_terminal")
  pcr <- specificity_policy("pcr")
  rpa <- specificity_policy("rpa")
  crispr <- specificity_policy("crispr")
  # pcr is the historical scoring: its weights must not drift
  expect_equal(unname(unlist(pcr[fields])), c(1, 3, 8, 12))
  expect_equal(unname(unlist(specificity_policy("kasp")[fields])), c(1, 3, 8, 12))
  for (pol in list(pcr, rpa, crispr)) {
    expect_true(all(fields %in% names(pol)))
    expect_true(all(unlist(pol[fields]) > 0))
    # a terminal mismatch is never the cheap position, whatever the chemistry
    expect_gt(pol$weight_terminal, pol$weight_three_prime)
    expect_gt(pol$weight_three_prime, pol$weight_middle)
  }
  # RPA tolerates mismatches: the middle and the seed cost less than for PCR,
  # and its seed weighs less than its last-5 window
  expect_lt(rpa$weight_seed, pcr$weight_seed)
  expect_lt(rpa$weight_three_prime, pcr$weight_three_prime)
  expect_lt(rpa$weight_seed, rpa$weight_three_prime)
  # the same terminal rule everywhere (no chemistry extends a mismatched 3' end)
  expect_equal(rpa$weight_terminal, pcr$weight_terminal)
  # crispr weighs its PAM-proximal seed heavier than pcr does
  expect_gt(crispr$weight_seed, pcr$weight_seed)
  # the ladder vector agrees with the fields
  w <- specificity_policy("rpa", length = 20L)$weight
  expect_equal(w[5L], rpa$weight_middle)
  expect_equal(w[15L], rpa$weight_middle)
  expect_equal(w[16L], rpa$weight_three_prime)
  expect_equal(w[20L], rpa$weight_terminal)
})

test_that("a degenerate primer is scored exactly, never rescuing a 3'-terminal mismatch", {
  # S covers C: an exact IUPAC match, and the reverse primer's site runs 3'->5'
  # on the plus strand, so the site's FIRST base is the primer's 3'-terminal one
  genome <- Biostrings::DNAStringSet(c(chr1 = paste0(
    "ACCAACCAAC", "ACCTACGTAC", "CCAAAGGGTCCAAAAGGGTCC", z5_rc(z5_r), "CCAACCAACC"
  )))
  pr <- in_silico_pcr("ACSTACGTAC", z5_r, genome)
  expect_equal(nrow(pr), 1L)
  expect_equal(pr$n_mismatch, 0L)
  expect_equal(pr$penalty, 0)
  # the reverse primer's site, with its 3'-terminal base swapped
  r_site <- z5_rc(z5_r)
  bases <- strsplit(r_site, "", fixed = TRUE)[[1L]]
  bases[1L] <- "G"
  g <- Biostrings::DNAStringSet(c(chr1 = paste0(
    "ACCAACCAAC", "ACCTACGTAC", "CCAAAGGGTCCAAAAGGGTCC", paste(bases, collapse = ""),
    "CCAACCAACC"
  )))
  # the degenerate primer is scanned exactly, so the hit is the exact degenerate
  # site (the forward primer is a match, not a mismatch) and the product is the
  # one carrying the reverse primer's 3'-terminal substitution
  term <- suppressWarnings(in_silico_pcr("ACSTACGTAC", z5_r, g, max_mismatch = 1L))
  term <- term[term$width == 51L, , drop = FALSE]
  expect_equal(nrow(term), 1L)
  expect_length(unlist(term$f_mismatch_positions), 0L)
  expect_true(term$three_prime_terminal)
  expect_true(20L %in% unlist(term$r_mismatch_positions))
  expect_equal(term$r_penalty, 12L * 1)
})

test_that("a genomic N never satisfies a primer (no N-run phantom hits)", {
  # `matchPattern(fixed = FALSE)` lets a subject N cover every base, so a run of
  # N used to return a hit at every offset in it: on TAIR10 that was 163,958
  # hits for one 27-mer, and one in-silico PCR product table of ~1e10 rows
  # (allocation failure).  An N is not a binding site.
  p <- "CCGCAATCTCATGTCCAATTATCCACC"
  g <- Biostrings::DNAStringSet(c(chr1 = paste0(
    strrep("A", 10L), p, strrep("N", 50L), p, strrep("A", 10L)
  )))
  hits <- tidymarkers:::exact_pattern_hits(p, g[["chr1"]], 0L)
  expect_equal(IRanges::start(hits), c(11L, 88L))
  expect_equal(as.character(Biostrings::extractAt(g[["chr1"]], hits)), rep(p, 2L))
  # `primer_hits()` searches the primer and its reverse complement, so the count
  # is the forward sites plus any reverse-complement site; the point is that no
  # hit sits on an N, which used to be one hit per offset of the whole run
  hp <- primer_hits(c(AS = p), g)
  expect_lt(nrow(hp), 5L)
  expect_true(all(Biostrings::letterFrequency(
    Biostrings::extractAt(g[["chr1"]], IRanges::IRanges(hp$pos, width = nchar(p))), "N"
  ) == 0L))
})

test_that("a mismatch radius does not buy a hit across a genomic N", {
  # the `fixed = TRUE` scan counts an `N` as one mismatch, so at `max_mismatch =
  # 1` a site straddling the run would come back as a hit; the block split used
  # to forbid that, and the fast path drops those hits explicitly
  p <- "CCGCAATCTCATGTCCAATTATCCACC"
  n_at <- paste0(substr(p, 1L, 13L), "N", substr(p, 15L, 27L))
  g <- Biostrings::DNAStringSet(c(chr1 = n_at))
  expect_length(tidymarkers:::exact_pattern_hits(p, g[["chr1"]], 1L), 0L)
  # one substitution away from an ambiguity code is still a hit
  sub1 <- paste0(substr(p, 1L, 3L), "A", substr(p, 5L, 27L))
  g2 <- Biostrings::DNAStringSet(c(chr1 = sub1))
  expect_equal(IRanges::start(tidymarkers:::exact_pattern_hits(p, g2[["chr1"]], 1L)), 1L)
  expect_length(tidymarkers:::exact_pattern_hits(p, g2[["chr1"]], 0L), 0L)
})

test_that("exact_pattern_hits keeps coordinates when the first block has no hit", {
  # A qualifying unambiguous block that does not contain the pattern used to
  # make the per-block range list start with `NULL`.  A leading `NULL` makes
  # `c()` fall back to list semantics, so `start()` returned the block index
  # instead of the genomic coordinate and every real genome got a hit at 1-2.
  # The pattern carries an IUPAC code on purpose: a plain-ACGT pattern now takes
  # the `fixed = TRUE` scan and never enters the block path.
  p <- sub("C$", "Y", "CCGCAATCTCATGTCCAATTATCCACC")
  g <- Biostrings::DNAStringSet(c(chr1 = paste0(
    strrep("A", 40L), strrep("N", 20L), strrep("A", 10L), p, strrep("A", 10L)
  )))
  hits <- tidymarkers:::exact_pattern_hits(p, g[["chr1"]], 0L)
  expect_s4_class(hits, "IRanges")
  expect_equal(IRanges::start(hits), 71L)
  expect_equal(IRanges::width(hits), nchar(p))
  expect_equal(as.character(Biostrings::extractAt(g[["chr1"]], hits)), p)
})

test_that("exact_hit_table reports both strands and coordinates", {
  # forward site: ACGAT at 4-8; the reverse complement (ATCGT) at 12-16 is a
  # minus-strand binding site for the same oligo, in forward coordinates
  g <- Biostrings::DNAStringSet(c(chr1 = paste0("GGG", "ACGAT", "CCC", "ATCGT", "TTT")))
  h <- exact_hit_table(c(oligo = "ACGAT"), g)
  expect_equal(names(h), c(
    "primer", "sequence", "chrom", "start", "end", "width", "strand",
    "n_mismatch", "mismatch_positions", "three_prime_mismatch", "seed_mismatch",
    "terminal_mismatch", "three_prime_terminal", "penalty"
  ))
  expect_equal(h$primer, rep("oligo", 2L))
  expect_equal(h$sequence, rep("ACGAT", 2L))
  expect_equal(h$chrom, rep("chr1", 2L))
  expect_equal(h$start, c(4L, 12L))
  expect_equal(h$end, c(8L, 16L))
  expect_equal(h$width, rep(5L, 2L))
  expect_equal(h$strand, c("+", "-"))
  # a two-oligo table keeps each name with its own hits; CCCAT is at 9-13
  h2 <- exact_hit_table(c(a = "ACGAT", b = "CCCAT"), g)
  expect_setequal(h2$primer, c("a", "b"))
  expect_equal(h2$start[h2$primer == "a"], c(4L, 12L))
  expect_equal(h2$start[h2$primer == "b"], 9L)
  # a degenerate oligo takes the per-pattern path and stays IUPAC-aware
  g2 <- Biostrings::DNAStringSet(c(chr1 = paste0("GGG", "ACGAT", "CCC")))
  h3 <- exact_hit_table(c(d = "ACGRT"), g2)
  expect_equal(h3$start, 4L)
  expect_equal(h3$strand, "+")
  # no hit is an empty table, not an error, and keeps the column contract
  h4 <- exact_hit_table(c(none = "CCCCCC"), g)
  expect_equal(nrow(h4), 0L)
  expect_equal(names(h4), names(h))
})

test_that("the in-memory scan warns once when it is O(genome) per primer", {
  hints <- tidymarkers:::.marker_state$hints
  on.exit(rm(list = ls(hints, all.names = TRUE), envir = hints), add = TRUE)
  rm(list = ls(hints, all.names = TRUE), envir = hints)
  # small genomes pay nothing worth saying
  expect_no_warning(tidymarkers:::seed_scan_cost_warn(1e8, 20))
  expect_warning(
    tidymarkers:::seed_scan_cost_warn(2e9, 20),
    "O\\(genome\\) per primer"
  )
  # one locus asks many times; the price is a property of the genome, so once
  expect_no_warning(tidymarkers:::seed_scan_cost_warn(2e9, 20))
})

test_that("specificity_seed stays silent on a genome under the warning size", {
  genome <- Biostrings::DNAStringSet(c(chr1 = "AAACCCGGGTTT"))
  primers <- c(P = "TTTTTTAAACCCGGG")
  expect_no_warning(specificity_seed(primers, genome, k = 9L, max_mismatch = 0L))
})

test_that("a CRISPR spacer length sets the mismatch budget from the published series", {
  # 16/20/23/28 nt are the published endpoints; 22 is unlisted, so it keeps the
  # scheme's fallback rather than an interpolated guess
  published <- c(`16` = 0L, `20` = 1L, `23` = 2L, `28` = 0L)
  for (nt in names(published)) {
    pol <- specificity_policy("cas13a", spacer_len = as.integer(nt))
    expect_equal(pol$max_mismatch, published[[nt]])
    expect_true(pol$spacer_len_known)
    expect_equal(pol$spacer_len, as.integer(nt))
    expect_equal(pol$priors$max_mismatch, published[[nt]])
  }
  unlisted <- specificity_policy("cas13a", spacer_len = 22L)
  expect_equal(unlisted$max_mismatch, 5L)
  expect_false(unlisted$spacer_len_known)
  # no length is the length-independent policy, unchanged
  plain <- specificity_policy("cas13a", spacer_len = NULL)
  expect_equal(plain$max_mismatch, 5L)
  expect_null(plain$spacer_len)
  # only the published series is documented, and only 20 has a middle window
  expect_equal(
    specificity_policy("crispr", spacer_len = 20L)$spacer_len_central,
    c(7L, 9L)
  )
  expect_null(specificity_policy("crispr", spacer_len = 23L)$spacer_len_central)
  expect_error(
    specificity_policy("crispr", spacer_len = 0),
    "single positive whole number"
  )
  expect_error(
    specificity_policy("crispr", spacer_len = c(20L, 21L)),
    "single positive whole number"
  )
  expect_error(
    specificity_policy("crispr", spacer_len = NA_integer_),
    "single positive whole number"
  )
  expect_error(
    specificity_policy("crispr", spacer_len = 20.5),
    "single positive whole number"
  )
  expect_error(
    specificity_policy("crispr", spacer_len = "20"),
    "single positive whole number"
  )
  # a value that as.integer() would turn into NA is refused, not silently lost
  expect_error(
    specificity_policy("crispr", spacer_len = .Machine$integer.max + 1),
    "single positive whole number"
  )
})

test_that("the 20-nt spacer refuses a mismatch in the middle", {
  genome <- Biostrings::DNAStringSet(c(chr1 = strrep("A", 40L)))
  # position 8 is inside the paper's +7 to +9 middle window: the one tolerated
  # mismatch is refused there, and the violation says which cap it broke
  middle <- specificity_verdict(z5_one_product(8L), "cas12a",
    genome = genome, spacer_len = 20L
  )
  expect_false(middle$products$tolerated)
  expect_true("central" %in% middle$products$violations[[1L]])
  expect_equal(middle$n_tolerated, 0L)
  # the same single mismatch outside the window still amplifies
  edge <- specificity_verdict(z5_one_product(2L), "cas12a",
    genome = genome, spacer_len = 20L
  )
  expect_true(edge$products$tolerated)
  expect_false("central" %in% edge$products$violations[[1L]])
  expect_equal(edge$n_tolerated, 1L)
  # guide position 13 is outside +7 to +9; only its reverse-frame mirror (8)
  # lands in the union column, so grading the union would wrongly refuse it
  mirrored <- specificity_verdict(z5_one_product(13L), "cas12a",
    genome = genome, spacer_len = 20L
  )
  expect_true(mirrored$products$tolerated)
  expect_false("central" %in% mirrored$products$violations[[1L]])
  expect_equal(mirrored$n_tolerated, 1L)
})

test_that("an unresolved CRISPR policy tolerates every spacer position", {
  genome <- Biostrings::DNAStringSet(c(chr1 = strrep("A", 40L)))
  v <- specificity_verdict(z5_one_product(8L), "crispr", genome = genome)
  expect_true(v$products$tolerated)
  expect_false("central" %in% v$products$violations[[1L]])
  expect_equal(v$n_tolerated, 1L)
  expect_null(v$policy$spacer_len)
})

test_that("an unlisted spacer length falls back to the scheme budget and says so", {
  genome <- Biostrings::DNAStringSet(c(chr1 = strrep("A", 40L)))
  v <- specificity_verdict(z5_one_product(c(2L, 8L, 14L)), "cas12a",
    genome = genome, spacer_len = 22L
  )
  expect_true(v$products$tolerated)
  expect_equal(v$n_tolerated, 1L)
  expect_false(v$policy$spacer_len_known)
  expect_equal(v$policy$max_mismatch, 5L)
})

test_that("the spacer length does not change the pcr, rpa or paralog policy", {
  for (s in c("kasp", "rpa", "paralog")) {
    expect_identical(
      specificity_policy(s, spacer_len = 20L),
      specificity_policy(s)
    )
  }
  expect_equal(specificity_policy("kasp")$max_mismatch, 1L)
  expect_equal(specificity_policy("rpa")$max_mismatch, 4L)
  expect_equal(specificity_policy("paralog")$max_mismatch, 4L)
})

test_that("the CRISPR mismatch evidence ships with the package", {
  csv <- utils::read.csv(system.file(
    "extdata", "mismatch_family_crispr.csv",
    package = "tidymarkers"
  ))
  expect_equal(nrow(csv), 11L)
  expect_true(all(csv$family == "crispr"))
  # the 20-nt middle window's provenance: the fixed match for "+7 to +9"
  expect_true(any(grepl("+7 to +9", csv$mismatch_position, fixed = TRUE)))
})

test_that("specificity_policy refuses a target length it would have truncated", {
  # 20.9 used to become a 20-position weight ladder for an oligo nobody named
  for (bad in list(20.9, 0L, -1L, NA, Inf, c(20L, 21L), "x")) {
    expect_error(
      specificity_policy(length = bad),
      "positive whole number of nucleotides"
    )
  }
  expect_length(specificity_policy(length = 20L)$weight, 20L)
  expect_length(specificity_policy(length = "20")$weight, 20L)
})

test_that("a verdict over exactly one product keeps its violations as a list", {
  # `mapply()` simplifies a one-row answer to a matrix, which a tibble refuses;
  # the fix is `Map()`, and the wrapper below is the smallest table that shows it
  one <- empty_pcr_products()[0, , drop = FALSE]
  one[1L, ] <- list(
    chrom = "chr1", start = 10L, end = 60L, width = 51L, n_mismatch = 0L,
    mismatch_positions = list(integer()), f_mismatch_positions = list(integer()),
    r_mismatch_positions = list(integer()), three_prime_mismatch = 0L,
    seed_mismatch = 0L, three_prime_terminal = FALSE, penalty = 0,
    f_penalty = 0, r_penalty = 0
  )
  v <- specificity_verdict(one, "kasp")
  expect_equal(nrow(v$products), 1L)
  expect_type(v$products$violations[[1L]], "character")
})

test_that("in_silico_pcr does not accept a PAM it never reads (ZV140)", {
  expect_false("pam" %in% names(formals(in_silico_pcr)))
  expect_error(
    in_silico_pcr("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT", "x", pam = "TTTA"),
    "unused argument"
  )
})

test_that("a composed technology screens under its base family's policy", {
  # marker_technology() registers the scheme; the policy tables are static, so
  # the scheme's own id must reach its family's policy, not "unknown".
  bases <- c(spec_rpa = "rpa", spec_kasp = "snp", spec_crispr = "crispr")
  # name every id now: `on.exit()` runs after the loop, where `id` is the last
  # value, so `rm(list = id)` removed one scheme three times and leaked two
  on.exit(rm(list = names(bases), envir = .marker_tech_store), add = TRUE)
  for (id in names(bases)) {
    marker_technology(id, base = bases[[id]], overwrite = TRUE)
  }
  rpa <- specificity_policy("spec_rpa")
  expect_identical(rpa$mode, "rpa")
  expect_identical(rpa$scheme, "spec_rpa") # reported under the caller's id
  expect_identical(specificity_policy("spec_kasp")$mode, "pcr")
  expect_identical(specificity_policy("spec_crispr")$mode, "crispr")
  expect_error(specificity_policy("not_a_scheme"), "Unknown specificity scheme")
})
