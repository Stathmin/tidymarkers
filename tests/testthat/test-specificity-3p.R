# ---------------------------------------------------------------------------
# Y3.3: 3'-end-aware off-target grading (offtarget_profile + exact_hit_table
# profile columns).  One primer, three plus-strand sites laid out with 10-nt
# A-flanks and a 10-nt spacer between sites, so the sites start at 11 (exact),
# 52 (3'-terminal T->A) and 93 (inner pos-10 C->G).

p <- "GAAGGTGACCAAGTTCATGCT" # 21 nt, terminal base T
term <- paste0(substr(p, 1L, 20L), "A") # 3'-terminal T->A
inner <- paste0(substr(p, 1L, 9L), "G", substr(p, 11L, 21L)) # pos 10 C->G
g <- Biostrings::DNAStringSet(c(chr1 = paste0(
  strrep("A", 10L), p, strrep("A", 10L),
  strrep("A", 10L), term, strrep("A", 10L),
  strrep("A", 10L), inner, strrep("A", 10L)
)))

profile_cols <- c(
  "n_mismatch", "mismatch_positions", "three_prime_mismatch", "seed_mismatch",
  "terminal_mismatch", "three_prime_terminal", "penalty"
)
hit_cols <- c(
  "primer", "sequence", "chrom", "start", "end", "width", "strand", profile_cols
)

test_that("exact_hit_table carries the seven profile fields", {
  h <- exact_hit_table(p, g)
  expect_equal(names(h), hit_cols)
  expect_equal(h$n_mismatch, 0L)
  expect_equal(h$penalty, 0)
})

test_that("a scan with no hit still returns every documented column (ADR 0140)", {
  absent <- strrep("C", nchar(p))
  g_absent <- Biostrings::DNAStringSet(c(chr1 = strrep("A", 200L)))

  h <- primer_hit_table(absent, g_absent, 0L, "kasp")
  expect_equal(nrow(h), 0L)
  expect_equal(
    names(h),
    c("chrom", "start", "end", profile_cols)
  )
  expect_type(h$penalty, "double")

  # the batch half restates the same schema
  h2 <- primer_hit_table_from_hits(absent, list(chr1 = IRanges::IRanges()), g_absent, 0L, "kasp")
  expect_equal(names(h2), names(h))
})

test_that("offtarget_profile grades an exact, a 3'-terminal and an inner miss", {
  hits <- exact_hit_table(c(AS = p), g, max_mismatch = 1L)
  h <- offtarget_profile(hits, c(AS = p), g)
  expect_equal(nrow(h), 3L)
  expect_true(all(h$strand == "+"))
  expect_equal(h$start, c(11L, 52L, 93L))

  exact <- h[h$start == 11L, , drop = FALSE]
  expect_equal(exact$n_mismatch, 0L)
  expect_true(exact$tolerated)

  term_row <- h[h$start == 52L, , drop = FALSE]
  expect_true(term_row$three_prime_terminal)
  expect_equal(term_row$three_prime_mismatch, 1L)
  expect_equal(term_row$mismatch_positions[[1L]], 21L)
  expect_false(term_row$tolerated)

  inner_row <- h[h$start == 93L, , drop = FALSE]
  expect_equal(inner_row$n_mismatch, 1L)
  expect_equal(inner_row$three_prime_mismatch, 0L)
  expect_false(inner_row$three_prime_terminal)
  expect_equal(inner_row$mismatch_positions[[1L]], 10L)
  expect_true(inner_row$tolerated)
})

test_that("a minus-strand 3'-terminal miss is mirrored into the primer's frame", {
  g_minus <- Biostrings::DNAStringSet(c(chr1 = paste0(
    strrep("A", 10L),
    as.character(Biostrings::reverseComplement(Biostrings::DNAString(term))),
    strrep("A", 10L)
  )))
  h <- offtarget_profile(
    exact_hit_table(c(AS = p), g_minus, max_mismatch = 1L), c(AS = p), g_minus
  )
  expect_equal(nrow(h), 1L)
  expect_equal(h$strand, "-")
  expect_true(h$three_prime_terminal)
  expect_equal(h$mismatch_positions[[1L]], 21L)
})

test_that("offtarget_profile derives the primers from the hit table", {
  hits <- exact_hit_table(c(AS = p), g, max_mismatch = 1L)
  explicit <- offtarget_profile(hits, c(AS = p), g)
  derived <- offtarget_profile(hits, genome = g)
  expect_identical(derived, explicit)
  # a table from an external aligner has no `sequence` column: the explicit
  # argument is still required there
  expect_error(
    offtarget_profile(hits[, setdiff(names(hits), "sequence")], genome = g),
    "no `sequence` column"
  )
})

test_that("offtarget_profile keeps the column contract on zero rows", {
  hits <- exact_hit_table(c(AS = p), g, max_mismatch = 1L)
  h <- offtarget_profile(hits, c(AS = p), g)
  h0 <- offtarget_profile(h[0, ], c(AS = p), g)
  expect_equal(nrow(h0), 0L)
  expect_equal(names(h0), names(h))
})

test_that("offtarget_profile rejects an unknown primer and a width mismatch", {
  hits <- exact_hit_table(c(AS = p), g)
  expect_error(
    offtarget_profile(hits, c(OTHER = p), g),
    "must be a name in `primers`"
  )
  bad <- hits
  bad$end <- bad$end + 1L
  expect_error(
    offtarget_profile(bad, c(AS = p), g),
    "gapless equal-width"
  )
})

test_that("offtarget_profile refuses a hit bound that is not whole", {
  hits <- exact_hit_table(c(AS = p), g)
  hits$end <- hits$end + 0.5
  expect_error(
    offtarget_profile(hits, c(AS = p), g),
    "hits\\$end"
  )
  hits <- exact_hit_table(c(AS = p), g)
  hits$start <- hits$start + 0.5
  expect_error(
    offtarget_profile(hits, c(AS = p), g),
    "hits\\$start"
  )
})

test_that("an inner miss is tolerated, a 3'-terminal one never is", {
  hits <- exact_hit_table(c(AS = p), g, max_mismatch = 1L)
  for (scheme in c("pcr", "paralog")) {
    h <- offtarget_profile(hits, c(AS = p), g, scheme = scheme)
    expect_true(h$tolerated[h$start == 93L])
    expect_false(h$tolerated[h$start == 52L])
  }
})

test_that("a hit in a clean block scores real bases when the genome has an N run", {
  # `exact_pattern_hits()` returns an `XStringViews` on the no-N path and a plain
  # `IRanges` on the N path, so the footprint has to come from the subject;
  # reading it off the aligner object scored the "start-end" string instead.
  fill <- strrep("G", 12L)
  g_clean <- Biostrings::DNAStringSet(c(chr1 = paste0(fill, "ACGAT", fill, "ACGAG", fill)))
  g_n <- Biostrings::DNAStringSet(c(
    chr1 = paste0(fill, strrep("N", 10L), "ACGAT", fill, "ACGAG", fill)
  ))
  h_clean <- exact_hit_table(c(AS = "ACGAT"), g_clean)
  h_n <- exact_hit_table(c(AS = "ACGAT"), g_n)
  expect_equal(h_n$n_mismatch, 0L)
  expect_false(h_n$three_prime_terminal)
  expect_equal(h_n$penalty, 0)
  expect_equal(h_n[profile_cols], h_clean[profile_cols])

  # An exact hit scores zero on the aligner string too (its characters all read
  # as `N`), so pin a 3'-terminal miss as well: both paths must report it, the
  # N-path hit just shifted by the run.
  r_clean <- primer_hit_table("ACGAT", g_clean, 1L, "pcr", side = "f")
  r_n <- primer_hit_table("ACGAT", g_n, 1L, "pcr", side = "f")
  expect_equal(nrow(r_n), 2L)
  expect_equal(r_n$mismatch_positions[[2L]], 5L)
  expect_true(r_n$three_prime_terminal[[2L]])
  expect_gt(r_n$penalty[[2L]], 0)
  expect_equal(r_n[profile_cols], r_clean[profile_cols])
})

test_that("exact_hit_table with no hits keeps the full column contract", {
  none <- exact_hit_table(c(none = "CCCCCC"), g)
  expect_equal(nrow(none), 0L)
  expect_equal(names(none), hit_cols)
})

test_that("offtarget_profile names its seed length before the weights", {
  hits <- exact_hit_table(c(AS = p), g, max_mismatch = 1L)
  # Inf seeded the whole primer, -1 grew the weight vector past the oligo and a
  # fraction was truncated; NA is the documented policy sentinel
  for (bad in list(0.5, 20.9, Inf, -1L, c(5L, 6L), "5")) {
    expect_error(offtarget_profile(hits, c(AS = p), g, seed_len = bad), "`seed_len`")
  }
  expect_equal(
    offtarget_profile(hits, c(AS = p), g, seed_len = 5L),
    offtarget_profile(hits, c(AS = p), g, seed_len = 5)
  )
  expect_equal(
    offtarget_profile(hits, c(AS = p), g),
    offtarget_profile(hits, c(AS = p), g, seed_len = NA_integer_)
  )
})
