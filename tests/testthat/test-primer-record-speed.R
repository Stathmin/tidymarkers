# =============================================================================
#  T17: the primer record is computed once; palindrome reads has_palindrome
# =============================================================================
#  primer_palindrome() used primer_record_one() (thermo + dimer + second
#  primer_tm) only to read $palindrome; the record called primer_tm twice; and
#  the 20000-entry cache evicted with ls(). Tests pin the values, the direct
#  palindrome call and the oldest-first eviction.

test_that("primer_record fields are unchanged", {
  seqs <- c("GAAGGTGACCAAGTTCATGCT", "ACGTACGTACGTACGTACGTAC")
  rec <- primer_record(seqs)
  expect_equal(rec$tm, primer_tm(seqs, conditions = reaction_conditions()))
  expect_equal(rec$gc, gc_frac(seqs))
  expect_equal(rec$palindrome, has_palindrome(seqs))
  expect_equal(rec$hairpin_dg, primer_thermo(seqs)$hairpin_dg)
  expect_equal(rec$terminal_dg, primer_thermo(seqs)$terminal_dg)
})

test_that("primer_palindrome does not build the whole primer record", {
  testthat::local_mocked_bindings(
    primer_record_one = function(...) stop("primer_record_one called"),
    .package = "tidymarkers"
  )
  seqs <- c("GAAGGTGACCAAGTTCATGCT", "GGGGCCCCGGGGCCCCAAAA")
  expect_equal(tidymarkers:::primer_palindrome(seqs), has_palindrome(seqs))
})

test_that("the primer record cache evicts oldest-first through cache_put", {
  old_primers <- .marker_state$primers
  old_keys <- .marker_state$primer_keys
  had_keys <- exists("primer_keys", envir = .marker_state, inherits = FALSE)
  on.exit({
    .marker_state$primers <- old_primers
    if (had_keys) .marker_state$primer_keys <- old_keys else rm("primer_keys", envir = .marker_state)
  })
  .marker_state$primers <- new.env(parent = emptyenv())
  .marker_state$primer_keys <- new.env(parent = emptyenv())
  for (i in seq_len(20000L)) {
    assign(paste0("k", i), list(sequence = "x"), envir = .marker_state$primers)
  }
  .marker_state$primer_keys$v <- paste0("k", seq_len(20000L))
  rec <- tidymarkers:::primer_record_one("GAAGGTGACCAAGTTCATGCT", reaction_conditions())
  new_key <- paste("GAAGGTGACCAAGTTCATGCT", tidymarkers:::primer_conditions_key(reaction_conditions()), sep = "\r")
  expect_true(exists(new_key, envir = .marker_state$primers, inherits = FALSE))
  expect_false(exists("k1", envir = .marker_state$primers, inherits = FALSE))
  expect_true(exists("k20000", envir = .marker_state$primers, inherits = FALSE))
  # FIFO order vector ends with the new key
  expect_identical(tail(.marker_state$primer_keys$v, 1L), new_key)
})
