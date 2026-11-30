# An oligo or a genome fragment is the same molecule in either case.
#
# Each ADR in this family repaired ONE boundary that compared case and silently
# answered "not there" or "cannot be judged": a run/SSR screen (0122), an
# allele column that decided whether a row existed at all (0123), the boundary to
# TmCalculator (0124).  Because every genome reader hands out upper case, no
# end-to-end test noticed any of them.  This file asks the exported predicates
# directly, so a new boundary that reads case fails here instead of in a design.

case_pair <- function(seq) c(toupper(seq), tolower(seq))

test_that("the sequence predicates answer the same for both spellings", {
  s <- case_pair("ACGTTGCAACGTTGCAACGT")
  expect_equal(gc_frac(s[1]), gc_frac(s[2]))
  expect_equal(has_run(s[1]), has_run(s[2]))
  expect_equal(has_repeat("ACACAC"), has_repeat("acacac"))
  expect_true(has_repeat("acacac"))
  expect_false(has_repeat("acgtacgt"))
  expect_equal(nchar(find_palindromes(s[1])), nchar(find_palindromes(s[2])))
  expect_equal(check_oligo_seq(s[1]), check_oligo_seq(s[2]))
  expect_equal(normalise_allele(s[1]), normalise_allele(s[2]))
})

test_that("repeat units are found in either spelling", {
  # find_repeats() returns the unit as it was matched, so the two spellings
  # differ in case only -- the count and the length must not (ADR 0122).
  upper <- find_repeats("ACGACACACACGT")
  lower <- find_repeats("acgacacacacgt")
  expect_equal(length(upper), length(lower))
  expect_equal(unlist(lapply(upper, nchar)), unlist(lapply(lower, nchar)))
  expect_equal(toupper(lower[[1L]]), upper[[1L]])
})

test_that("the thermodynamic paths answer the same for both spellings", {
  s <- case_pair("ACGTTGCAACGTTGCAACGT")
  expect_equal(primer_tm(s[1]), primer_tm(s[2]))
  expect_equal(hairpin_dg_thermo(s[1]), hairpin_dg_thermo(s[2]))
  expect_equal(duplex_dg_thermo(s[1], s[1]), duplex_dg_thermo(s[2], s[2]))
})

test_that("a screen over a soft-masked sequence finds the same targets", {
  # the readers mask the difference upstream, which is why only a direct call
  # to a predicate caught it (ADR 0122)
  seq <- "ACGTTGCAACACACACACGTTGCA"
  expect_identical(has_repeat(seq), has_repeat(tolower(seq)))
})

test_that("a lower-case primer gets the same mismatch profile", {
  # exact_hit_table() is the exported scan boundary; its profiler keyed the
  # pattern against the upper-case IUPAC table, so every lower-case code was
  # `NA` and read as "no mismatch" -- a near hit came back perfect (ADR 0203).
  genome <- Biostrings::DNAStringSet(c(chr1 = "TTTTACGTAAAATTTTACGAATTTT"))
  upper <- exact_hit_table("ACGT", genome, max_mismatch = 1L)
  lower <- exact_hit_table("acgt", genome, max_mismatch = 1L)
  expect_equal(nrow(upper), nrow(lower))
  expect_equal(sort(upper$n_mismatch), sort(lower$n_mismatch))
  expect_equal(sort(upper$penalty), sort(lower$penalty))
  near <- lower[lower$start == 17L & lower$strand == "+", ]
  expect_equal(near$n_mismatch, 1L)
  expect_gt(near$penalty, 0)
})
