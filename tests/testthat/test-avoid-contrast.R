# ADR 0228: discrimination is a contrast over an avoid set, not one ref/alt pair.
# An avoid allele under the AS primer's footprint is an off template: either the
# margin drops below the gate or the candidate is gone.  A variant outside the
# footprint changes no product and must not be read as "binds equally".

test_that("an avoid allele inside the AS footprint is scored, one outside is not", {
  skip_if_no_oligoarrayaux()
  fa <- system.file("extdata", "example_region.fa", package = "tidymarkers")
  # the in-memory set is the fixture path the other design tests use; an indexed
  # marker_genome would need a bowtie/BLAST build for a 8 kb file
  genome <- tidymarkers:::read_genome_fasta(fa, build = "TEST1")
  loci <- tibble::tibble(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")

  solve <- function(avoid = NULL) {
    plan <- marker_plan(genome) + marker_targets(loci) + marker_tech(schemes = "kasp")
    if (!is.null(avoid)) {
      plan <- plan + marker_context(avoid = avoid)
    }
    marker_solve(plan, flank = 150L, strands = "+", cores = 1L, progress = FALSE)
  }
  disc <- function(run) {
    m <- run$report$marker[[1]]
    if (is.null(m)) NA_real_ else m$efficiency$discrimination[[1L]]
  }

  plain <- solve()
  expect_false(is.na(disc(plain)))

  far <- tibble::tibble(
    haplotype = "far", freq = NA_real_, chrom = "Chr4",
    pos = 2844L - 120L, ref = "A", alt = "G"
  )
  expect_equal(disc(solve(far)), disc(plain), tolerance = 1e-6)

  # a second copy carrying the target base at the target site: the ALT arm
  # binds it as well as its own template, so the margin is zero, not "1.0"
  inside <- tibble::tibble(
    haplotype = "paralog", freq = NA_real_, chrom = "Chr4",
    pos = 2844L, ref = "T", alt = "C"
  )
  near <- solve(inside)
  d <- disc(near)
  expect_true(is.na(d) || d <= 0)
})
