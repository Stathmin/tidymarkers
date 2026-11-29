# Invariants for the KASP core: the SNP must land on the 3'-terminal base, and
# the DECIPHER "target" must be the reverse complement of the primer.  A silent
# swap here would invert the discrimination metric, so it is tested explicitly.

W <- Biostrings::DNAString(paste(rep("ACGT", 19L), collapse = "")) # 76 bp
SNP_I <- 30L

seg_with_allele <- function(L, strand, allele) {
  seg <- as.character(as_window(W, SNP_I, L, strand))
  idx <- if (identical(strand, "+")) L else 1L
  substr(seg, idx, idx) <- allele
  Biostrings::DNAString(seg)
}

test_that("make_as_primer puts the requested allele at the 3' end on both strands", {
  L <- 22L
  for (st in c("+", "-")) {
    for (allele in c("A", "C")) {
      p <- make_as_primer(W, SNP_I, L, allele, strand = st)
      # "+": the primer carries the plus-strand base itself;
      # "-": the primer binds the plus strand, so its 3' base is complementary.
      expect_equal(nchar(p), L)
      expect_equal(
        substr(p, L, L),
        if (identical(st, "+")) {
          allele
        } else {
          as.character(Biostrings::complement(Biostrings::DNAString(allele)))
        }
      )
    }
  }
})

test_that("make_as_primer writes the allele upper-case on both strands", {
  # the "+" path pasted the caller's spelling and never built a DNAString, so an
  # ALT given as `c` was ordered as a lower-case base; the "-" path answered
  # upper through reverseComplement(). Measured: 21 of 42 ALT primers built by
  # design_as_primers() carried a lower-case base (ZV219, ADR 0162).
  for (st in c("+", "-")) {
    expect_identical(make_as_primer(W, SNP_I, 22L, "c", strand = st), make_as_primer(W, SNP_I, 22L, "C", strand = st))
    expect_false(grepl("[a-z]", make_as_primer(W, SNP_I, 22L, "c", strand = st)))
  }
  # a substitution block is the same base(s) in either case
  expect_identical(make_as_primer(W, SNP_I, 22L, "cA", strand = "+"), make_as_primer(W, SNP_I, 22L, "CA", strand = "+"))
})

test_that("the DECIPHER target is the reverse complement of the primer (no stabiliser)", {
  L <- 21L
  for (st in c("+", "-")) {
    for (allele in c("A", "C", "G")) {
      p <- make_as_primer(W, SNP_I, L, allele, strand = st)
      tgt <- as.character(as_target(seg_with_allele(L, st, allele), st))
      expect_equal(as.character(Biostrings::reverseComplement(Biostrings::DNAString(p))), tgt)
    }
  }
})

test_that("stabilising mismatch replaces the intended base but keeps the 3' allele", {
  L <- 24L
  p0 <- make_as_primer(W, SNP_I, L, "A", strand = "+")
  b0 <- substr(p0, L - 3L + 1L, L - 3L + 1L)
  alt <- setdiff(c("A", "C", "G", "T"), b0)[1L]
  p1 <- make_as_primer(W, SNP_I, L, "A", strand = "+", stab_at = 3L, stab_base = alt)
  expect_equal(nchar(p1), L)
  expect_equal(substr(p1, L - 3L + 1L, L - 3L + 1L), alt)
  expect_equal(substr(p1, L, L), "A")
})

test_that("a fractional or out-of-primer stabilising mismatch is refused before the grid", {
  # `substr()` truncated 2.9 to the third base while the row recorded 2.9 and
  # the policy read `as.integer(2.9)` = 2 (-2); 0.5 replaced the 3'-terminal
  # allele base; 23 on a 22 nt primer prepended one base instead of replacing
  # one (ADR 0054).  None of these may reach the grid.
  common <- list(window = W, v_start = SNP_I, ref = "A", alt = "G", strands = "+")
  call <- function(...) do.call(design_as_primers, c(common, list(...)))
  expect_error(call(lengths = 22L, stab_ats = 2.9), "positive whole numbers")
  expect_error(call(lengths = 22L, stab_ats = 0.5), "positive whole numbers")
  expect_error(call(lengths = 22L, stab_ats = Inf), "positive whole numbers")
  expect_error(call(lengths = 22L, stab_ats = 23L), "inside every primer")
  expect_error(call(lengths = 22.9, stab_ats = NA), "whole numbers of nucleotides")
  expect_error(call(lengths = Inf, stab_ats = NA), "whole numbers of nucleotides")
})

test_that("the AS-primer geometry names whole positions before the window", {
  # IRanges truncated a fractional v_start and variant_offset: 30.9 built the
  # primer for 30, and 1.9 moved the ALT block while the anchor stayed at 1, so
  # the reported geometry and the molecule disagreed; a bad linked offset
  # reached Biostrings' own "off-limits" error (ADR 0059)
  call <- function(...) design_as_primers(W, SNP_I, ref = "A", alt = "G", strands = "+", ...)
  expect_error(
    design_as_primers(W, 30.9, ref = "A", alt = "G", strands = "+"),
    "`v_start` must be one positive whole number"
  )
  expect_error(call(variant_offset = 1.9), "`variant_offset` must be one non-negative whole number")
  expect_error(call(variant_offset = Inf), "one non-negative whole number")
  linked <- function(offset) tibble::tibble(offset = offset, alt = "C")
  expect_error(call(linked = linked(20.9)), "`linked\\$offset` must name whole positions")
  expect_error(call(linked = linked(NA)), "whole positions")
  expect_error(call(linked = linked(0L)), "whole positions")
  expect_error(call(linked = linked(77L)), "inside `window`")
})

test_that("several ALTs are scored conservatively and carry a degenerate code", {
  skip_if_no_oligoarrayaux()
  wm <- Biostrings::DNAString(bseq(300L, 5L))
  v <- 150L
  ref <- as.character(Biostrings::subseq(wm, v, v))
  alts <- setdiff(c("A", "C", "G", "T"), ref)[1:2]
  multi <- design_as_primers(wm, v,
    ref = ref, alt = alts, lengths = 20:21, stab_ats = NA, strands = "+"
  )
  one <- design_as_primers(wm, v,
    ref = ref, alt = alts[1], lengths = 20:21, stab_ats = NA, strands = "+"
  )
  expect_gt(nrow(multi), 0L)
  expect_s3_class(multi, "primer_candidates")
  # the primer is the length the row names, so `as_length` is not a lie
  expect_true(all(nchar(multi$ref_primer) == multi$as_length))
  expect_s3_class(dplyr::filter(multi, .data$as_length == 20L), "primer_candidates")
  # min-on / max-off over the ALTs is never more optimistic than a single ALT
  m <- multi$discrimination[order(multi$as_length)]
  o <- one$discrimination[order(one$as_length)]
  expect_true(all(m <= o + 1e-9))
  # the degenerate consensus carries the IUPAC code at the 3'-terminal block
  code <- iupac_code(alts)
  last <- nchar(multi$alt_degen)
  expect_true(all(substr(multi$alt_degen, last, last) == code))
  # a single ALT is unchanged: no degeneracy
  expect_equal(one$alt_degen, one$alt_primer)
})

test_that("a multi-allelic SNP is designed as one degenerate ALT primer", {
  skip_if_no_oligoarrayaux()
  withr::local_envvar(LANGUAGE = "en")
  wm <- Biostrings::DNAString(bseq(600L, 2L))
  genome <- Biostrings::DNAStringSet(c(Chr1 = wm))
  ref <- as.character(Biostrings::subseq(wm, 200L, 200L))
  others <- setdiff(c("A", "C", "G", "T"), ref)
  alts <- others[1:2]
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 200L, ref = ref, alt = alts[1], alt2 = alts[2]
  )
  a <- suppressWarnings(assemble_kasp_assay(genome, snp, flank = 150L, cores = 1L))
  expect_false(inherits(a, "marker_doomed"))
  expect_equal(a$site$class[1], "degenerate")
  expect_equal(a$site$code[1], iupac_code(alts))
  # the ordered AS-alt oligo is the degenerate consensus (IUPAC 3' base)...
  last <- nchar(a$assay$as_alt_degen[1])
  expect_equal(substr(a$assay$as_alt_degen[1], last, last), a$site$code[1])
  # ...while the internal (concrete) AS-alt keeps a real base, so the
  # specificity/thermo machinery never sees an IUPAC letter
  last_c <- nchar(a$assay$as_alt[1])
  expect_true(substr(a$assay$as_alt[1], last_c, last_c) %in% alts)
  # export carries the degenerate oligo, not the concrete member
  tbl <- marker_primer_table(a, list(symbol = "X"))
  expect_equal(tbl$seq_no_tail[tbl$oligo_id == "AS2_HEX"], a$assay$as_alt_degen[1])
  # the ALT primer is recorded as covering every ALT (a first-class criterion)
  chk <- marker_design_checks(a)
  expect_true(chk$pass[chk$criterion == "ALT primer covers all ALTs"])
})

test_that("design_as_primers judges an optional window before it filters", {
  # gc_range = NULL means "no window", but a percent, reversed or NA window used
  # to reach the filter and return the empty table as if no candidate existed
  # (ADR 0088, ZV118)
  call <- function(...) design_as_primers(W, SNP_I, ref = "A", alt = "G", strands = "+", ...)
  expect_error(call(gc_range = c(40, 60)), "`gc_range`.*fractions in \\[0, 1\\]")
  expect_error(call(gc_range = c(0.6, 0.4)), "`gc_range`.*increasing")
  expect_error(call(tm_range = c(55, NA)), "`tm_range`.*got \\[55, NA\\]")
  expect_error(call(tm_range = c(65, 55)), "`tm_range`.*increasing")
})

test_that("the strand selectors are one or both of the two names", {
  # `strands = "x"` reached the crossing unjudged: make_as_primer() took the
  # minus branch and the row was labelled "x" (ADR 0090)
  for (bad in list("x", NA_character_, character(0), c("+", "x"))) {
    expect_error(
      design_as_primers(W, SNP_I, ref = "A", alt = "G", strands = bad),
      "`strands` must be one or more of \"\\+\" and \"\\-\""
    )
  }
  expect_error(
    design_as_primers_indel(W, SNP_I, ref = "A", alt = "GAA", strands = "x"),
    "`strands` must be one or more of"
  )
})
