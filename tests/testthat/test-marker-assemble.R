# The fixed (given) primer constructor must answer "unknown, not pass" when the
# PCR-efficiency engine is absent, instead of aborting before the evaluation:
# discrimination used to be computed unconditionally, so a missing `hybrid-min`
# killed the exported entry point before its own unknown path could run.

test_that("a fractional flank is refused before the template window", {
  f <- snp_fixture()
  expect_error(
    assemble_primer_assay(
      f$genome, f$snp,
      c(AS_ref = "ACGT", AS_alt = "ACGT", COM = "ACGT"),
      flank = 150.5
    ),
    "positive whole number of base pairs"
  )
})

test_that("fixed primers without the PCR engine report discrimination unknown, not an error", {
  f <- snp_fixture()
  len <- 20L
  pos <- f$snp$pos
  as_ref <- substring(f$W, pos - len + 1L, pos)
  as_alt <- paste0(substring(f$W, pos - len + 1L, pos - 1L), f$alt)
  com <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(substring(f$W, pos + 30L, pos + 30L + len - 1L))
  ))
  # the seam, not PATH: engine_has() is what the constructor gates on
  local_mocked_bindings(engine_has = function(...) FALSE, .package = "tidymarkers")
  out <- suppressWarnings(assemble_primer_assay(
    f$genome, f$snp,
    c(AS_ref = as_ref, AS_alt = as_alt, COM = com)
  ))
  expect_identical(out$efficiency$discrimination, NA_real_)
  row <- out$evaluation[out$evaluation$criterion == "discrimination", ]
  expect_equal(nrow(row), 1L)
  expect_equal(as.character(row$status), "unknown")
  expect_false(row$pass)
  expect_true(is.na(row$observed))
  expect_match(row$detail, "OligoArrayAux is unavailable", fixed = TRUE)
  # an unknown row is never a pass, so the assay cannot come out usable; the
  # verdict-ordering rule itself is covered in test-kasp-checks.R
  expect_false(identical(evaluation_verdict(out), "usable"))
})

test_that("an unevaluated ungated check is not warned as a failure (ZV275)", {
  # the table is three-valued but `pass` is FALSE for `unknown` too, so `!pass`
  # named a check nobody ran as a failed specificity screen (ADR 0205 family)
  ev <- tibble::tibble(
    criterion = c(
      "in-silico PCR (REF 1 / ALT 0)", "off-target exact primer hits (n)"
    ),
    observed = c(NA_real_, NA_real_),
    pass = c(FALSE, FALSE),
    status = c("unknown", "unknown")
  )
  expect_length(ungated_failures(ev, "kasp"), 0L)
  ev$status[2] <- "fail"
  expect_identical(ungated_failures(ev, "kasp"), "off-target exact primer hits (n)")
  ev$status[1] <- "not_applicable"
  ev$status[2] <- "unknown"
  expect_length(ungated_failures(ev, "kasp"), 0L)
  # a scheme whose own gate covers the screen does not report it as ungated
  ev$status[2] <- "fail"
  expect_length(ungated_failures(ev, "indel_size"), 0L)
})

test_that("a failed in-silico PCR is not reported as a failed specificity screen", {
  f <- snp_fixture()
  local_mocked_bindings(
    assay_pcr_products = function(...) stop("engine down"),
    .package = "tidymarkers"
  )
  msgs <- character()
  withCallingHandlers(
    assemble_kasp_assay(f$genome, f$snp, variants = NULL, flank = 150L),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("in-silico PCR failed", msgs)))
  expect_false(any(grepl("fails structural/specificity checks", msgs)))
})

test_that("both assembly entry points name a bad cores count before any engine", {
  f <- snp_fixture()
  primers <- c(AS_ref = "ACGT", AS_alt = "ACGT", COM = "ACGT")
  for (bad in list(1.5, 0, Inf, c(1, 2), "2")) {
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, flank = 150L, cores = bad),
      "positive whole number of workers",
      fixed = TRUE
    )
    expect_error(
      assemble_primer_assay(f$genome, f$snp, primers, flank = 150L, cores = bad),
      "positive whole number of workers",
      fixed = TRUE
    )
  }
})

test_that("a fixed SNP position is whole in its spelling (ADR 0075)", {
  f <- snp_fixture()
  bad <- f$snp
  bad$pos <- bad$pos + 0.5
  expect_error(
    assemble_primer_assay(f$genome, bad, c(AS_ref = "ACGT", AS_alt = "ACGT", COM = "ACGT")),
    "positive whole-number position"
  )
  bad$pos <- -5
  expect_error(
    assemble_primer_assay(f$genome, bad, c(AS_ref = "ACGT", AS_alt = "ACGT", COM = "ACGT")),
    "positive whole-number position"
  )
})

test_that("the KASP ranking targets are one finite number each", {
  # both targets reach the lexicographic graders as `abs(tm - target)`: NA
  # erased the ranking and a pair was recycled, changing the winner (ZV119)
  f <- snp_fixture()
  for (bad in list(NA_real_, c(50, 70), Inf)) {
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, flank = 150L, as_tm_target = bad),
      "`as_tm_target` must be one finite number"
    )
    expect_error(
      assemble_kasp_assay(f$genome, f$snp, flank = 150L, com_tm_target = bad),
      "`com_tm_target` must be one finite number"
    )
  }
})

test_that("the pair stage beams over the ranked AS placements before dooming", {
  # One AS placement can sit where no COM primer reaches its Tm; the next
  # ranked placement can pair.  The beam must try that one (T1c), and the first
  # failed COM design must not doom the locus.
  f <- snp_fixture()
  real <- design_common_primers
  calls <- 0L
  local_mocked_bindings(
    design_common_primers = function(...) {
      calls <<- calls + 1L
      if (calls == 1L) abort_msg("No common primer passed the filters.")
      do.call(real, list(...))
    },
    .package = "tidymarkers"
  )
  m <- suppressWarnings(assemble_kasp_assay(f$genome, f$snp, flank = 150L))
  expect_false(inherits(m, "marker_doomed"))
  expect_gte(calls, 2L)
  expect_equal(KASP_AS_BEAM, 3L)
})

test_that("the beam takes a multiplex-clean pairing over a better-ranked dirty one", {
  # `as_beam` promises "the first clean pairing wins", but a ranked pick whose
  # trio fails the multiplex screen used to stop the beam, so the first
  # placement won on rank alone (R2-T.7).  This fixture's first placement is
  # dirty and a later one in the beam is clean.
  f <- snp_fixture(n = 400L, seed = 30L, pos = 200L)
  trio_clean <- function(m) {
    pr <- marker_primers(m)[c("AS_ref", "AS_alt", "COM")]
    all(primer_set_compatibility(unname(pr))$pass)
  }
  one <- suppressWarnings(
    assemble_kasp_assay(f$genome, f$snp, flank = 150L, as_beam = 1L)
  )
  beamed <- suppressWarnings(assemble_kasp_assay(f$genome, f$snp, flank = 150L))
  expect_true(inherits(beamed, "marker_assay"))
  expect_true(trio_clean(beamed))
  # a beam of one cannot reach the clean placement: it is a fallback, not a pick
  expect_false(inherits(one, "marker_assay") && trio_clean(one))
})

test_that("the COM primer is designed within the acceptance GC window", {
  # hard-coding 0.40-0.60 at the COM stage dooms AT-rich flanks even when the
  # caller widened the window for the AS primer (T1c), and a window wider than
  # `limits$gc` designs COMs that cannot pass their own acceptance row
  f <- snp_fixture()
  real <- design_common_primers
  seen <- list()
  local_mocked_bindings(
    design_common_primers = function(...) {
      a <- list(...)
      seen[[length(seen) + 1L]] <<- c(a$min_gc, a$max_gc)
      do.call(real, list(...))
    },
    .package = "tidymarkers"
  )
  wide <- utils::modifyList(KASP_LIMITS, list(gc = c(0.30, 0.72)))
  suppressWarnings(assemble_kasp_assay(
    f$genome, f$snp,
    flank = 150L, min_gc = 0.30, max_gc = 0.72, limits = wide
  ))
  # with the default limits the caller's wider design window is clamped back to
  # the window the COM GC acceptance row actually reads
  seen <- list()
  suppressWarnings(assemble_kasp_assay(
    f$genome, f$snp,
    flank = 150L, min_gc = 0.30, max_gc = 0.72
  ))
  expect_equal(seen[[1L]], c(0.30, 0.70))
})

test_that("the KASP SNP profile is the default acceptance window", {
  f <- snp_fixture()
  a <- suppressWarnings(assemble_kasp_assay(f$genome, f$snp, variants = NULL, flank = 150L))
  expect_equal(a$limits$gc, KASP_SNP_LIMITS$gc)
  expect_equal(a$limits$amplicon, c(50, 150))
  # the shared scheme limits are untouched
  expect_equal(KASP_LIMITS$gc, c(0.40, 0.60))
})

test_that("a REF that disagrees with the assembly is an explicit error", {
  withr::local_options(tidymarkers.contracts = FALSE)
  f <- snp_fixture()
  wrong <- f$snp
  wrong$ref <- if (f$ref == "A") "C" else "A"
  expect_error(
    assemble_kasp_assay(f$genome, wrong, variants = NULL, flank = 150L),
    "does not match the assembly base"
  )
  flipped <- f$snp
  flipped$ref <- as.character(Biostrings::complement(Biostrings::DNAString(f$ref)))
  expect_error(
    assemble_kasp_assay(f$genome, flipped, variants = NULL, flank = 150L),
    "reverse strand"
  )
})

test_that("a design GC window is clamped to the acceptance window", {
  wide <- utils::modifyList(KASP_LIMITS, list(gc = c(0.30, 0.72)))
  expect_equal(clamp_gc(0.30, 0.72, KASP_LIMITS), c(0.40, 0.60))
  expect_equal(clamp_gc(0.30, 0.72, wide), c(0.30, 0.72))
  expect_equal(clamp_gc(0.45, 0.55, KASP_LIMITS), c(0.45, 0.55))
})
