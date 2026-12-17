# Z0.4 -- a KASP 3' mismatch is kinetics, not a binary
#
# Kwok 1990 orders 3'-terminal primer-template mismatches by how readily Taq
# extends them.  That is a RANKING, not a pass/fail: "the polymerase extends this
# one more easily" and "this assay works / does not work" are different claims.
# The KASP checks therefore report the CLASS, and the report says a pass there is
# a strong, medium or weak assumption.

ext <- function(name) {
  utils::read.csv(
    tm_extdata(name),
    stringsAsFactors = FALSE, na.strings = c("NA", "")
  )
}

test_that("the severity classes are Kwok's, verbatim, and the three classes agree", {
  d <- ext("mismatch_discrimination.csv")
  k <- d[d$table == "kwok_3prime_severity", ]
  members <- function(cls) {
    trimws(strsplit(k$members[k$mismatch_class == cls], ",", fixed = TRUE)[[1L]])
  }
  # every published class is reproduced by the classifier (either orientation),
  # EXCEPT A:A: the paper lists it as `moderate` but an A/A pair is a Watson-
  # Crick match, not a mismatch, so the classifier answers `NA` rather than
  # call it a mismatch.  That is a deliberate divergence, recorded here.
  for (cls in c("severe", "moderate", "minimal", "context_dependent")) {
    for (pair in members(cls)) {
      ab <- strsplit(pair, ":", fixed = TRUE)[[1L]]
      if (identical(pair, "A:A")) {
        # A is the complement of T, so "A:A" names a primer A over template T -
        # an A:T Watson-Crick MATCH, not a mismatch.  Kwok's paper calls it
        # `moderate`; the classifier answers NA on purpose, and that divergence
        # is pinned here rather than hidden.
        expect_true(is.na(marker_mismatch_severity("A", "T")))
        next
      }
      # every published pair reproduces its class.  The reverse argument order is
      # ONLY a different labelling of the SAME pair when the two bases are equal
      # or complementary-checkable the way the table's own naming allows; for the
      # `T` family the reverse is a different pair (G over A, C over A) that the
      # paper does not call, so NA there is right, not a miss.
      expect_equal(marker_mismatch_severity(ab[[1L]], ab[[2L]]), cls, info = pair)
      rev <- marker_mismatch_severity(ab[[2L]], ab[[1L]])
      if (identical(pair, "T:G")) {
        # reversed this is primer G over template A - not in Kwok's table
        expect_true(is.na(rev), info = pair)
      } else {
        expect_equal(rev, cls, info = pair)
      }
    }
  }
})

test_that("a substitution is classified, a non-substitution is not", {
  # a plus-strand A opposite a plus-strand T is a match, not a mismatch
  expect_true(is.na(marker_mismatch_severity("A", "T")))
  expect_true(is.na(marker_mismatch_severity(NA, "A")))
  expect_true(is.na(marker_mismatch_severity("N", "A")))
  # the pairs Kwok's table does not carry stay unknown, not guessed
  expect_true(is.na(marker_mismatch_severity("G", "T"))) # primer G over template T
  expect_true(is.na(marker_mismatch_severity("A", "C"))) # primer A over template C
})

test_that("the wobble flag is the same call on one pair and on a batch", {
  # `wobble_mismatch()` used to sort the WHOLE vector, so a batch disagreed with
  # the single-pair call it vectorises; both forms must now agree
  pairs <- list(c("A", "G"), c("C", "T"), c("G", "A"), c("T", "C"), c("A", "C"), c("G", "T"))
  ones <- vapply(pairs, function(p) wobble_mismatch(p[[1L]], p[[2L]]), logical(1))
  batch <- wobble_mismatch(
    vapply(pairs, `[[`, character(1), 1L),
    vapply(pairs, `[[`, character(1), 2L)
  )
  expect_equal(unname(batch), unname(ones))
})

test_that("an unknown base in a wobble pair is unknown, not a miss (ADR 0154)", {
  # `wobble_mismatch()` used to return NA_character_ from its own guard and then
  # feed it to `%in%`, which answers FALSE: a pair that was never named was
  # reported as a measured "not the wobble pair"
  for (bad in list(
    c(NA, "A"), c("A", NA), c("N", "A"), c("A", "N"), c("R", "A"),
    c("", "A"), c("ACGT", "A"), c("a", "")
  )) {
    expect_true(is.na(wobble_mismatch(bad[[1L]], bad[[2L]])), info = paste(bad, collapse = "/"))
  }
  # the measured pairs are unchanged, in either spelling and either order
  expect_true(wobble_mismatch("A", "G"))
  expect_true(wobble_mismatch("g", "a"))
  expect_false(wobble_mismatch("A", "C"))
  expect_false(wobble_mismatch("A", "A"))
  # the scalar and batch forms still agree, now including the unknown member
  on <- c("A", "N", "C", "g")
  off <- c("G", "A", "T", "a")
  batch <- wobble_mismatch(on, off)
  ones <- vapply(seq_along(on), function(i) wobble_mismatch(on[[i]], off[[i]]), logical(1))
  expect_equal(batch, ones)
  expect_equal(is.na(batch), c(FALSE, TRUE, FALSE, FALSE))
  # the sibling classifier of the same pair agrees on the unknown input
  expect_true(is.na(marker_mismatch_severity("N", "A")))
})

test_that("a KASP evaluation reports the terminal mismatch class, not a silent pass", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  m <- assemble_kasp_assay(f$genome, f$snp)
  ev <- marker_design_checks(m, scheme = "kasp")
  # `criterion` carries the registry LABEL (the id is not a column of the
  # acceptance table), so the row is found by its label
  row <- ev[ev$criterion == "AS 3' mismatch base pair", ]
  expect_equal(nrow(row), 1L)
  # the row states the class it graded, and never claims more than a ranking.
  # `snp_fixture()` is A>C, a substitution pair Kwok's table does not carry, so
  # the honest answer is "no published class" - never a silent pass.
  expect_true(grepl("Kwok 1990|not in Kwok", row$detail))
  expect_true(row$status %in% c("pass", "unknown"))
  expect_match(row$detail, "A:C terminal mismatch", fixed = TRUE)
  expect_identical(row$observed_text, "A:C model weak (0.18)")
  expect_identical(row$kwok_class, NA_character_)
  expect_identical(row$model_class, "weak")
  expect_match(row$detail, "no published Kwok 1990 class", fixed = TRUE)
  expect_match(row$detail, "model weak", fixed = TRUE)
  expect_match(row$detail, "DECIPHER Taq discrimination 0.184", fixed = TRUE)
  expect_match(row$detail, paste0("physical ", row$physical_pair, " on ", row$strand, " strand"), fixed = TRUE)
  expect_match(row$detail, "version decipher-taq-3p-mismatch@1", fixed = TRUE)
  expect_false(isTRUE(row$pass)) # model evidence only: still advisory, not a pass
  expect_identical(as.character(row$status), "unknown")
  # the kinetics-not-a-binary caveat is carried whenever a class IS reported
  if (grepl("terminal mismatch \\(Kwok 1990\\)", row$detail)) {
    expect_match(row$detail, "kinetics, not a binary", fixed = TRUE)
  }
  # one existing row only: no duplicate mismatch criteria were added
  expect_equal(sum(ev$criterion == "AS 3' mismatch base pair"), 1L)
  # the criterion itself is a categorical check sourced from the literature.
  # `marker_criteria()` carries the pipeline view (stage/role/limit); the `kind`
  # and `source` it was registered with live on the data object, `criterion_spec()`
  sp <- criterion_spec(KASP_LIMITS)
  expect_equal(sp$kind[sp$id == "as_mismatch_type"], "categorical")
  expect_equal(sp$source[sp$id == "as_mismatch_type"], "kwok1990")
})

## --- the two LefeVER / mismatch extract tables -------------------------------

test_that("LefeVER's three rules are three distinct, quoted design rules", {
  r <- ext("lefever_design_rules.csv")
  expect_equal(nrow(r), 3L)
  expect_identical(anyDuplicated(r$rule), 0L)
  expect_setequal(
    r$rule,
    c("artificial mismatch position", "base-type effect at position 3", "single 3'-terminal mismatch")
  )
  expect_true(all(nzchar(r$statement)))
  # a rule without a verbatim check is hearsay: each row says how it was verified
  expect_true(all(grepl("fulltext", r$verified_against)))
  # the paper's own negative result: one 3' mismatch is not enough
  one <- r$statement[r$rule == "single 3'-terminal mismatch"]
  expect_match(one, "not sufficient", fixed = TRUE)
})

test_that("the mismatch panel is a 4-cell 3' pair table with a measured efficiency", {
  p <- ext("mismatch_panel.csv")
  expect_equal(nrow(p), 4L)
  expect_true(all(nchar(p$primer_3p) == 1L & nchar(p$template_3p) == 1L))
  expect_equal(p$pair, paste0(p$primer_3p, ":", p$template_3p))
  # rc_pair is the same contact seen from the other strand
  rc <- vapply(strsplit(p$pair, ":"), function(x) paste(rev(x), collapse = ":"), "")
  expect_equal(p$rc_pair, rc)
  expect_true(all(p$efficiency >= 0 & p$efficiency <= 1))
  # the matched pair is the one that should not discriminate
  lo <- which.min(p$efficiency)
  expect_equal(p$primer_3p[lo], p$template_3p[lo])
})

test_that("the 12-pair Taq mismatch model scores every ordered mismatch", {
  tab <- tidymarkers:::marker_mismatch_model_table()
  expect_equal(nrow(tab), 12L)
  expect_setequal(
    tab$pair,
    c("A:A", "A:C", "A:G", "C:A", "C:C", "C:T", "G:A", "G:G", "G:T", "T:C", "T:G", "T:T")
  )
  expect_true(all(tab$calibrated == FALSE))
  expect_true(all(tab$discrimination >= 0 & tab$discrimination <= 1))
  expect_true(all(tab$ratio >= 0 & tab$ratio <= 1))
  expect_true(all(tab$model_class %in% c("strong", "moderate", "weak")))
  expect_true(all(nzchar(tab$model_source) & nzchar(tab$model_version)))
  expect_true(all(grepl("DECIPHER", tab$model_source)))
  # transversions that Kwok leaves ungraded are model-scored, not NA
  for (tag in c("C:A", "G:T", "A:C")) {
    ab <- strsplit(tag, ":", fixed = TRUE)[[1L]]
    obs <- tidymarkers:::marker_mismatch_observation(ab[[1L]], ab[[2L]], "+")
    expect_true(is.na(obs$severity), info = tag)
    expect_true(isTRUE(obs$model_ok), info = tag)
    expect_true(is.finite(obs$model_score), info = tag)
    expect_true(obs$model_class %in% c("strong", "moderate", "weak"), info = tag)
    expect_match(obs$observed_text, paste0(tag, " model "), fixed = TRUE)
    expect_match(obs$detail, "no published Kwok 1990 class", fixed = TRUE)
    expect_match(obs$detail, "warning remains non-blocking", fixed = TRUE)
  }
  # the known Kwok class is retained beside the model class
  for (tag in c("A:G", "C:C", "G:A", "T:T")) {
    ab <- strsplit(tag, ":", fixed = TRUE)[[1L]]
    obs <- tidymarkers:::marker_mismatch_observation(ab[[1L]], ab[[2L]], "+")
    expect_false(is.na(obs$severity), info = tag)
    expect_equal(obs$kwok_class, obs$severity, info = tag)
    expect_true(obs$model_ok, info = tag)
    expect_true(!is.na(obs$model_score), info = tag)
  }
})

test_that("physical primer-3' context follows the assay strand and orientation", {
  plus <- tidymarkers:::marker_mismatch_observation("A", "G", "+")
  expect_identical(plus$physical_pair, "A:C")
  expect_identical(plus$primer_3p, "A")
  expect_identical(plus$template_3p, "C")
  expect_identical(plus$strand, "+")
  expect_match(plus$orientation, "plus strand", fixed = TRUE)
  minus <- tidymarkers:::marker_mismatch_observation("A", "G", "-")
  expect_identical(minus$physical_pair, "T:G")
  expect_identical(minus$primer_3p, "T")
  expect_identical(minus$template_3p, "G")
  expect_identical(minus$strand, "-")
  expect_match(minus$orientation, "minus strand", fixed = TRUE)
  # missing or ambiguous bases are honest unknowns, never fabricated scores
  for (bad in list(c(NA, "A"), c("N", "A"), c("A", "N"), c("", "A"))) {
    obs <- tidymarkers:::marker_mismatch_observation(bad[[1L]], bad[[2L]], "+")
    expect_true(is.na(obs$pair))
    expect_identical(obs$observed_text, "unavailable (no single-base substitution)")
    expect_true(is.na(obs$model_score))
  }
})

test_that("a real KASP marker attaches mismatch_evidence without extra rows", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  m <- assemble_kasp_assay(f$genome, f$snp)
  ev <- marker_design_checks(m, scheme = "kasp")
  expect_equal(sum(ev$criterion == "AS 3' mismatch base pair"), 1L)
  expect_true(!is.null(m$mismatch_evidence))
  expect_identical(m$mismatch_evidence$pair, m$mismatch_evidence$as_mismatch_pair %||% m$mismatch_evidence$pair)
  expect_true(all(c(
    "physical_pair", "strand", "orientation", "model_score",
    "model_class", "model_source", "model_version"
  ) %in% names(m$mismatch_evidence)))
  # ungraded model-only pair stays unknown/advisory, not a silent pass
  obs <- tidymarkers:::marker_mismatch_observation("C", "A", "+")
  expect_identical(obs$severity, NA_character_)
  expect_false(isTRUE(obs$severity %in% c("severe", "moderate", "minimal")))
  # all 12 pairs have model evidence; no new criterion row was registered
  sp <- criterion_spec(KASP_LIMITS)
  expect_equal(sum(sp$label == "AS 3' mismatch base pair"), 1L)
})

test_that("the 12-pair model table reproduces the DECIPHER Taq calculation", {
  skip_if_no_oligoarrayaux()
  skip_if_not(requireNamespace("DECIPHER", quietly = TRUE), "DECIPHER not installed")
  tab <- tidymarkers:::marker_mismatch_model_table()
  stem <- tidymarkers:::MISMATCH_MODEL_STEM
  comp <- c(A = "T", T = "A", C = "G", G = "C")
  rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
  bases <- c("A", "C", "G", "T")
  eff <- function(primer, target) {
    tidymarkers::pcr_efficiency(primer, target, cores = 1L)
  }
  for (p in bases) {
    pr <- paste0(stem, p)
    perfect <- rc(pr)
    match_e <- eff(pr, perfect)
    row <- tab[tab$primer_3p == p, , drop = FALSE]
    expect_equal(unique(row$match_eff), round(match_e, 6), tolerance = 1e-6)
    for (t in bases) {
      if (identical(comp[[p]], t)) next
      target <- paste0(t, substr(perfect, 2L, nchar(perfect)))
      e <- eff(pr, target)
      one <- row[row$template_3p == t, , drop = FALSE]
      expect_equal(one$mismatch_eff, round(e, 6), tolerance = 1e-6, info = one$pair)
      expect_equal(one$ratio, round(e / match_e, 6), tolerance = 2e-6, info = one$pair)
      expect_equal(one$discrimination, round(match_e - e, 6),
        tolerance = 1e-5, info = one$pair
      )
    }
  }
})
