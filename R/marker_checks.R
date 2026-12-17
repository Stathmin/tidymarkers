# =============================================================================
#  marker_checks.R  --  acceptance checks (driven by the criterion registry)
# =============================================================================

#' Longest homopolymer run in a sequence
#' @keywords internal
#' @noRd
longest_run <- function(seq) {
  # ADR 0122: a lower-case base is the same base. ADR 0132/ZV214: a sequence
  # the pattern cannot read at all is unknown, not a run of zero (-Inf passes
  # every `<` threshold silently).
  seq <- stringr::str_to_upper(seq)
  if (length(seq) != 1L || is.na(seq)) {
    return(NA_real_)
  }
  runs <- nchar(stringr::str_extract_all(seq, "([ACGT])\\1*")[[1L]])
  if (!length(runs)) {
    return(NA_real_)
  }
  as.numeric(max(runs))
}

# ---------------------------------------------------------------------------
#  check statuses
# ---------------------------------------------------------------------------
# One vocabulary for what an acceptance check says about a marker:
#   pass           - evaluated, inside the bar
#   fail           - evaluated, outside the bar
#   unknown        - could not be evaluated (missing data, engine unavailable);
#                    never a pass
#   not_applicable - the check does not apply to this marker class (e.g. a
#                    CAPS-only check on a KASP assay); neither a pass nor a fail
MARKER_CHECK_STATUS_LEVELS <- c("pass", "fail", "unknown", "not_applicable")

#' Construct a check-status vector
#' @param status character; `NA` (or anything unrecognised) becomes `"unknown"`.
#' @return a factor with levels `pass`, `fail`, `unknown`,
#'   `not_applicable`.
#' @keywords internal
#' @noRd
marker_check_status <- function(status = character()) {
  status <- as.character(status)
  status[is.na(status) | !status %in% MARKER_CHECK_STATUS_LEVELS] <- "unknown"
  factor(status, levels = MARKER_CHECK_STATUS_LEVELS)
}

#' The legacy logical `pass` view of a status
#'
#' Only an evaluated `pass` is `TRUE`; `unknown` and `not_applicable` are
#' deliberately not successes.
#' @keywords internal
#' @noRd
marker_check_pass <- function(status) {
  as.character(marker_check_status(status)) == "pass"
}

#' The row status of a stored evaluation table
#'
#' A table written by `marker_evaluation_table()` carries `status`; one written
#' before statuses existed carries only the logical `pass` (`NA` was
#' `unknown`).  Every reader resolves the two the same way, so the rule lives
#' here once.
#' @keywords internal
#' @noRd
evaluation_row_status <- function(ev) {
  if ("status" %in% names(ev)) {
    as.character(marker_check_status(ev$status))
  } else if ("pass" %in% names(ev)) {
    ifelse(is.na(ev$pass), "unknown", ifelse(ev$pass, "pass", "fail"))
  } else {
    rep("unknown", nrow(ev))
  }
}

#' Assemble an evaluation table
#'
#' The one constructor every scheme's acceptance checks go through, KASP or
#' not.  It owns the status policy: only an evaluated `TRUE` is `pass`, a
#' non-finite observation is `unknown` (never a silent pass), and a check that
#' belongs to another marker class is `not_applicable` (neither pass nor fail).
#' Keeping this in one place means the KASP evaluator and the generic
#' non-KASP evaluator cannot drift apart.
#'
#' @param stage,criterion,observed,limit,level column vectors, one entry per
#'   check.
#' @param pass logical; the raw test outcome.  `NA` means "not evaluated".
#' @param detail optional per-check detail (mostly `NA`).
#' @param not_applicable logical; rows that the marker class does not have.
#' @param textual criteria whose observation is deliberately textual (`NA`
#'   numeric is not missing data for them).
#' @return the acceptance-check tibble described in [marker_design_checks()].
#' @keywords internal
#' @noRd
marker_evaluation_table <- function(stage, criterion, observed, limit, pass,
                                    detail = rep(NA_character_, length(criterion)),
                                    level,
                                    not_applicable = rep(FALSE, length(criterion)),
                                    textual = character(),
                                    observed_text = rep(NA_character_, length(criterion))) {
  # `textual` observations are words, not numbers ("severe"), so the coercion
  # below is expected and must not surface as "NAs introduced by coercion" to a
  # caller of design_marker_batch(): the `textual` rule keeps their status right.
  observed <- suppressWarnings(as.numeric(observed))
  pass <- as.logical(pass)
  not_applicable <- as.logical(not_applicable) & !is.na(not_applicable)
  status <- rep("unknown", length(criterion))
  evaluated <- !not_applicable & !is.na(pass)
  status[evaluated] <- ifelse(pass[evaluated], "pass", "fail")
  missing_obs <- !is.finite(observed) & !criterion %in% textual
  status[missing_obs & !not_applicable] <- "unknown"
  status[not_applicable] <- "not_applicable"
  status <- marker_check_status(status)
  tibble::tibble(
    stage = as.character(stage),
    criterion = as.character(criterion),
    observed = observed,
    observed_text = as.character(observed_text),
    limit = as.character(limit),
    pass = marker_check_pass(status),
    status = status,
    detail = as.character(detail),
    level = as.character(level)
  )
}

#' The ALT alleles of a marker's population
#'
#' One entry per distinct ALT *allele*: two haplotypes carrying the same ALT base
#' are the same allele, so requiring both to carry a frequency would call a
#' perfectly measured biallelic site unknown.
#' @param marker a marker with `$haplotypes` and `$snp`.
#' @return a tibble with `alt` (the allele) and `freq` (its frequency, `NA` when
#'   any of its haplotypes carries no frequency); empty when the target or its
#'   ALT allele is not known.
#' @keywords internal
#' @noRd
marker_alt_alleles <- function(marker, pos = marker$snp$pos[1L], ref = marker$snp$ref[1L]) {
  h <- marker$haplotypes
  empty <- tibble::tibble(alt = character(), freq = numeric())
  has_cols <- all(c("pos", "alt", "freq") %in% names(h))
  if (is.null(h) || !nrow(h) || anyNA(c(pos, ref)) || !has_cols) {
    return(empty)
  }
  h <- h[h$pos == pos, , drop = FALSE]
  h$alt <- as.character(h$alt)
  h <- h[h$alt != as.character(ref), , drop = FALSE]
  if (!nrow(h)) {
    return(empty)
  }
  alt <- unique(h$alt)
  tibble::tibble(
    alt = alt,
    freq = vapply(alt, function(b) {
      f <- h$freq[h$alt == b]
      # a carrier without a share makes the allele's frequency unknown, not the
      # measured part of it (ADR 0131)
      if (!length(f)) NA_real_ else sum(f)
    }, numeric(1))
  )
}

#' Population and haplotype checks as acceptance rows
#'
#' `marker_population_checks()` reports the population facts as display rows
#' (`ok` / `broken`, a formatted `value`).  The verdict needs the same facts in
#' the check vocabulary, so each row becomes a `pass` / `fail` / `unknown`: a
#' `broken` row is a `fail` (a monomorphic site, a primer sitting on a variant, a
#' haplotype the primer cannot bind), and a row whose value could not be computed
#' is `unknown` - never a pass.
#'
#' A missing ALT frequency is the one fact the display rows cannot express:
#' `marker_attach_haplotypes()` stores `NA` when a carrier haplotype carries no
#' share, and the display row spells that `"-"`.  The row is not trusted for the
#' frequency either: `pass` is `NA` unless every ALT haplotype carries a real
#' frequency, so an absent frequency is `unknown` rather than a fail.
#' @param marker a marker with `$population` (see `marker_attach_haplotypes()`).
#' @return a tibble with `name`, `observed`, `pass`, `value`; empty when the
#'   marker carries no population.  The dosage axis (Z10.2) is a separate row
#'   with its own id, never a `pop_freq` rule (see `marker_dosage_gate()`).
#' @keywords internal
#' @noRd
marker_population_gate <- function(marker) {
  rows <- marker_population_checks(marker)
  if (is.null(rows) || !nrow(rows)) {
    return(marker_dosage_gate(marker))
  }
  observed <- ifelse(rows$status == "ok", 1, 0)
  pass <- rows$status == "ok"
  # a fact whose value could not be computed is unknown, not a failure
  unknown <- rows$value %in% c("-", "") | is.na(rows$value)
  pass[unknown] <- NA
  observed[unknown] <- NA_real_
  # ALT frequency: a frequency nobody supplied is `NA` since ADR 0131 (it used
  # to arrive as `0`, which read as a monomorphic site).  The target position
  # decides:
  #   * no ALT allele at the target  -> the site really is monomorphic  -> fail
  #   * ALT allele(s), none weighted -> the frequency is not known       -> unknown
  #   * ALT allele(s) weighted       -> the display row already graded it
  i <- match("ALT freq", rows$name)
  if (!is.na(i)) {
    alt <- marker_alt_alleles(marker)
    if (!nrow(alt)) {
      pass[i] <- FALSE
      observed[i] <- 0
    } else if (anyNA(alt$freq)) {
      pass[i] <- NA
      observed[i] <- NA_real_
    }
  }
  tibble::tibble(
    name = rows$name, observed = observed, pass = pass,
    value = as.character(rows$value)
  ) |>
    dplyr::bind_rows(marker_dosage_gate(marker))
}

#' The dosage / copy-number acceptance row (Z10.2)
#'
#' One row, `allele dosage`, whose id is not a population-frequency row: a copy
#' number is graded against the ploidy's own class count, so it must never be
#' read by the `ALT freq` rule (Z6.1/Z6.2).
#'
#' The row is `unknown` unless the marker carries a real per-marker dosage
#' (`$dosage`, a finite copy number of ALT - see `marker_dosage()`).  The shipped
#' data cannot supply one: Jaimes per-marker dosage lives only in the paper's
#' GitHub appendix, so a magnitude is never invented here.  `fitPoly` (a
#' Suggests) is not called - no fitting implementation is wired in.
#' @param marker the marker or assay being graded.
#' @return a tibble with `name`, `observed`, `pass`, `value` (one `allele dosage`
#'   row), or an empty tibble when the marker carries neither a population nor a
#'   declared ploidy - a ploidy nobody declared is not a dose question.
#' @keywords internal
#' @noRd
marker_dosage_gate <- function(marker) {
  if (is.null(marker$population) && is.null(marker$ploidy)) {
    return(tibble::tibble(
      name = character(), observed = numeric(), pass = logical(), value = character()
    ))
  }
  dose <- marker_dosage(marker)
  reported <- identical(dose$status, "reported")
  tibble::tibble(
    name = "allele dosage",
    observed = if (reported) 1 else NA_real_,
    pass = if (reported) TRUE else NA,
    # reported: the copies; unknown: the reason the axis cannot grade anything
    value = if (reported) as.character(dose$dosage) else dose$note
  )
}

#' The acceptance table of a target no assay cleared
#'
#' A `marker_doomed` object carries the killing stage and the reason, not a
#' partial evaluation.  Reading the scheme from the class name reported
#' `"doomed"` as an unknown chemistry (T-DEBT-CLEAN.3), so the object's own
#' verdict is written as one `fail` row: `evaluation_verdict()` then answers
#' `"doomed"`, and the reason travels in `detail` instead of being lost.
#' @keywords internal
#' @noRd
marker_doomed_checks <- function(assay) {
  marker_evaluation_table(
    stage = as.character(assay$stage %||% "doomed"),
    criterion = "doomed",
    observed = NA_real_,
    limit = NA_character_,
    pass = FALSE,
    detail = as.character(assay$reason %||% NA_character_),
    level = "site",
    # the row's observation is the verdict word, not a number, so `NA` here is
    # deliberate and must not be re-read as "not evaluated"
    textual = "doomed"
  )
}

#' Check an assembled assay against the criteria of its scheme
#'
#' Turns the prose design manual into a tidy pass/fail table so "good" and
#' "bad" assays are graded the same way every time (thresholds: `KASP_LIMITS`).
#' The criterion list, levels and limits come from [marker_criteria()] (its
#' `role == "check"` rows), so the checks and the decision tree share one
#' vocabulary.  Reads only the assay object produced by [assemble_kasp_assay()],
#' so it is pure and cheap to test.
#'
#' Only the checks the scheme's DAG displays are evaluated: `scheme` (or the
#' assay's own `$scheme`) filters [marker_criteria()] to that chemistry, so a
#' non-allele-specific scheme is never graded on AS/COM/REF-ALT facts it does not
#' have (C3).  The values are computed lazily, so a scheme that lacks a check
#' never reads the field that check needs.  The `amplicon length (bp)` check is
#' graded against the *scheme's own* amplicon window (`marker_amplicon_window()`),
#' so a CAPS band, Sanger read, SSR / InDel-size fragment or isothermal product is
#' never failed for the 50-100 bp KASP optimum (C2/C5).
#'
#' A criterion the selection ladder lowered for this winner (see
#' `assay$selection$relaxed`/`$violated`/`$as`) is graded against the *bar the
#' selection applied*, not the ideal: the gate is soft precisely because the method
#' tolerates the deviation, so "relaxed" must not also read as "failed" (C5).  Its
#' `limit` then carries the relaxed bar and a `(relaxed)` marker.
#'
#' The population layer is part of the verdict, not a warning beside it (Z6): when
#' the assay carries `$population`, the rows of `marker_population_checks()` are
#' appended as checks, so a CAPS site that is not polymorphic, a CRISPR guide or
#' PAM that is not conserved, or a primer sitting on a variant is a `fail`, and an
#' ALT frequency that is not known is `unknown` - never a pass.  The warnings are
#' unchanged; the status is additive.  The dosage axis is appended as its own
#' `allele dosage` row, never as a frequency rule (see `marker_dosage_gate()`).
#'
#' `assay$evaluation` is this table, computed once at assembly time with the same
#' `scheme`.  It is a cache, not a second opinion: read `assay$evaluation` to reuse
#' the stored rows, or call this function to recompute them.  The two are
#' identical when nothing changed, and callers such as `evaluation_verdict()` and
#' [marker_risk()] accept either.
#'
#' @param assay result of [assemble_kasp_assay()].
#' @param limits list of thresholds; defaults to `KASP_LIMITS`.
#' @param scheme the marker chemistry the assay is graded as (see
#'   [marker_schemes()]); `NULL` (the default) uses `assay$scheme`, falling back to
#'   `"kasp"`.
#' @param engines optional `marker_engines` adapter list (see `engine_has()`);
#'   `NULL` reads the session default.  It gates the generic thermo screen.
#' @return tibble with `stage`, `criterion`, `observed`, `limit`, `pass`,
#'   `status`, `detail` and `level`.  `status` is a factor (`pass`, `fail`,
#'   `unknown`, `not_applicable`); `pass` is its logical view
#'   (`status == "pass"`), kept for existing callers.  Criteria cover the
#'   target *site*, each *feature* oligo, the *alignment*, and *off-target*
#'   specificity - as far as the scheme has them.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' assay <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "hrm"),
#'   progress = FALSE
#' )$report$marker[[1]]
#' table(marker_design_checks(assay)$status)
#' @family checks
#' @export
marker_design_checks <- function(assay, limits = KASP_LIMITS, scheme = NULL, engines = NULL) {
  check_assay_record(assay)
  if (inherits(assay, "marker_doomed")) {
    return(marker_doomed_checks(assay))
  }
  limits <- as_limits(limits)
  if (inherits(assay, "marker_solved")) {
    return(marker_solved_checks(assay, limits = limits, scheme = scheme, engines = engines))
  }
  scheme <- scheme %||% assay$scheme %||% if (inherits(assay, "marker_assay")) {
    "kasp"
  } else {
    cls <- class(assay)[1L]
    if (startsWith(cls, "marker_")) sub("^marker_", "", cls) else "kasp"
  }
  # an assay carries the thresholds it was designed against (ASQ's 100-200 bp and
  # 62-64 C windows, not KASP's), so its own object wins over the default
  if (!is.null(assay$limits)) limits <- assay$limits
  # Non-KASP markers use the same family criterion set and the generic
  # amplicon/primer/structure/specificity evaluator.  The KASP path below reads
  # the richer assay object only when that object is present.
  if (!inherits(assay, "marker_assay") && grepl("^marker_", class(assay)[1L])) {
    # the generic evaluator is display-agnostic, so the population layer is
    # appended here, where every chemistry's table passes through (Z6)
    out <- marker_generic_checks(assay, scheme, limits = limits, engines = engines)
    # HRM's own decided criterion: a bimorphism with a measured dTm is graded
    # against it, so "designable" always says whether there is a curve to read
    if (identical(scheme, "hrm")) {
      # bind_rows() drops attributes; re-stamp from the table we are extending
      out <- marker_with_stamp(
        dplyr::bind_rows(out, hrm_resolvability_row(assay)),
        from = out
      )
    }
    return(marker_with_population_checks(out, assay))
  }
  crit <- marker_criteria(limits, scheme = scheme)
  crit <- crit[crit$role == "check", ]
  amp_win <- marker_amplicon_window(marker_scheme(scheme)$family, limits)

  tol <- limits$footprint_dropout %||% 0.05
  # discrimination is continuous: below `min_disc` but inside the published
  # margin it is an advisory medium-risk pass, not a failure (see marker_risk()).
  disc_bar <- limits$discrimination
  disc_margin <- limits$discrimination_margin %||% 0.1
  disc_floor <- disc_bar - disc_margin
  aa <- assay$assay[1L, ]
  th <- assay$thermo
  d <- assay$complementarity

  # Each ingredient is a one-shot memo: computed at most once, and only if a
  # check the scheme owns asks for it, so a chemistry without the AS primer never
  # reads th$tm / assay$amplicons / assay$ideogram.
  memo <- function(f) {
    val <- NULL
    done <- FALSE
    function() {
      if (!done) {
        val <<- f()
        done <<- TRUE
      }
      val
    }
  }
  site <- memo(function() assay$site)
  site_class <- memo(function() {
    s <- site()
    if (is.null(s)) "biallelic" else as.character(s$class[1L])
  })
  site_disc <- memo(function() {
    s <- site()
    if (is.null(s)) TRUE else isTRUE(s$disc[1L])
  })
  n_alt <- memo(function() {
    s <- site()
    if (is.null(s)) 1L else as.integer(s$n_alt[1L])
  })
  linked_skipped <- memo(function() as.integer(assay$selection$linked_skipped %||% 0L))
  # how many of the site's ALTs the ALT primer actually covers (the degenerate /
  # linked engine surfaces it); a plain biallelic site covers the one ALT
  alt_covered <- memo(function() {
    s <- site()
    if (is.null(s) || !"alt_covered" %in% names(s)) n_alt() else as.integer(s$alt_covered[1L])
  })
  n_uncovered <- memo(function() max(0L, n_alt() - alt_covered()))
  linked_dependent <- memo(function() isTRUE(assay$selection$linked_dependent))
  # Z0.4: the 3'-terminal allele pair's severity, as Kwok 1990 classified it
  # (`severe` / `moderate` / `minimal` / `context_dependent`; see
  # marker_mismatch_severity()).  The AS engine already computes the wobble flag;
  # the class says whether a "pass" here is a strong, medium or weak assumption.
  mismatch_info <- memo(function() {
    snp <- assay$snp
    if (is.null(snp) || !nrow(snp)) {
      return(marker_mismatch_observation(NA, NA))
    }
    strand <- assay$strand %||% aa$strand %||% "+"
    primer_seq <- if ("as_ref" %in% names(aa)) as.character(aa$as_ref[[1L]]) else NULL
    primer_len <- if ("as_len" %in% names(aa)) aa$as_len[[1L]] else NULL
    primer_tm <- if (is.data.frame(th) && "tm" %in% names(th)) {
      mean(th$tm[th$name %in% c("AS_ref", "AS_alt")])
    } else {
      NA_real_
    }
    primer_gc <- if ("as_gc" %in% names(aa)) aa$as_gc[[1L]] else NA_real_
    if (is.na(primer_tm) || is.nan(primer_tm)) primer_tm <- NA_real_
    marker_mismatch_observation(
      snp$ref[1L], unlist(snp$alt)[1L],
      strand = strand,
      primer_seq = primer_seq, primer_len = primer_len,
      primer_tm = primer_tm, primer_gc = primer_gc
    )
  })
  as_tm <- memo(function() {
    # ASQ's ALT primer carries the SNP mismatch at its penultimate base, so its
    # predicted Tm is lower than the designed REF primer by construction; the
    # 62-64 C rule (Kalendar 2022) is about the designed AS primers' window, so
    # ASQ is graded on the REF primer, not on the REF/ALT mean.
    if (identical(scheme, "asq")) {
      return(mean(th$tm[th$name == "AS_ref"]))
    }
    mean(th$tm[th$name %in% c("AS_ref", "AS_alt")])
  })
  com_tm <- memo(function() aa$com_tm)
  hair <- memo(function() min(th$hairpin_dg))
  cross <- memo(function() min(d$dg[d$a != d$b])) # worst hetero-dimer
  homo <- memo(function() min(d$dg[d$a == d$b])) # worst self-dimer
  run <- memo(function() max(longest_run(aa$as_ref), longest_run(aa$com)))
  amp <- memo(function() assay$amplicons)
  # in-silico PCR (only if computed): REF primer -> 1 product, ALT primer -> 0
  amp_obs <- memo(function() {
    a <- amp()
    if (is.null(a)) NA_real_ else max(a$n_products)
  })
  amp_pass <- memo(function() {
    a <- amp()
    if (is.null(a)) {
      FALSE
    } else {
      ref <- a$n_products[a$primer == "AS_ref"]
      alt <- a$n_products[a$primer == "AS_alt"]
      length(ref) == 1L && length(alt) == 1L && ref == 1L && alt == 0L
    }
  })
  # off-target: exact genome matches of all three primers when the ideogram has
  # them; a designed AS primer carries the allele (and sometimes a stabilising
  # mismatch), so it may not appear as an exact hit at all.  In that case the
  # pair's virtual-PCR products are the honest off-target count.  A shared COM
  # primer is not exempt: a second exact match can still prime elsewhere.
  ot_obs <- memo(function() {
    # the screen's per-primer count already excludes the intended site (T8)
    if (!is.null(assay$off_target_counts)) {
      return(as.numeric(max(assay$off_target_counts)))
    }
    ih <- assay$ideogram$hits
    if (is.null(ih) || !nrow(ih)) {
      return(NA_real_)
    }
    as_hits <- ih[ih$primer %in% c("AS_ref", "AS_alt", "COM"), , drop = FALSE]
    if (nrow(as_hits)) {
      return(as.numeric(max(table(as_hits$primer))))
    }
    a <- amp()
    if (is.null(a)) {
      return(NA_real_)
    }
    ref <- a$n_products[a$primer == "AS_ref"]
    alt <- a$n_products[a$primer == "AS_alt"]
    if (!length(ref) || !length(alt)) NA_real_ else as.numeric(max(0, ref - 1L) + alt)
  })
  ot_pass <- memo(function() {
    o <- ot_obs()
    is.na(o) || o <= 1
  })
  # T16 classes read from the marker's screen site table: exact / body (<= k
  # mismatches outside the 3' seed) / seed-mismatch per primer, and the
  # product_class of the screen's products.  Absent data reads zero (an old
  # marker without a site table has no tolerant evidence to count).
  class_sites <- function(what) {
    oc <- assay$off_target_classes
    if (is.null(oc) || !length(oc)) {
      return(0)
    }
    sum(vapply(oc, function(x) as.numeric(x[[what]] %||% 0), numeric(1)))
  }
  body_sites <- memo(function() class_sites("body"))
  seed_sites <- memo(function() class_sites("seed"))
  tolerant_products <- memo(function() {
    pr <- assay$products
    if (is.null(pr) || !length(pr)) {
      return(0)
    }
    sum(vapply(pr, function(d) {
      if (is.null(d) || !nrow(d) || !"product_class" %in% names(d)) {
        return(0)
      }
      pc <- as.character(d$product_class)
      sum(!is.na(pc) & pc == "tolerant")
    }, numeric(1)))
  })

  # one entry per registered check, keyed by label; `detail` (only the site class
  # carries one) falls back to NA
  checks <- list(
    "target site class" = function() {
      list(observed = NA_real_, pass = site_disc(), detail = site_class())
    },
    "ALT alleles (n)" = function() {
      list(observed = as.numeric(n_alt()), pass = n_alt() >= 1L)
    },
    "AS 3' mismatch base pair" = function() {
      info <- mismatch_info()
      sev <- info$severity
      list(
        # the class IS the observation: a categorical row must report the level it
        # graded, not a placeholder that hides which class was found.  It is
        # declared `textual` below, so an NA numeric `observed` is not treated
        # as missing data.  The pair itself is always shown in observed_text.
        observed = sev,
        observed_text = info$observed_text,
        # A pair Kwok 1990 does not classify is unknown, not bad: a missing
        # published class is not evidence against the primer.  Grading it as a
        # failure made every transversion (e.g. C>A) undesignable.
        pass = if (is.na(sev)) NA else sev %in% c("severe", "moderate", "minimal"),
        detail = info$detail
      )
    },
    "linked variants skipped (n)" = function() {
      list(observed = as.numeric(linked_skipped()), pass = linked_skipped() == 0L)
    },
    "ALT primer covers all ALTs" = function() {
      list(observed = as.numeric(n_uncovered()), pass = n_uncovered() == 0L)
    },
    "design relies on linkage" = function() {
      list(observed = as.numeric(linked_dependent()), pass = !linked_dependent())
    },
    "amplicon length (bp)" = function() {
      list(observed = aa$amplicon, pass = dplyr::between(aa$amplicon, amp_win[1L], amp_win[2L]))
    },
    "AS Tm (C)" = function() {
      list(observed = as_tm(), pass = dplyr::between(as_tm(), limits$as_tm[1], limits$as_tm[2]))
    },
    "COM Tm (C)" = function() {
      list(observed = com_tm(), pass = dplyr::between(com_tm(), limits$com_tm[1], limits$com_tm[2]))
    },
    "COM Tm >= AS Tm" = function() {
      list(observed = com_tm() - as_tm(), pass = com_tm() >= as_tm())
    },
    "AS GC" = function() {
      list(observed = aa$as_gc, pass = dplyr::between(aa$as_gc, limits$gc[1], limits$gc[2]))
    },
    "COM GC" = function() {
      list(observed = aa$com_gc, pass = dplyr::between(aa$com_gc, limits$gc[1], limits$gc[2]))
    },
    "longest homopolymer (bp)" = function() {
      list(observed = run(), pass = run() < limits$max_run)
    },
    "SSR (2-4 nt, >=3 copies)" = function() {
      list(
        observed = sum(lengths(find_repeats(c(aa$as_ref, aa$com)))),
        pass = !has_repeat(aa$as_ref) && !has_repeat(aa$com)
      )
    },
    "inverted repeat (arms>=4, loop<=6)" = function() {
      list(
        observed = sum(purrr::map_int(find_palindromes(c(aa$as_ref, aa$as_alt, aa$com)), nrow)),
        pass = !any(has_palindrome(c(aa$as_ref, aa$as_alt, aa$com)))
      )
    },
    "worst hairpin dG37" = function() {
      list(observed = hair(), pass = hair() >= limits$hairpin_dg)
    },
    "worst cross-dimer dG37" = function() {
      list(observed = cross(), pass = cross() >= limits$duplex_dg)
    },
    "worst homodimer dG37" = function() {
      list(observed = homo(), pass = homo() >= limits$homodimer_dg)
    },
    "AS 3' window variants (n)" = function() {
      list(observed = aa$as_n_3p, pass = !is.na(aa$as_dropout) | aa$as_n_3p == 0L)
    },
    "AS footprint variants (n)" = function() {
      list(observed = aa$as_n_var, pass = !is.na(aa$as_foot_dropout) | aa$as_n_var == 0L)
    },
    "COM footprint variants (n)" = function() {
      list(observed = aa$n_var, pass = !is.na(aa$com_dropout) | aa$n_var == 0L)
    },
    "AS 3' window dropout" = function() {
      list(observed = aa$as_dropout, pass = is.na(aa$as_dropout) | aa$as_dropout <= tol)
    },
    "AS footprint dropout" = function() {
      list(observed = aa$as_foot_dropout, pass = is.na(aa$as_foot_dropout) | aa$as_foot_dropout <= tol)
    },
    "COM footprint dropout" = function() {
      list(observed = aa$com_dropout, pass = is.na(aa$com_dropout) | aa$com_dropout <= tol)
    },
    "discrimination" = function() {
      disc <- assay$efficiency$discrimination[1L]
      list(
        observed = disc,
        pass = disc >= disc_floor,
        detail = if (is.na(disc) || disc >= disc_bar) {
          NA_character_
        } else if (disc >= disc_floor) {
          glue::glue(
            "medium risk: below min_disc {disc_bar} but within the {disc_margin} margin"
          )
        } else {
          glue::glue("high risk: more than {disc_margin} below min_disc {disc_bar}")
        }
      )
    },
    "in-silico PCR (REF 1 / ALT 0)" = function() {
      list(observed = amp_obs(), pass = amp_pass())
    },
    "off-target exact primer hits (n)" = function() {
      list(observed = ot_obs(), pass = ot_pass())
    },
    "in-silico PCR products (n)" = function() {
      list(observed = amp_obs(), pass = isTRUE(amp_obs() == 1L))
    },
    "off-target body sites (n)" = function() {
      o <- body_sites()
      list(observed = o, pass = o <= PRIMER_BLAST_BODY_SITE_LIMIT)
    },
    "off-target seed-mismatch sites (n)" = function() {
      o <- seed_sites()
      list(observed = o, pass = o <= PRIMER_BLAST_SEED_SITE_LIMIT)
    },
    "tolerant in-silico PCR products (n)" = function() {
      o <- tolerant_products()
      list(observed = o, pass = o <= PRIMER_BLAST_PRODUCT_LIMIT)
    },
    "off-target amplicon adverse class collision with REF" = function() {
      o <- adverse_collision_count(assay, "REF")
      list(observed = o, pass = if (is.na(o)) NA else o == 0)
    },
    "off-target amplicon adverse class collision with ALT" = function() {
      o <- adverse_collision_count(assay, "ALT")
      list(observed = o, pass = if (is.na(o)) NA else o == 0)
    },
    "trap amplicon adverse class collision" = function() {
      tb <- assay$trap_bands
      if (is.null(tb) || !nrow(tb)) {
        return(list(observed = 0, pass = TRUE))
      }
      hit <- (!is.na(tb$adverse_ref) & tb$adverse_ref == "collision") |
        (!is.na(tb$adverse_alt) & tb$adverse_alt == "collision")
      list(
        observed = length(unique(as.character(tb$homolog_id[hit]))),
        pass = !any(hit)
      )
    }
  )

  rows <- lapply(crit$label, function(l) {
    if (l %in% names(checks)) checks[[l]]() else list(observed = NA_real_, pass = NA)
  })
  # textual rows ("target site class", "AS 3' mismatch base pair") carry words;
  # the coercion is expected and stays silent (see marker_evaluation_table())
  observed <- vapply(rows, function(r) suppressWarnings(as.numeric(r$observed)), numeric(1))
  observed_text <- vapply(rows, function(r) {
    x <- r$observed_text %||% NA_character_
    if (!length(x) || is.na(x)) NA_character_ else as.character(x)
  }, character(1))
  limit <- crit$limit
  pass <- vapply(rows, function(r) {
    p <- r$pass
    if (!length(p) || is.na(p[1L])) NA else isTRUE(p[1L])
  }, logical(1))
  # A criterion the ladder lowered for *this* winner is judged against the bar the
  # selection actually applied, not the ideal, so an explicitly accepted
  # (relaxed, warned) result is not also reported as an acceptance failure (C5).
  # The floors are the method's tolerances for a soft gate, so the relaxed bar is
  # still an accepted value; `limit` then shows the bar that was in force.
  relaxed <- unique(c(assay$selection$relaxed, assay$selection$violated, assay$selection$as))
  # The relaxed bar must widen the window that is actually in force: for KASP that
  # is KASP_SNP_LIMITS$amplicon (50-150), not the published KASP_LIMITS (50-100).
  # Otherwise a relaxed winner passes the gate check and fails its own bar (C5).
  scheme_limits <- utils::modifyList(
    limits,
    list(amplicon = marker_amplicon_window(marker_scheme(scheme)$family, limits))
  )
  for (g in intersect(relaxed, names(KASP_GATE_CHECK))) {
    for (lab in KASP_GATE_CHECK[[g]]) {
      i <- match(lab, crit$label)
      if (is.na(i)) next
      bar <- marker_gate_relaxed_bar(lab, scheme_limits)
      limit[i] <- bar$limit
      pass[i] <- bar$test(observed[i])
    }
  }
  # The KASP path is reached by a `marker_assay` (or an unclassed mock): family
  # checks that belong to another marker class do not apply here rather than
  # being silently unknown.
  assay_native <- inherits(assay, "marker_assay") &&
    identical(scheme, as.character(assay$scheme %||% "kasp"))
  native <- identical(class(assay)[1L], paste0("marker_", scheme)) || assay_native
  fam_labs <- marker_family_check_labels(marker_scheme(scheme)$family)
  adv_labs <- names(MARKER_CHECK_ADVERSE)
  no_prod <- is.null(assay$products) || !length(assay$products)
  no_trap <- is.null(assay$traps) && is.null(assay$trap_hits) &&
    is.null(assay$trap_bands)
  out <- marker_evaluation_table(
    stage = crit$stage,
    criterion = crit$label,
    observed = observed,
    observed_text = observed_text,
    limit = limit,
    pass = pass,
    detail = vapply(rows, function(r) r$detail %||% NA_character_, character(1)),
    level = crit$level,
    not_applicable = (crit$label %in% fam_labs & !native) |
      (crit$label %in% adv_labs[1:2] & no_prod) |
      (crit$label == adv_labs[[3L]] & no_trap),
    # checks whose value is deliberately textual: a missing numeric observation
    # is the absence of a number, not the absence of data
    textual = c("target site class", "AS 3' mismatch base pair")
  )
  mm_i <- match("AS 3' mismatch base pair", crit$label)
  if (!is.na(mm_i)) {
    mm <- mismatch_info()
    mm_cols <- marker_mismatch_eval_columns(mm, nrow(out), mm_i)
    for (nm in names(mm_cols)) out[[nm]] <- mm_cols[[nm]]
  }
  # ZW2.2: the stamp is attached here, on the assembled evaluation only.  The
  # row constructor stays policy-only, so a table built by hand carries none.
  marker_with_population_checks(marker_with_stamp(out), assay)
}

#' Append the population / haplotype checks to a design-check table
#'
#' The population rows are chemistry-independent, so any marker carrying
#' `$population` gets them; a marker without one is returned unchanged.  The row
#' name is the criterion: `ALT freq` (the target is polymorphic in the supplied
#' population), `haplotypes` / `ALT haplotypes` (the population has both), and
#' `hap covered` (the designed primers bind the haplotypes they must).  Their
#' level is the target site, and no limit is published for them.
#'
#' The dosage axis travels with them as its own row, `allele dosage` (see
#' `marker_dosage_gate()`).
#'
#' An `unknown` row is not appended: it can neither certify nor doom a marker,
#' and the overall verdict already reads a stored marker's population layer, so
#' appending it would only change the table's row set.  A real dosage verdict
#' *is* appended, since it is evidence the verdict does not otherwise see.
#'
#' The `detail` column already holds the site class for the one textual check, so
#' the rows are appended rather than rebuilt.
#' @param out a checks tibble (see `marker_evaluation_table()`).
#' @param marker the marker or assay the table was built from.
#' @return `out`, with the graded population and dosage rows appended.
#' @keywords internal
#' @noRd
marker_with_population_checks <- function(out, marker) {
  pop <- marker_population_gate(marker)
  # an `unknown` population row must stay (a missing ALT frequency is `unknown`,
  # never dropped); only an ungreaded dosage row is omitted
  pop <- pop[!(pop$name == "allele dosage" & is.na(pop$pass)), , drop = FALSE]
  if (!nrow(pop)) {
    return(out)
  }
  extra <- marker_evaluation_table(
    stage = rep("assay", nrow(pop)),
    criterion = pop$name,
    observed = pop$observed,
    limit = rep(NA_character_, nrow(pop)),
    pass = pop$pass,
    level = rep("site", nrow(pop))
  )
  # T11: a population fact that could not be measured (unknown frequency /
  # unmeasured haplotype cover) is a warning gap, not a failed assay; a known
  # contradiction (monomorphic ALT frequency) stays blocking
  extra$severity <- ifelse(
    as.character(extra$status) == "unknown", "warning", "blocking"
  )
  # bind_rows() drops attributes; inherit the stamp of the table being extended
  marker_with_stamp(dplyr::bind_rows(out, extra), from = out)
}

#' Is an evaluation usable?
#'
#' Collapses an acceptance-check table into one verdict: `"usable"` only when
#' every *applicable* check is `pass`.  Each criterion declares a `severity`
#' (T11): a blocking `fail` (or a legacy `pass = FALSE`) is `"doomed"`, a
#' blocking `unknown` keeps the verdict `"unknown"`, and a warning criterion
#' that fails or is unknown makes the verdict `"warn"` (never `"doomed"` and
#' never a silent pass).  `not_applicable` rows are ignored - a check that does
#' not apply can neither certify nor doom a marker.
#'
#' A marker's *population* layer is part of this verdict (Z6).  When `x` is a
#' marker or assay carrying `$population`, its haplotype facts are folded in from
#' `marker_population_checks()` even if `$evaluation` was stored before those rows
#' existed: a site that is not polymorphic in the supplied population, or a primer
#' that cannot bind the haplotypes it must, dooms the marker, and a frequency that
#' is not known makes the verdict `"unknown"` rather than `"usable"`.
#'
#' @param x a checks tibble (see [marker_design_checks()]), or a marker/assay
#'   whose `$evaluation` is read, falling back to [marker_design_checks()].
#' @param limits thresholds; see [marker_design_checks()].
#' @return a single character: `"usable"`, `"warn"`, `"doomed"` or `"unknown"`.
#' @keywords internal
#' @noRd
#' Append the saturated-screen warning row to an evaluation table
#'
#' T13: a screen cut at its hit cap (`screens$saturated`, e.g. "max_target_seqs
#' (500) ... saturated, not clean") is invisible to the verdict unless it has an
#' evaluation row. The row is a warning (severity warning, status fail) carrying
#' the screen's own message, so the verdict becomes "warn" rather than reading
#' as a clean pass. An unsatured screen adds nothing.
#' @param ev the evaluation table.
#' @param screens the marker's screen record (its `$saturated` character vector).
#' @return the evaluation table, with the warning row when saturated.
#' @keywords internal
#' @noRd
marker_with_saturation <- function(ev, screens) {
  if (is.null(ev) || is.null(screens) || !length(screens$saturated)) {
    return(ev)
  }
  msgs <- unique(as.character(screens$saturated))
  row <- marker_evaluation_table(
    stage = "specificity",
    criterion = "screen saturated",
    observed = length(msgs),
    limit = "no saturated screen",
    pass = FALSE,
    detail = paste(msgs, collapse = " | "),
    level = "specificity"
  )
  row$severity <- "warning"
  marker_with_stamp(dplyr::bind_rows(ev, row), from = ev)
}

#' The declared severity of an evaluation row's criterion
#'
#' Reads the `severity` column of the criterion registry (`blocking` or
#' `warning`, T11) by label first and id second, so the verdict is data-driven
#' and never a text match in this file.  A criterion absent from the registry is
#' treated as blocking: an unknown bar must not be silently downgraded.
#' @param criterion character vector of criterion labels or ids (the
#'   `criterion` column of an evaluation table).
#' @param criteria the registry (see [criterion_spec()]).
#' @return character vector, `"blocking"` or `"warning"`.
#' @keywords internal
#' @noRd
criterion_severity <- function(criterion, criteria = criterion_spec()) {
  criterion <- as.character(criterion)
  # an evaluation row names an acceptance CHECK; gate and tier rows share some
  # labels ("discrimination" is both), so only check rows answer here
  checks <- as.data.frame(criteria)[criteria$role == "check", , drop = FALSE]
  idx <- match(criterion, checks$label)
  miss <- is.na(idx)
  idx[miss] <- match(criterion[miss], checks$id)
  sev <- as.character(checks$severity[idx])
  sev[is.na(sev)] <- "blocking"
  sev
}

evaluation_verdict <- function(x, limits = KASP_LIMITS, criteria = criterion_spec(limits)) {
  # an assay carries the thresholds it was designed against (ASQ's 100-200 bp and
  # 62-64 C windows, not KASP's), so its own object wins over the default
  if (!is.data.frame(x) && !is.null(x$limits)) limits <- x$limits
  ev <- if (is.data.frame(x)) {
    x
  } else {
    x$evaluation %||% tryCatch(
      marker_design_checks(x, limits = limits),
      error = function(e) NULL
    )
  }
  if (is.null(ev) || !nrow(ev)) {
    return("unknown")
  }
  # a stored `$evaluation` predates the population rows: fold them in read-only,
  # so the verdict cannot certify a marker the population data contradicts
  if (!is.data.frame(x)) {
    ev <- marker_with_population_checks(ev, x)
  }
  status <- evaluation_row_status(ev)
  # an explicit `severity` column (the population rows carry one) wins; else the
  # registry answers from the criterion's label/id; a legacy table with no
  # `criterion` column keeps the old all-blocking rule
  base <- if ("criterion" %in% names(ev)) {
    criterion_severity(ev$criterion, criteria)
  } else {
    rep("blocking", nrow(ev))
  }
  sev <- if ("severity" %in% names(ev)) {
    ifelse(is.na(ev$severity) | !nzchar(ev$severity), base, as.character(ev$severity))
  } else {
    base
  }
  blocking <- sev == "blocking"
  warning <- sev == "warning"
  if (any(status == "fail" & blocking)) {
    return("doomed")
  }
  if (any(status == "unknown" & blocking)) {
    return("unknown")
  }
  if (any((status == "fail" | status == "unknown") & warning)) {
    return("warn")
  }
  if (!any(status == "pass")) {
    return("unknown")
  }
  "usable"
}

#' The weakest evidence rung behind an evaluation's passing checks
#'
#' A verdict says a design cleared a set of bars; it says nothing about where
#' those bars came from.  This returns the **weakest** rung among the checks that
#' actually `pass` (the minimum of the ordered `evidence` ladder, see
#' `criterion_evidence()`), ignoring `fail`, `unknown` and `not_applicable` rows -
#' a check that did not pass cannot vouch for anything.  `NA` when nothing passes
#' (or when the checks carry no rung).
#'
#' The rule this exists to state: a `"usable"` verdict whose evidence is
#' `"rule_of_thumb"` certifies THAT THE DESIGN PASSED THIS PACKAGE'S HEURISTICS,
#' not that the threshold is validated.  It is deliberately not a fifth verdict
#' string.
#' @param x a checks tibble (see [marker_design_checks()]) or a marker/assay
#'   whose `$evaluation` is read, exactly as for `evaluation_verdict()`.
#' @param criteria the criterion registry the rungs are read from (see
#'   `criterion_spec()`).
#' @param scheme optional scheme id (see [marker_schemes()]); when `x` is a
#'   marker with a `$scheme` it is read from there.  A composed technology
#'   (roadmap Y1.2) caps the result at its forced `calibration_evidence`, so a
#'   composition of a calibrated preset still cannot look calibrated.
#' @return a single evidence rung (an ordered factor level, as character) or
#'   `NA_character_`.
#' @keywords internal
#' @noRd
evaluation_evidence <- function(x, criteria = criterion_spec(KASP_LIMITS),
                                scheme = NULL) {
  ev <- if (is.data.frame(x)) x else x$evaluation
  if (!is.data.frame(x) && is.null(scheme)) {
    scheme <- x$scheme %||% NULL
  }
  if (is.null(ev) || !nrow(ev)) {
    return(NA_character_)
  }
  status <- evaluation_row_status(ev)
  passed <- ev$criterion[status == "pass"]
  # a check's rung is its criterion's; a row the registry does not know has none
  rung <- criteria$evidence[match(passed, criteria$id)]
  rung <- rung[!is.na(rung)]
  if (!length(rung)) {
    return(NA_character_)
  }
  out <- as.character(min(rung))
  # A technology is assembled from a base preset, not fitted here; whatever
  # rungs that preset carries, the composition was never validated on its own,
  # so it may not certify more than a rule of thumb (roadmap Y1.2).
  cap <- if (is.null(scheme) || length(scheme) != 1L || is.na(scheme)) {
    NULL
  } else {
    marker_technology_def(scheme)$calibration_evidence
  }
  if (!is.null(cap)) {
    out <- as.character(min(criterion_evidence(out), criterion_evidence(cap)))
  }
  out
}
