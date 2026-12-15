# The criterion registry is the single vocabulary for selection + acceptance,
# and check membership is family-based (KASP_FAMILY_CHECKS: marker-agnostic,
# KASP-selector *site*, and allele-specific).  These tests iterate over
# marker_schemes() and read each scheme's spec, so a new chemistry is covered with
# no edit here.

crit_mock <- function(scheme = "kasp") {
  p <- kasp_primers()
  # the amplicon acceptance window is per-family, so a "clean" mock must sit inside
  # the scheme's own window (a CAPS band is not 90 bp)
  amp <- as.integer(mean(marker_amplicon_window(marker_scheme(scheme)$family)))
  list(
    assay = tibble::tibble(
      amplicon = amp, as_ref = p[[1]], as_alt = p[[2]], com = p[[3]], com_tm = 60,
      as_gc = 0.5, com_gc = 0.5, n_var = 0L, as_n_3p = 0L, as_n_var = 0L,
      as_dropout = 0, as_foot_dropout = 0, com_dropout = 0
    ),
    thermo = tibble::tibble(name = names(p), tm = c(57, 57, 60), hairpin_dg = c(-1, -1, -1)),
    complementarity = tibble::tibble(
      a = rep(names(p), each = 3), b = rep(names(p), times = 3),
      dg = c(-2, -3, -4, -3, -2, -4, -4, -4, -3)
    ),
    amplicons = tibble::tibble(primer = c("AS_ref", "AS_alt"), n_products = c(1L, 0L)),
    efficiency = tibble::tibble(discrimination = 0.9)
  )
}

# the check a scheme's family should carry (used by the membership tests below)
family_checks <- function(scheme) {
  fam <- marker_scheme(scheme)$family
  classes <- KASP_FAMILY_CHECKS[[fam]] %||% character(0)
  c(
    KASP_CHECK_PRIMER,
    if ("site" %in% classes) KASP_CHECK_SITE,
    if ("as" %in% classes) KASP_CHECK_AS,
    # the family constants hold criterion ids; the registry labels are their names
    unname(names(MARKER_FAMILY_CHECKS[[fam]])) %||% character(0)
  )
}

test_that("marker_criteria declares gates, tiers and checks with metadata", {
  crit <- marker_criteria()
  # `rule` is the snapshot multiplex-rule class (§U): stated guidance with no
  # continuous limit, so it is neither a gate, a tier, nor a check.
  expect_setequal(unique(crit$role), c("gate", "tier", "check", "rule"))
  expect_true(all(c("stage", "id", "label", "level", "hard", "limit", "target", "order", "schemes") %in% names(crit)))
  # ZW4: the spec carries the evidence rung (the public view does not expose it yet),
  # right after the deprecated `calibrated` column so no existing column moves
  spec <- tidymarkers:::criterion_spec(KASP_LIMITS)
  expect_true(all(c("source", "calibrated", "evidence") %in% names(spec)))
  expect_equal(
    match("evidence", names(spec)), match("calibrated", names(spec)) + 1L
  )
  expect_true(all(crit$stage %in% c(
    "site", "as", "pair", "duplex", "asq", "caps", "arms", "hrm", "assay",
    marker_schemes()$scheme
  )))
  expect_true(any(crit$hard))
  # every criterion names at least one scheme, and all of them are registered
  expect_true(all(lengths(crit$schemes) >= 1L))
  expect_true(all(unlist(crit$schemes) %in% marker_schemes()$scheme))
  # the gates are the constants, and the hard ones are exactly those off the ladder
  pgate <- crit$id[crit$role == "gate" & crit$stage == "pair"]
  expect_setequal(pgate, paste0("pair:gate:", KASP_GATES_PAIR))
  expect_setequal(
    crit$id[crit$role == "gate" & crit$hard & crit$stage %in% c("as", "pair")],
    c(
      sprintf("as:gate:%s", setdiff(KASP_GATES_AS, KASP_RELAX_AS)),
      sprintf("pair:gate:%s", setdiff(KASP_GATES_PAIR, KASP_RELAX_PAIR))
    )
  )
})

test_that("ZW4.6: a criterion names a source only where one states the bar", {
  spec <- tidymarkers:::criterion_spec(KASP_LIMITS)
  map <- tidymarkers:::criterion_sources()
  # every override points at a real criterion, with a non-empty citation
  expect_true(all(names(map) %in% spec$id))
  expect_false(anyNA(map) || any(!nzchar(map)))
  expect_identical(anyDuplicated(names(map)), 0L)
  # ZW4.6 moved these rows off the default; every other row keeps it
  expect_true(all(spec$source[match(names(map), spec$id)] == map))
  # a row off the map either keeps the default, or names a registry key
  unnamed <- unique(spec$source[!spec$id %in% names(map)])
  expect_true(all(
    unnamed == "package assumption" |
      unnamed %in% utils::read.csv(tm_extdata("scientific_sources.csv"))$key
  ))
  # the citation is a KEY of the source registry, not prose a reader cannot look up
  expect_true(all(map %in% utils::read.csv(tm_extdata("scientific_sources.csv"))$key))
})

test_that("ZW4.6: a raised rung always has a printed source", {
  spec <- tidymarkers:::criterion_spec(KASP_LIMITS)
  ev <- tidymarkers:::criterion_evidence_sources()
  # every raised rung names a real criterion and a legal ladder value
  expect_true(all(names(ev) %in% spec$id))
  expect_identical(anyDuplicated(names(ev)), 0L)
  expect_true(all(ev %in% tidymarkers:::CRITERION_EVIDENCE))
  # the rung on the row is the one the map names
  expect_true(all(as.character(spec$evidence[match(names(ev), spec$id)]) == ev))
  # a raised rung is never above the base without a citation: every raised row
  # is also in criterion_sources(), so it names a registry key
  expect_true(all(names(ev) %in% names(tidymarkers:::criterion_sources())))
  # and every raised row is off the default source
  expect_false(any(spec$source[match(names(ev), spec$id)] == "package assumption"))
})

test_that("ZW4.6: a tier splits into a printed target and a package policy", {
  spec <- tidymarkers:::criterion_spec(KASP_LIMITS)
  tiers <- spec[spec$role == "tier", ]
  expect_gt(nrow(tiers), 0L)
  # every tier has a reference point (the citable half), sourced or not
  expect_false(anyNA(tiers$target))
  expect_true(all(nzchar(tiers$target)))
  # the aggregation policy is a package decision, declared once, and no source
  # overlay ever promotes it: `evidence` on a tier row is the target's rung
  expect_identical(
    tidymarkers:::CRITERION_TIER_POLICY_EVIDENCE, "rule_of_thumb"
  )
  expect_identical(tiers$limit, rep(tidymarkers:::CRITERION_TIER_LIMIT, nrow(tiers)))
  # a promoted tier names its target's source; an unsourced tier keeps the
  # package default and the weakest rung
  promoted <- as.character(tiers$evidence) != "rule_of_thumb"
  expect_true(any(promoted))
  expect_true(all(tiers$source[promoted] != "package assumption"))
  expect_true(all(tiers$source[!promoted] == "package assumption"))
  expect_true(all(as.character(tiers$evidence[!promoted]) == "rule_of_thumb"))
  # only a tier row carries a target
  expect_true(all(is.na(spec$target[spec$role != "tier"])))
  # the public view exposes the same split
  expect_true("target" %in% names(marker_criteria()))
})

test_that("ZW4.6: every criterion carries a machine-checkable provenance statement", {
  spec <- tidymarkers:::criterion_spec(KASP_LIMITS)
  prov <- utils::read.csv(tm_extdata("criterion_provenance.csv"), stringsAsFactors = FALSE)
  expect_setequal(names(prov), c("id", "source", "reason_class", "reason"))
  # one row per criterion, and no criterion left out
  expect_identical(anyDuplicated(prov$id), 0L)
  expect_length(prov$id, length(spec$id))
  expect_setequal(prov$id, spec$id)
  # the shipped source is the spec's source, so the two cannot drift
  src <- spec$source[match(prov$id, spec$id)]
  expect_identical(prov$source, src)
  # every named source joins the registry, so offsets/ledger can key on it
  keys <- utils::read.csv(tm_extdata("scientific_sources.csv"))$key
  named <- !is.na(prov$source) & prov$source != "package assumption"
  expect_true(all(prov$source[named] %in% keys))
  allowed <- c(
    "named_source", "conditions_unstated", "simulator_threshold",
    "inherited_geometry", "scheme_constant"
  )
  expect_false(anyNA(prov$reason_class))
  expect_true(all(prov$reason_class %in% allowed))
  expect_true(all(nzchar(prov$reason)))
  # a named row says so; every default row names why no source states the bar
  unnamed <- prov$source == "package assumption"
  expect_true(all(prov$reason_class[!unnamed] == "named_source"))
  expect_true(all(prov$reason_class[unnamed] %in% setdiff(allowed, "named_source")))
  expect_true(any(unnamed))
})

test_that("the check classes partition the registered checks", {
  labels <- marker_criteria()$label[marker_criteria()$role == "check"]
  family_labels <- unique(unlist(lapply(MARKER_FAMILY_CHECKS, names), use.names = FALSE))
  expect_setequal(
    c(KASP_CHECK_PRIMER, KASP_CHECK_SITE, KASP_CHECK_AS, family_labels), labels
  )
  # 12 marker-agnostic (T16 adds body sites, seed sites and tolerant products)
  # + 5 site + 14 allele-specific + 33 family-specific = 64
  # (the 14th is `as_mismatch_type`, Z0.4: the terminal mismatch's Kwok class;
  # the 30th family check is `family_single_base`, §W; the collision rows
  # are the caps adverse-band and trap-band criteria)
  expect_length(KASP_CHECK_PRIMER, 12L)
  expect_length(KASP_CHECK_SITE, 5L)
  expect_length(KASP_CHECK_AS, 14L)
  expect_length(family_labels, 33L)
  expect_length(labels, 64L)
  # distinct classes: a base check is never also family-specific
  expect_length(intersect(c(KASP_CHECK_PRIMER, KASP_CHECK_SITE, KASP_CHECK_AS), family_labels), 0L)
  expect_length(intersect(KASP_CHECK_PRIMER, KASP_CHECK_SITE), 0L)
  expect_length(intersect(KASP_CHECK_PRIMER, KASP_CHECK_AS), 0L)
  expect_length(intersect(KASP_CHECK_SITE, KASP_CHECK_AS), 0L)
})

test_that("every scheme carries exactly its family's check classes", {
  for (sc in marker_schemes()$scheme) {
    chk <- marker_criteria(scheme = sc)
    chk <- chk$label[chk$role == "check"]
    # C2: a scheme carries only the checks its chemistry obeys
    expect_true(all(chk %in% family_checks(sc)), info = sc)
    # ... and every marker-agnostic check is there (it holds for any primer pair)
    expect_true(all(KASP_CHECK_PRIMER %in% chk), info = sc)
    # the AS-only and site checks track the family, never the scheme
    info <- marker_scheme(sc)
    as_family <- "as" %in% (KASP_FAMILY_CHECKS[[info$family]] %||% character(0))
    expect_equal(any(KASP_CHECK_AS %in% chk), as_family, info = sc)
  }
  # the multiplex rules are duplex-only
  expect_true(all(paste0("duplex:gate:", KASP_GATES_DUPLEX) %in% marker_criteria(scheme = "duplex")$id))
  expect_false(any(grepl("duplex", marker_criteria(scheme = "kasp")$id)))
})

test_that("the AS/COM oligo checks reach only families with an AS primer (C2)", {
  # an AS/COM Tm or GC window is meaningless where those oligos do not exist, so
  # the moved labels follow the `as` class and never leak to a flanking pair.
  as_com <- c("AS Tm (C)", "COM Tm (C)", "AS GC", "COM GC")
  for (sc in marker_schemes()$scheme) {
    crit <- marker_criteria(scheme = sc)
    chk <- crit$label[crit$role == "check"]
    classes <- KASP_FAMILY_CHECKS[[marker_scheme(sc)$family]] %||% character(0)
    expect_equal(all(as_com %in% chk), "as" %in% classes, info = sc)
  }
})

test_that("marker_design_checks returns exactly the registry's checks, in order", {
  for (sc in marker_schemes()$scheme) {
    crit <- marker_criteria(scheme = sc)
    checks <- crit[crit$role == "check", ]
    ch <- marker_design_checks(crit_mock(sc), scheme = sc)
    expect_equal(ch$criterion, checks$label, info = sc)
    expect_equal(ch$limit, checks$limit, info = sc)
    # a KASP mock cannot supply CAPS/LAMP/RPA/... fields; those checks are
    # unknown/not_applicable and must never be reported as a failure.  Every
    # check that is actually evaluable must pass, and `pass` is exactly the
    # logical view of `status`.
    expect_false(any(ch$status == "fail"), info = sc)
    expect_true(all(ch$pass[ch$status == "pass"]), info = sc)
    expect_equal(ch$pass, ch$status == "pass", info = sc)
  }
})

test_that("two in-silico products fail the product-count check", {
  mock <- crit_mock("primer")
  mock$amplicons$n_products <- c(2L, 0L)
  ch <- marker_design_checks(mock, scheme = "primer")
  row <- ch[ch$criterion == "in-silico PCR products (n)", ]
  expect_equal(row$observed, 2)
  expect_equal(as.character(row$status), "fail")
  expect_equal(row$limit, "<= 1")
})

test_that("a criterion's threshold and its rendered limit cannot diverge (Z2)", {
  spec <- tidymarkers:::criterion_spec()
  crit <- marker_criteria()
  # the public view is a projection of the spec, row for row
  expect_equal(nrow(crit), nrow(spec))
  expect_equal(crit$id, spec$id)
  expect_equal(crit$limit, spec$limit)

  numeric_bar <- vapply(
    spec$bounds, function(b) is.numeric(b) && length(b) >= 2L, logical(1)
  )
  # a KASP bar is rendered from its own bound, by the one formatter
  kasp <- numeric_bar & spec$scope == "kasp"
  expect_gt(sum(kasp), 0L)
  expect_equal(
    crit$limit[kasp],
    vapply(spec$bounds[kasp], tidymarkers:::criterion_bound_text, character(1))
  )
  # a family bar keeps its published prose, but its numbers must be in that prose
  fam <- numeric_bar & spec$scope == "family"
  expect_gt(sum(fam), 0L)
  for (i in which(fam)) {
    for (v in spec$bounds[[i]][is.finite(spec$bounds[[i]])]) {
      expect_true(
        grepl(as.character(v), crit$limit[[i]], fixed = TRUE),
        info = paste(spec$id[[i]], "bound", v, "absent from", crit$limit[[i]])
      )
    }
  }
})

test_that("an open-bound family bar renders its finite end, never `NA`", {
  spec <- tidymarkers:::criterion_spec()
  open <- Filter(
    function(b) is.numeric(b) && length(b) >= 2L && any(is.infinite(b)),
    spec$bounds
  )
  expect_gt(length(open), 0L)
  txt <- vapply(open, tidymarkers:::criterion_bound_text, character(1))
  expect_false(anyNA(txt))
  expect_false(any(grepl("NA", txt, fixed = TRUE)))
})

test_that("the scheme filter moves the amplicon bound and its limit together (Z2)", {
  for (sc in c("caps", "lamp", "ssr", "taqman")) {
    win <- tidymarkers:::marker_amplicon_window(marker_scheme(sc)$family)
    lim <- KASP_LIMITS
    lim$amplicon <- win
    spec <- tidymarkers:::criterion_spec(lim)
    i <- match("amplicon", spec$id)
    # one object: the bound the selector grades against and the text the results
    # show are the same numbers
    expect_equal(spec$bounds[[i]], win, info = sc)
    crit <- marker_criteria(scheme = sc)
    expect_equal(
      crit$limit[match("amplicon length (bp)", crit$label)],
      spec$limit[[i]],
      info = sc
    )
  }
})

test_that("the criterion spec keeps its typed class and every documented column (ZA6)", {
  spec <- tidymarkers:::criterion_spec()
  expect_s3_class(spec, "marker_criteria")
  # the constructor must not drop a documented column (it did: `family`)
  expect_true(all(c("family", "bounds", "evidence", "schemes") %in% names(spec)))

  # family check rows name their family; the marker-agnostic primer/site
  # checks are also scoped `family` (they apply to every family) and leave the
  # column `NA` - absent only if the constructor dropped it
  fam <- spec$scope == "family"
  expect_gt(sum(fam), 0L)
  named <- grepl("^family_", spec$id)
  expect_true(all(named <= fam))
  expect_false(anyNA(spec$family[named]))
  expect_true(all(is.na(spec$family[!named])))

  # subsetting restores the class through vctrs, for both row and column cuts
  expect_s3_class(spec[1:3, ], "marker_criteria")
  expect_s3_class(spec[spec$role == "gate", ], "marker_criteria")
  expect_s3_class(spec[, c("id", "label")], "marker_criteria")

  # two classed specs bind to a classed spec, in either order
  expect_s3_class(dplyr::bind_rows(spec, spec), "marker_criteria")
  expect_s3_class(dplyr::bind_rows(spec[0, ], spec), "marker_criteria")
  expect_s3_class(vctrs::vec_c(spec, spec), "marker_criteria")

  # the vctrs ptype is the contract: a plain tibble on either side downgrades
  # rather than half-upgrading (dplyr, not vctrs, keeps the class when the typed
  # frame comes first, so the contract is asserted where it is defined)
  plain <- tibble::as_tibble(spec)
  expect_false(inherits(vctrs::vec_rbind(spec, plain), "marker_criteria"))
  expect_false(inherits(vctrs::vec_rbind(plain, spec), "marker_criteria"))
  expect_false(inherits(vctrs::vec_c(spec, plain), "marker_criteria"))
  expect_false(inherits(vctrs::vec_c(plain, spec), "marker_criteria"))

  # base rbind() is not vctrs: it keeps the class of its first argument, so the
  # mixed order is a named limit (the `vec_c()`/`vec_rbind()` paths above are
  # the contract; a `rbind.marker_criteria` method would add S3 surface for no
  # caller)
  expect_s3_class(rbind(spec, spec), "marker_criteria")
  expect_s3_class(rbind(spec, plain), "marker_criteria")
})

test_that("the criterion constructor refuses a table missing a documented column", {
  spec <- tidymarkers:::criterion_spec()
  bad <- spec[, setdiff(names(spec), "family")]
  expect_error(tidymarkers:::new_marker_criteria(bad), "missing column")
  expect_error(tidymarkers:::new_marker_criteria(spec[, c("id", "label")]), "missing column")
})

test_that("a limits list is judged by field shape, not only finiteness", {
  full <- KASP_LIMITS
  full$as_tm <- 60
  expect_error(as_limits(full), "two-number window")
  expect_error(as_limits(KASP_LIMITS[c("as_tm", "com_tm")]), "is missing")
  reversed <- KASP_LIMITS
  reversed$amplicon <- c(100, 50)
  expect_error(as_limits(reversed), "increasing")
  percent <- KASP_LIMITS
  percent$gc <- c(40, 60)
  expect_error(as_limits(percent), "increasing fractions")
  empty <- KASP_LIMITS
  empty$amplicon <- c(0, 100)
  expect_error(as_limits(empty), "positive window")
  expect_identical(as_limits(KASP_LIMITS), KASP_LIMITS)
})

test_that("a criteria table carries the limits it rendered and feeds them back", {
  # the design path ranks by pcr_efficiency(), which needs the engine
  skip_if_no_oligoarrayaux()
  crit <- marker_criteria()
  expect_s3_class(crit, "criteria")
  expect_identical(as_limits(crit), KASP_LIMITS)
  expect_identical(as_limits(KASP_LIMITS), KASP_LIMITS)
  expect_error(as_limits(data.frame(x = 1)), "marker_criteria")
  expect_error(as_limits(list(ampliconn = c(50, 100))), "Unknown limit")
  expect_error(as_limits(list(amplicon = c(50, NA))), "finite")
  expect_error(as_limits(list(c(50, 100))), "needs a name")

  w <- Biostrings::DNAString(bseq(600L, 2L))
  genome <- Biostrings::DNAStringSet(c(Chr1 = w))
  target <- tibble::tibble(
    chrom = "Chr1", pos = 300L,
    ref = as.character(Biostrings::subseq(w, 300L, 300L)), alt = "G"
  )
  if (identical(target$ref, "G")) target$alt <- "A"
  assay <- assemble_kasp_assay(genome, target, flank = 150L, cores = 1L)
  if (inherits(assay, "marker_doomed")) skip("fixture target is not designable")
  by_table <- marker_design_checks(assay, limits = crit)
  by_list <- marker_design_checks(assay, limits = KASP_LIMITS)
  expect_identical(by_table, by_list)
})

test_that("a numeric bound is parsed, never executed", {
  parse_bound <- tidymarkers:::criterion_parse_bound
  expect_equal(parse_bound("c(0.4, 0.6)", "numeric"), c(0.4, 0.6))
  # a call hiding behind c() stays text: a threshold is data, not code
  expect_identical(
    parse_bound("c(1, system('true'))", "numeric"),
    "c(1, system('true'))"
  )
})

test_that("marker_design_checks refuses a value that is not an assay, by its argument name", {
  # `$` on an atomic named neither the argument nor its class (ADR 0151)
  expect_error(marker_design_checks(42), "not an assembled assay", fixed = TRUE)
  expect_error(marker_design_checks("a"), "it is <character>", fixed = TRUE)
  expect_error(marker_design_checks(data.frame(a = 1)), "it is <data.frame>", fixed = TRUE)
})

test_that("a doomed target is one explicit row with its reason, not an unknown scheme", {
  # T-DEBT-CLEAN.3: the scheme used to be read from the class name, so a
  # `marker_doomed` object died with `Unknown marker scheme doomed` instead of
  # reporting the reason it already carries.
  snp <- tibble::tibble(chrom = "Chr1", pos = 100L, ref = "A", alt = "G")
  reason <- "Every screened pairing has a primer with more than one exact genome match."
  d <- marker_doomed(reason, "pair", snp, NULL)
  ch <- marker_design_checks(d)
  expect_equal(nrow(ch), 1L)
  expect_equal(ch$criterion, "doomed")
  expect_equal(as.character(ch$status), "fail")
  expect_false(ch$pass)
  expect_equal(ch$detail, reason)
  expect_equal(ch$stage, "pair")
  expect_identical(evaluation_verdict(ch), "doomed")
})

test_that("a lower-case primer set is measured, not filtered out (ZV212)", {
  # ADR 0122: a lower-case primer is the same primer.  The generic checklist
  # reads only `^[ACGT]+$`, so a hand-built or imported marker whose primers are
  # lower-case answered every primer check with `NA`.
  prim <- c(forward = "ACGTTGCAACGTTGCAACG", reverse = "TTGCAACGTTGCAACGTTGC")
  mk <- function(p) {
    structure(
      list(scheme = "taqman", primers = list(forward = p[[1L]], reverse = p[[2L]])),
      class = c("marker_taqman", "marker")
    )
  }
  upper <- marker_design_checks(mk(prim), scheme = "primer")
  ch <- marker_design_checks(mk(tolower(prim)), scheme = "primer")
  measured <- c("longest homopolymer (bp)", "worst hairpin dG37", "worst homodimer dG37")
  expect_true(all(is.finite(ch$observed[ch$criterion %in% measured])))
  expect_equal(ch$observed, upper$observed)
  expect_equal(ch$status, upper$status)
})

test_that("a lower-case LAMP FIP still carries the ALT base at its 3' end (ZV213)", {
  # The ZV212 fold reached the ACGT filter, not the two LAMP rows that compare a
  # primer's 3' base with the ALT allele: those are a verdict, so a lower-case FIP
  # that ends in the ALT base was reported as `observed = 0`, `pass = FALSE`.
  mk <- function(fip) {
    structure(
      list(
        scheme = "lamp",
        snp = list(chrom = "Chr1", pos = 100L, ref = "A", alt = "T"),
        primers = list(
          FIP = fip, BIP = "ACGTTGCAACGTACGTAC", F3 = "ACGTACGTACGTACGTAC",
          B3 = "TGCATGCATGCATGCATG", forward = "ACGTACGTACGTACGTAC",
          reverse = "TGCATGCATGCATGCATG", start = 90L, end = 140L
        )
      ),
      class = c("marker_lamp", "marker")
    )
  }
  row <- function(m) {
    t <- marker_design_checks(m, scheme = "lamp")
    t[t$criterion == "FIP 3' ALT", c("observed", "pass")]
  }
  alt_upper <- row(mk("ACGTACGTACGTACGTT"))
  alt_lower <- row(mk("acgtacgtacgtacgtt"))
  ref_lower <- row(mk("acgtacgtacgtacgta"))
  expect_equal(alt_upper$observed, 1)
  expect_equal(alt_lower$observed, 1)
  expect_true(alt_lower$pass)
  expect_equal(ref_lower$observed, 0)
  expect_false(ref_lower$pass)
})

test_that("a homopolymer is counted in any case, and unreadable input is unknown (ZV214)", {
  run <- tidymarkers:::longest_run
  expect_equal(run("ACGTAAAA"), 4)
  expect_equal(run("acgtaaaa"), 4)
  expect_equal(run("AcgTaaaa"), 4)
  # a sequence with nothing to count is unknown: -Inf would pass every `<` bar
  expect_true(is.na(run("NNNN")))
  expect_true(is.na(run("")))
  expect_true(is.na(run(NA_character_)))
  expect_warning(run("NNNN"), NA)
})

test_that("the KASP gate and designer share one amplicon window (NT02-CLOSE-F3)", {
  designer_window <- eval(
    formals(assemble_kasp_assay)$limits,
    envir = asNamespace("tidymarkers")
  )$amplicon
  expect_identical(marker_amplicon_window("kasp"), c(50, 150))
  expect_identical(marker_amplicon_window("kasp"), designer_window)
  expect_identical(specificity_policy("kasp")$amplicon, designer_window)
})

test_that("the presentation claims doc names the criteria count the code returns (T4-213-STALE)", {
  path <- testthat::test_path("..", "..", "docs", "presentation-claims-2026-11-30.md")
  testthat::skip_if_not(file.exists(path), "docs/ is not shipped in the built package")
  doc <- readLines(path, warn = FALSE, encoding = "UTF-8")
  m <- regmatches(doc, gregexpr("[0-9]+ criteria", doc))
  hit <- unlist(m, use.names = FALSE)
  expect_gt(length(hit), 0L)
  # one claim, so a stale number cannot hide behind a second one
  expect_length(unique(hit), 1L)
  named <- as.integer(sub(" criteria$", "", unique(hit)))
  expect_identical(named, nrow(marker_criteria()))
  prov <- utils::read.csv(tm_extdata("criterion_provenance.csv"), stringsAsFactors = FALSE)
  expect_identical(named, nrow(prov))
})
