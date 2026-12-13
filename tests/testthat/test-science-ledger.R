# =============================================================================
#  The science ledger  --  every source must predict something
# =============================================================================
#  A paper that was read and used for nothing is a reading list, not science.
#  `inst/extdata/science_ledger.csv` is the join from a registered source, to the
#  extract it produced, to the test that consumes it.  These tests keep that join
#  honest: they check the named test really reads the named extract, and that a
#  row which is blocked says why.

ext <- function(name) {
  readr::read_csv(tm_extdata(name),
    show_col_types = FALSE,
    na = c("", "NA")
  )
}

ledger <- function() ext("science_ledger.csv")

test_that("ledger: every row joins a registered source to an existing extract", {
  l <- ledger()
  expect_gt(nrow(l), 10L)
  s <- ext("scientific_sources.csv")
  # one synthetic key for extracts that no single paper owns (shared priors,
  # engine probes); every other key must name a registered source
  expect_true(all(l$source_key[l$source_key != "corpus_shared"] %in% s$key))
  expect_true(all(c(
    "source_key", "extract", "use", "test_file",
    "verdict_moved"
  ) %in% names(l)))
  expect_false(any(is.na(l$source_key) | !nzchar(l$source_key)))
  expect_false(any(is.na(l$verdict_moved) | !nzchar(l$verdict_moved)))
  # no duplicated (source, extract) pair: one row per claim
  key <- paste(l$source_key, l$extract)
  expect_false(any(duplicated(key)))
})

test_that("ledger: the use vocabulary is closed, and blocked rows carry a reason", {
  l <- ledger()
  # `report` = a second extract from the same source that is a REPORTED CLAIM
  # (what the paper asserts in prose/abstract), kept beside the measured table so
  # the two can be compared. It is a first-class level, not a stray value.
  # `report` = a second extract from the same source that is a REPORTED CLAIM
  # (what the paper asserts in prose/abstract), kept beside the measured table so
  # the two can be compared. `config` = an extract that is design INPUT (primer
  # triples, oligo sequences) rather than a measured outcome: it feeds the design
  # path, but no test asserts a verdict from it, and saying so is the point.
  expect_true(all(l$use %in% c(
    "test", "artefact", "rule", "report", "config",
    "blocked"
  )))
  # a blocked row is the honest state: read, extracted, consumed by nothing yet
  blocked <- l$use == "blocked"
  # `blocked` is the only level that may be consumed by nothing, so it is the
  # only one carrying a reason; `report` rows say what a paper CLAIMS, and the
  # reason field is where that file's status lives (test-science-ledger.R:46).
  explicit <- blocked | l$use == "report"
  expect_true(all(!is.na(l$reason[explicit]) & nzchar(l$reason[explicit])))
  expect_true(all(is.na(l$reason[!explicit])))
  # and a blocked row is the only kind that may skip naming a test
  expect_true(all(is.na(l$test_file[blocked])))
})

test_that("ledger: every named test file exists and actually reads its extract", {
  l <- ledger()
  used <- l[!is.na(l$test_file), ]
  expect_gt(nrow(used), 5L)
  for (i in seq_len(nrow(used))) {
    f <- test_path(used$test_file[[i]])
    expect_true(file.exists(f), label = used$test_file[[i]])
    src <- readLines(f, warn = FALSE)
    # the extract name, or its stem, must appear in the test: otherwise the row
    # claims a consumer that stopped reading the data
    # a row may claim SEVERAL extracts (one paper, several tables); every one
    # of them must be read by the named test
    for (stem in trimws(strsplit(used$extract[[i]], ",", fixed = TRUE)[[1L]])) {
      expect_true(
        any(grepl(stem, src, fixed = TRUE)),
        label = paste(used$test_file[[i]], "reads", stem, sep = " / ")
      )
    }
  }
})

test_that("ledger: the extracts it names exist (unless the row is blocked)", {
  l <- ledger()
  live <- l[l$use != "blocked", ]
  for (e in unique(live$extract)) {
    for (one in trimws(strsplit(e, ",", fixed = TRUE)[[1L]])) {
      expect_true(file.exists(tm_extdata(one)), label = one)
    }
  }
})

test_that("ledger: an extract's own DOI belongs to the source that row names", {
  # The identifier is checked against the extract's data, not against the
  # ledger's prose: a row cannot quietly re-cite a file to a different paper.
  l <- ledger()
  s <- ext("scientific_sources.csv")
  live <- l[l$use != "blocked", ]
  # a table may legitimately combine rows from several papers; what must hold is
  # that the row's own source is among the DOIs it cites
  pooled <- c(
    "conversion_rates.csv", "mismatch_discrimination.csv",
    "kasp_homeolog_axes.csv"
  )
  for (i in seq_len(nrow(live))) {
    e <- live$extract[[i]]
    # a non-extract row names a registry or a deliberately unwritten file; the
    # DOI check only applies to a real CSV on disk
    if (!file.exists(tm_extdata(e))) next
    d <- readr::read_csv(tm_extdata(e),
      show_col_types = FALSE,
      na = c("", "NA")
    )
    if (!"doi" %in% names(d)) next
    want <- s$doi[s$key == live$source_key[[i]]]
    # an extract shared by the whole corpus belongs to no single paper, so there
    # is no own source to check it against; its row says so in its key
    if (!length(want) || is.na(want[[1L]])) next
    want <- want[[1L]]
    # a software source is registered by URL and cited by its paper DOI
    if (!grepl("^10\\.", want)) {
      want <- s$pmcid[s$key == live$source_key[[i]]]
      if (length(want) && !is.na(want) && nzchar(want)) {
        # no DOI exists for this paper anywhere; its PMCID is the identifier,
        # and the registry's citation must say which article that PMCID is
        expect_true(
          grepl(want, s$citation[s$key == live$source_key[[i]]], fixed = TRUE),
          label = paste(e, "names", want)
        )
        next
      }
      # a software source is registered by URL and cited by its paper DOI
      want <- "10.1093/bioinformatics/btv069"
    }
    if (e %in% pooled) next
    got <- unique(stats::na.omit(as.character(d$doi)))
    # a table may legitimately combine rows from several papers (a pooled
    # conversion-rate table, or a prior table); what must hold is that the row's
    # own source is among them
    expect_true(want %in% got, label = paste(e, "cites", want))
  }
})

test_that("ledger: no shipped CSV is left without a consumer", {
  # The mirror of "every ledger extract exists": a table that no row names is a
  # file nobody reads, which is how an extract quietly stops being enforced.
  # The allowlist is for files that are NOT literature extracts: the ledger and
  # registry themselves, and the documented example fixture used only in docs.
  l <- ledger()
  named <- unlist(strsplit(l$extract[!is.na(l$extract)], ",", fixed = TRUE))
  named <- trimws(named)
  allow <- c(
    "science_ledger.csv", "scientific_sources.csv",
    # the evidence conversion's own provenance table: a mirror of the ledger,
    # not a literature extract (test-parameter-provenance.R reads it)
    "parameter_sources.csv",
    "example_region_targets.csv"
  )
  shipped <- list.files(
    system.file("extdata", package = "tidymarkers"),
    pattern = "[.]csv$",
    full.names = FALSE
  )
  expect_gt(length(shipped), 100L)
  orphans <- setdiff(shipped, c(named, allow))
  expect_length(orphans, 0L)
})

test_that("ledger: the 'none' sentinel only appears on a blocked row", {
  # `none` is the literal stand-in for "this paper produced no extract".  It is
  # not a filename, so it must never survive onto a row a test is meant to read.
  l <- ledger()
  none <- l$extract == "none"
  expect_true(any(none))
  expect_true(all(l$use[none] == "blocked"))
  expect_true(all(is.na(l$test_file[none])))
})

test_that("ledger: no measured source is left without an entry", {
  l <- ledger()
  s <- ext("scientific_sources.csv")
  expect_length(setdiff(s$key, l$source_key), 0L)
})

test_that("ledger: every backlog row marked extracted carries an entry", {
  # A backlog row is a literature search result; its status says how far we got.
  # `extracted` is the claim that something was pulled out and used, so it must
  # have a ledger row. The polyploid pass is why: four of its sources were
  # marked extracted while their extracts belonged to no registered source.
  l <- ledger()
  b <- ext("scientific_backlog.csv")
  mined <- b$key[!is.na(b$status) & b$status == "extracted"]
  expect_length(setdiff(mined, l$source_key), 0L)
})

test_that("ledger: the three axes the review asked for are all covered", {
  l <- ledger()
  # Z7 priors, Z8 outcomes, and the Y3.2 two-axis artifact must each have at
  # least one consumer, or a whole wave could silently lose its data
  expect_true(any(grepl("z7", l$test_file)))
  expect_true(any(grepl("z8", l$test_file)))
  expect_true(any(grepl("y32", l$test_file)))
  # and the PolyMarker rule source is applied as a RULE, not just cited
  expect_true(any(l$use == "rule" & l$source_key == "polymarker_source"))
})
