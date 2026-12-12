# optimize_panel() is the panel-level decision: coverage first, then the fewest
# one-pot reactions, then cost.  These tests pin the three claims the artefact
# rests on: the result is the exact optimum on a small instance (checked against
# a brute-force oracle), every pot re-passes the public matrix, and the Omsk
# panel is covered for every locus that has an assay.

# Brute force: choose one candidate per locus, enumerate every set partition,
# and keep the lexicographic minimum (pots, cost).  Only for small fixtures.
brute_panel <- function(assays, loci, max_markers = 4L) {
  choices <- split(seq_len(nrow(assays)), assays$locus)
  grid <- expand.grid(choices[loci], KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  partitions <- function(x) {
    if (!length(x)) {
      return(list(list()))
    }
    out <- list()
    for (p in partitions(x[-1L])) {
      out <- c(out, list(c(list(x[[1L]]), p)))
      for (k in seq_along(p)) {
        q <- p
        q[[k]] <- c(x[[1L]], q[[k]])
        out <- c(out, list(q))
      }
    }
    out
  }
  best <- list(pots = Inf, cost = Inf)
  for (r in seq_len(nrow(grid))) {
    idx <- as.integer(grid[r, ])
    for (pot in partitions(idx)) {
      if (any(lengths(pot) > max_markers)) next
      fits <- all(vapply(pot, function(g) {
        one_pot_compatible(assays[g, , drop = FALSE])
      }, logical(1)))
      if (!fits) next
      cost <- sum(assays$cost[idx])
      if (length(pot) < best$pots || (length(pot) == best$pots && cost < best$cost)) {
        best <- list(pots = length(pot), cost = cost)
      }
    }
  }
  best
}

optimize_fixture <- function() {
  data.frame(
    label = c("a1", "a2", "b1", "b2", "c1"),
    locus = c("a", "a", "b", "b", "c"),
    scheme = "kasp",
    tm = c(58, 62, 66, 62, 62),
    amplicon = c(100, 110, 120, 130, 140),
    channel = NA_character_,
    cost = c(1, 3, 1, 3, 1)
  )
}

test_that("the search returns the exact (pots, cost) optimum, not the cheap greedy", {
  assays <- optimize_fixture()
  res <- optimize_panel(assays)
  expect_true(res$proven)
  expect_equal(res$n_pots, 1L)
  expect_equal(res$n_reactions, 1L)
  expect_equal(res$cost, 8) # 7 of synthesis + 1 for the single reaction
  expect_equal(unname(res$cost_components[c("assays", "reactions")]), c(7, 1))
  expect_setequal(res$selected$label, c("a2", "b2", "c1"))

  oracle <- brute_panel(assays, c("a", "b", "c"))
  expect_equal(res$n_pots, oracle$pots)
  expect_equal(unname(res$cost_components[["assays"]]), oracle$cost)
})

test_that("the result is invariant to row order", {
  assays <- optimize_fixture()
  a <- optimize_panel(assays)
  b <- optimize_panel(assays[rev(seq_len(nrow(assays))), , drop = FALSE])
  expect_equal(a$n_pots, b$n_pots)
  expect_equal(a$cost, b$cost)
  expect_setequal(a$selected$label, b$selected$label)
})

test_that("every selected pot re-passes the public matrix and the marker cap", {
  res <- optimize_panel(optimize_fixture())
  for (p in unique(res$selected$pot)) {
    rows <- res$selected[res$selected$pot == p, , drop = FALSE]
    expect_lte(nrow(rows), 4L)
    expect_true(one_pot_compatible(as.data.frame(rows)))
  }
})

test_that("uncovered and infeasible loci are reported, not dropped", {
  assays <- data.frame(
    label = c("a1", "b1", "b2"),
    locus = c("a", "b", "b"),
    scheme = "kasp",
    tm = c(60, 60, NA),
    amplicon = c(100, 130, 160)
  )
  res <- optimize_panel(assays, loci = c("a", "b", "missing"))
  expect_equal(res$uncovered, "missing")
  expect_equal(res$coverage, c(covered = 2L, total = 3L))
  expect_equal(res$infeasible$label, "b2")
  expect_match(res$infeasible$reason, "tm_span")
  expect_false("b2" %in% res$selected$label)
})

test_that("a multi-locus assay covers all its loci and alternatives show the swap", {
  assays <- data.frame(
    label = c("both", "a1", "b1"),
    scheme = "kasp",
    tm = c(60, 60, 60),
    amplicon = c(100, 120, 140),
    cost = c(2, 1, 1)
  )
  assays$covers <- list(c("a", "b"), "a", "b")
  res <- optimize_panel(assays)
  expect_equal(res$n_pots, 1L)
  expect_equal(res$cost, 3) # 2 of synthesis + 1 reaction
  expect_equal(res$selected$label, "both")
  expect_true(all(c("a", "b") %in% res$selected$covers[[1L]]))
  expect_true(nrow(res$alternatives) >= 2L)
})

test_that("primers turn on the cross-dimer screen", {
  assays <- data.frame(
    label = c("a", "b"),
    locus = c("a", "b"),
    scheme = "kasp",
    tm = c(60, 60),
    amplicon = c(100, 120)
  )
  assays$primers <- list(
    c(AS_ref = "AAAAAA", COM = "CCCCCC"),
    c(AS_ref = "TTTTTT", COM = "GGGGGG")
  )
  structural <- optimize_panel(assays[, setdiff(names(assays), "primers")])
  screened <- optimize_panel(assays)
  expect_equal(structural$n_pots, 1L)
  expect_equal(screened$n_pots, 2L)

  # a structural run is never a one-pot claim, even when `proven` is TRUE
  expect_true(structural$proven)
  expect_identical(structural$screen, "structural")
  expect_equal(structural$n_primers, 0L)
  expect_false(structural$one_pot_ready)

  expect_identical(screened$screen, "cross_dimer")
  expect_equal(screened$n_primers, 4L) # two assays x two oligos
  expect_true(screened$one_pot_ready)
})

test_that("a partially primed panel stays structural", {
  assays <- data.frame(
    label = c("a", "b"),
    locus = c("a", "b"),
    scheme = "kasp",
    tm = c(60, 60),
    amplicon = c(100, 120)
  )
  assays$primers <- list(c(AS_ref = "AAAAAA", COM = "CCCCCC"), NULL)
  res <- optimize_panel(assays)
  expect_identical(res$screen, "structural")
  expect_equal(res$n_primers, 2L) # the one usable set's two oligos

  expect_false(res$one_pot_ready)
})

test_that("the node cap reports an unproven result instead of overclaiming", {
  res <- optimize_panel(optimize_fixture(), max_nodes = 1L)
  expect_false(res$proven)
})

test_that("Omsk assays cover every locus that has an assay", {
  fixture <- utils::read.delim(
    test_path("fixtures", "omsk", "assays.tsv"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  loci <- readLines(test_path("fixtures", "omsk", "loci.txt"))
  assays <- data.frame(
    label = fixture$locus,
    locus = fixture$locus,
    scheme = fixture$scheme,
    tm = fixture$tm,
    amplicon = fixture$amplicon
  )
  assays$primers <- lapply(seq_len(nrow(fixture)), function(i) {
    c(AS_ref = fixture$as_ref[i], AS_alt = fixture$as_alt[i], COM = fixture$com[i])
  })
  res <- optimize_panel(assays, loci = loci)

  expect_equal(res$coverage, c(covered = nrow(fixture), total = length(loci)))
  expect_equal(nrow(res$selected), nrow(fixture))
  expect_equal(res$cost, nrow(fixture) + res$n_pots)
  expect_length(res$uncovered, length(loci) - nrow(fixture))
  expect_true(res$proven)
  expect_gte(res$n_pots, ceiling(nrow(fixture) / 4))
  expect_lte(res$n_pots, nrow(fixture))

  for (p in unique(res$selected$pot)) {
    rows <- res$selected[res$selected$pot == p, , drop = FALSE]
    expect_true(one_pot_compatible(as.data.frame(rows)))
    if (nrow(rows) > 1L) {
      primers <- assays$primers[match(rows$label, assays$label)]
      for (j in seq_along(primers)) {
        names(primers[[j]]) <- paste0(rows$label[[j]], ":", names(primers[[j]]))
      }
      cc <- primer_set_compatibility(unlist(primers))
      expect_true(all(cc$pass[cc$kind == "cross"]))
    }
  }
})

test_that("a split plan pays per reaction, so 19 pots cost more than 6", {
  fixture <- utils::read.delim(
    test_path("fixtures", "panel", "panel-22-assays.tsv"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  structural <- fixture[, c("label", "locus", "scheme", "tm", "amplicon")]
  assay <- structural
  assay$primers <- lapply(seq_len(nrow(fixture)), function(i) {
    setNames(
      as.character(unlist(fixture[i, c("outer_forward", "outer_reverse", "AS_ref", "AS_alt")])),
      c("outer_forward", "outer_reverse", "AS_ref", "AS_alt")
    )
  })

  one_pot <- optimize_panel(structural)
  split <- optimize_panel(assay)

  # the same 22 assays, split by the cross-dimer screen: more reactions, more money
  expect_identical(one_pot$screen, "structural")
  expect_identical(split$screen, "cross_dimer")
  expect_gt(split$n_pots, one_pot$n_pots)
  expect_gt(split$cost, one_pot$cost)

  # n_reactions is the plan's reaction count, and cost is charged per reaction
  expect_equal(one_pot$n_reactions, length(unique(one_pot$selected$pot)))
  expect_equal(split$n_reactions, length(unique(split$selected$pot)))
  expect_equal(split$cost_components[["assays"]], one_pot$cost_components[["assays"]])
  expect_equal(split$cost_components[["reactions"]], split$n_reactions * 1)
  expect_equal(split$cost, sum(split$cost_components[c("assays", "reactions")]))
})
