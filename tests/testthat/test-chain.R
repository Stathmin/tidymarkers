# The chain of inputs (wave 2026-12-12 #2 B): every layer records what entered
# the plan, the designed object carries the snapshot, and a terminal either
# represents each entry or refuses to render (ADR 0225, ADR 0229).

chain_entries <- c(
  "region", "linked", "haplotypes", "depth", "avoid", "traps", "priors"
)

chain_fixture <- function() {
  fx <- snp_fixture()
  outcomes <- tibble::tibble(scheme = "kasp", result = "works")
  avoid_alt <- setdiff(c("A", "C", "G", "T"), fx$ref)[[1L]]
  list(
    fx = fx,
    plan = marker_plan(
      fx$genome,
      region = tibble::tibble(chrom = "Chr1", start = 1L, end = 600L)
    ) +
      marker_crate_policy(allow_linked_targets = TRUE) +
      marker_context(
        haplotypes = tibble::tibble(
          haplotype = "h1", freq = 0.5, chrom = "Chr1", pos = 300L,
          ref = fx$ref, alt = fx$alt
        ),
        depth = tibble::tibble(
          chrom = "Chr1", pos = 300L, depth = 10L, alt_depth = 4L,
          genotype = "0/1"
        ),
        avoid = tibble::tibble(chrom = "Chr1", pos = 300L, ref = fx$ref, alt = avoid_alt)
      ) +
      # an unrelated template: the trap screen must stay quiet on a real design,
      # so the fixture can be solved and exported below
      marker_traps(tibble::tibble(sequence = bseq(600L, 99L))) +
      marker_tech(priors = marker_priors(outcomes))
  )
}

test_that("a plan records one layer record per input in $layers", {
  f <- chain_fixture()
  expect_s3_class(f$plan, "marker_plan")
  layers <- f$plan$layers
  expect_type(layers, "list")
  expect_length(layers, 7L)
  expect_identical(names(layers), chain_entries)
  expect_true(all(vapply(
    layers, function(record) all(c("layer", "entry", "received") %in% names(record)),
    logical(1)
  )))
  expect_identical(
    unname(vapply(layers, function(record) record$layer, character(1))),
    c(
      "marker_plan", "marker_crate_policy", "marker_context", "marker_context",
      "marker_context", "marker_traps", "marker_tech"
    )
  )
  expect_identical(
    unname(vapply(layers, function(record) record$entry, character(1))),
    chain_entries
  )
  expect_equal(layers$region$received$chrom, "Chr1")
  expect_true(layers$linked$received$allow)
  expect_equal(layers$haplotypes$received$haplotypes, 1L)
  expect_equal(layers$depth$received$min_depth, 3L)
  expect_equal(layers$avoid$received$n, 1L)
  expect_equal(layers$traps$received$copies, 1L)
  expect_match(layers$traps$received$engine, "homolog", fixed = TRUE)
  expect_equal(layers$priors$received$n, 1L)
})

test_that("plan_layer_names names the inputs without their records", {
  f <- chain_fixture()
  expect_identical(tidymarkers:::plan_layer_names(f$plan), chain_entries)
  # a consumer that only wants names never touches the list-of-records shape
  expect_type(tidymarkers:::plan_layer_names(marker_plan(f$fx$genome)), "character")
})

test_that("marker_decision_text names every chain entry of a plan", {
  f <- chain_fixture()
  text <- marker_decision_text(f$plan)
  keys <- tidymarkers:::plan_layer_names(f$plan)
  expect_true(length(keys) >= 7L)
  for (key in keys) {
    expect_true(any(grepl(key, text, fixed = TRUE)), info = key)
  }
})

test_that("an artefact and its RO-Crate carry the layer records", {
  skip_if_no_oligoarrayaux()
  f <- chain_fixture()
  solved <- suppressWarnings(marker_solve(f$plan, progress = FALSE))
  art <- marker_artefact(solved, dir = tempfile("artefact"))
  expect_type(art$manifest$plan$layers, "list")
  expect_length(art$manifest$plan$layers, 7L)
  expect_identical(
    unname(vapply(art$manifest$plan$layers, function(r) r$entry, character(1))),
    chain_entries
  )

  crate <- marker_export_rocrate(art, dir = tempfile("crate"))
  meta <- jsonlite::fromJSON(
    file.path(crate, "ro-crate-metadata.json"),
    simplifyVector = FALSE
  )
  howto <- Filter(function(entry) identical(entry[["@id"]], "#howto"), meta[["@graph"]])[[1L]]
  steps <- vapply(howto[["step"]], function(step) as.character(step[["name"]]), character(1))
  expect_identical(steps, chain_entries)
})

test_that("a terminal refuses a chain entry it cannot represent", {
  expect_error(
    tidymarkers:::chain_require("print.marker_system", list(mystery = list(n = 1L))),
    class = "marker_unrepresented_input"
  )
  err <- tryCatch(
    tidymarkers:::chain_require("print.marker_system", list(mystery = list(n = 1L))),
    error = function(e) e
  )
  expect_match(conditionMessage(err), "mystery", fixed = TRUE)
})

test_that("the terminal registry passes when current and fails when stale", {
  constants <- tidymarkers:::TERMINAL_IGNORES
  entries <- list()
  for (terminal in names(constants)) {
    for (entry in constants[[terminal]]) {
      entries[[length(entries) + 1L]] <- list(
        terminal = terminal, entry = entry,
        reason = "not drawn by this terminal"
      )
    }
  }
  expect_true(length(entries) > 0L)
  expect_identical(tidymarkers:::terminals_judge(entries), character())

  stale <- c(entries, list(list(
    terminal = "plot.marker_system", entry = "targets", reason = "stale"
  )))
  expect_true(any(grepl("stale", tidymarkers:::terminals_judge(stale))))

  unknown <- c(entries, list(list(
    terminal = "plot.marker_system", entry = "not_an_entry", reason = "typo"
  )))
  expect_true(any(grepl("not_an_entry", tidymarkers:::terminals_judge(unknown))))
})
