# The chain of inputs (wave 2026-12-12 #2 B): every layer records what entered
# the plan, the designed object carries the snapshot, and a terminal either
# represents each entry or refuses to render (ADR 0225, ADR 0229).

chain_fixture <- function() {
  fx <- snp_fixture()
  outcomes <- tibble::tibble(scheme = "snp", result = "works")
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
      marker_traps(tibble::tibble(sequence = fx$W)) +
      marker_tech(schemes = "snp", priors = marker_priors(outcomes))
  )
}

test_that("a plan records every input it received in $chain", {
  f <- chain_fixture()
  expect_s3_class(f$plan, "marker_plan")
  expect_true(all(
    c("region", "linked", "haplotypes", "depth", "traps", "avoid", "priors") %in%
      names(f$plan$chain)
  ))
  expect_equal(f$plan$chain$region$chrom, "Chr1")
  expect_equal(f$plan$chain$traps$copies, 1L)
})

test_that("marker_decision_text names every chain entry of a plan", {
  f <- chain_fixture()
  text <- marker_decision_text(f$plan)
  keys <- names(f$plan$chain)
  expect_true(length(keys) >= 7L)
  for (key in keys) {
    expect_true(any(grepl(key, text, fixed = TRUE)), info = key)
  }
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
