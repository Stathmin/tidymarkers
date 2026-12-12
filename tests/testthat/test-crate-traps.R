# ADR 0226: traps are target-scoped, and the linkage fallback screens the
# linked target's own traps before it accepts it.

trap_swap <- function(seq, pos) {
  b <- substr(seq, pos, pos)
  substr(seq, pos, pos) <- setdiff(c("A", "C", "G", "T"), b)[[1L]]
  seq
}

trap_fixture <- function() {
  fx <- snp_fixture(600L, 2L)
  fx$homologs <- Biostrings::DNAStringSet(c(
    Chr1 = fx$W,
    Chr2 = trap_swap(fx$W, 300L),
    Chr3 = trap_swap(fx$W, 100L),
    Chr4 = trap_swap(fx$W, 500L)
  ))
  fa <- withr::local_tempfile(fileext = ".fa")
  Biostrings::writeXStringSet(fx$homologs, fa)
  indexed <- marker_genome(fa, build = "TEST1")
  fx$traps <- competitive_homologs(
    data.frame(chrom = "Chr1", start = 1L, end = 600L),
    indexed,
    method = "kmer"
  )
  fx
}

trap_assay <- function(fx) {
  m <- suppressWarnings(marker_design_at(fx$genome, fx$snp, "snp"))
  skip_if(!is_target_designable(m), "the fixture did not design")
  m
}

trap_plan <- function(fx, sets, policy = "reject") {
  plan <- marker_plan(fx$genome) + marker_trap_policy(policy)
  plan$traps <- sets
  plan$trap_max_mismatch <- 1L
  plan
}

test_that("traps are resolved by target id before the plan-scoped star", {
  skip_if_no_oligoarrayaux()
  fx <- trap_fixture()
  clean <- fx$traps[0, , drop = FALSE]
  assay <- trap_assay(fx)

  plan <- trap_plan(fx, list(lead = clean, linked = fx$traps))
  lead <- marker_apply_traps(assay, plan, target_id = "lead")
  linked <- marker_apply_traps(assay, plan, target_id = "linked")
  # a declared set with zero copies screened nothing: it is `empty`, not a
  # target-scoped clean screen, and the verdict says so
  expect_identical(lead$trap_scope, "empty")
  expect_identical(lead$trap_n, 0L)
  expect_identical(lead$verdict, "unknown")
  expect_null(lead$trap_hits)
  expect_identical(linked$trap_scope, "target")
  expect_identical(linked$trap_n, nrow(fx$traps))
  expect_identical(linked$verdict, "fail")
  expect_match(linked$trap_note, "trap_scope = target", fixed = TRUE)

  # reverse: the lead is dirty and the linked target has the empty set
  plan <- trap_plan(fx, list(lead = fx$traps, linked = clean))
  lead <- marker_apply_traps(assay, plan, target_id = "lead")
  linked <- marker_apply_traps(assay, plan, target_id = "linked")
  expect_identical(lead$verdict, "fail")
  expect_null(linked$trap_hits)
  expect_identical(linked$trap_scope, "empty")
  expect_identical(linked$trap_n, 0L)
  expect_identical(linked$verdict, "unknown")

  # no target set, no "*": the target is visibly unchecked, not clean
  plan <- trap_plan(fx, list(lead = clean))
  other <- marker_apply_traps(assay, plan, target_id = "other")
  expect_identical(other$trap_scope, "unchecked")
  expect_identical(other$trap_n, 0L)
  expect_null(other$trap_hits)
})

test_that("a plan-scoped set is reported as trap_scope plan", {
  skip_if_no_oligoarrayaux()
  fx <- trap_fixture()
  loci <- tibble::tibble(
    label = c("lead", "linked"),
    chrom = fx$snp$chrom,
    pos = fx$snp$pos,
    ref = fx$snp$ref,
    alt = fx$snp$alt
  )
  plan <- marker_plan(fx$genome) +
    marker_targets(loci) +
    marker_tech(schemes = "kasp") +
    marker_traps(fx$traps)
  solved <- marker_solve(plan, progress = FALSE)
  expect_identical(nrow(solved$report), 2L)
  expect_true(all(solved$report$trap_scope == "plan"))
  expect_false(any(solved$report$ok))
})

test_that("marker_traps normalises target-scoped tables and lists", {
  fx <- trap_fixture()
  one <- fx$traps[1L, , drop = FALSE]
  two <- fx$traps[2L, , drop = FALSE]
  tbl <- dplyr::bind_rows(
    dplyr::mutate(one, target_id = "lead"),
    dplyr::mutate(two, target_id = "linked")
  )
  plan <- marker_plan(fx$genome) + marker_traps(tbl)
  expect_identical(names(plan$traps), c("lead", "linked"))

  named <- list(lead = one, linked = two)
  plan <- marker_plan(fx$genome) + marker_traps(named)
  expect_identical(names(plan$traps), c("lead", "linked"))

  expect_error(
    marker_traps(list(lead = one, lead = two)),
    "repeats target"
  )
  expect_error(
    marker_plan(fx$genome) + marker_traps(named) + marker_traps(list(lead = two)),
    "different sets"
  )
  expect_error(marker_traps(data.frame(target_id = NA_character_, sequence = "ACGT")), "cannot be empty")
})

test_that("a linked candidate blocked by its own trap is not accepted", {
  selection <- tibble::tibble(
    locus = "L1",
    target_id = c("lead", "linked"),
    chrom = "Chr1", pos = c(100L, 200L),
    ref = "G", alt = c("A", "T"),
    is_lead = c(TRUE, FALSE),
    rank = 1:2,
    status = c("selected", "not_selected"),
    maf = c(0.3, 0.3), ld_r2 = c(1, 0.9),
    population = "P", ld_source = c("lead", "table"),
    maf_source = "table"
  )
  selected <- selection[1L, ]
  lead_bad <- list(targets = tibble::tibble(
    target = "L1", target_id = "lead", trap_scope = "target", ok = FALSE,
    cause = list("no surviving primer pair"), assay = list(NULL)
  ))
  linked_dirty <- list(targets = tibble::tibble(
    target = "L1", target_id = "linked", trap_scope = "target", ok = FALSE,
    cause = list("homolog trap: COM hits homolog H1 (0 mismatches); trap_scope = target"),
    assay = list(NULL)
  ))
  design_panel <- function(sel) {
    if (identical(sel$target_id[[1L]], "lead")) lead_bad else linked_dirty
  }
  retry <- crate_retry_linked(
    lead_bad, selected, selection,
    offsets = NULL, reasons = character(), design_panel = design_panel
  )
  expect_identical(retry$selected$pos, 200L)
  expect_match(retry$reasons[["L1"]], "^linkage_trap_blocked:", perl = TRUE)
})

test_that("a clean linked target is accepted when the lead is trap-blocked", {
  selection <- tibble::tibble(
    locus = "L1",
    target_id = c("lead", "linked"),
    chrom = "Chr1", pos = c(100L, 200L),
    ref = "G", alt = c("A", "T"),
    is_lead = c(TRUE, FALSE),
    rank = 1:2,
    status = c("selected", "not_selected"),
    maf = c(0.3, 0.3), ld_r2 = c(1, 0.9),
    population = "P", ld_source = c("lead", "table"),
    maf_source = "table"
  )
  selected <- selection[1L, ]
  lead_dirty <- list(targets = tibble::tibble(
    target = "L1", target_id = "lead", trap_scope = "target", ok = FALSE,
    cause = list("homolog trap: COM hits homolog H1 (0 mismatches); trap_scope = target"),
    assay = list(NULL)
  ))
  linked_clean <- list(targets = tibble::tibble(
    target = "L1", target_id = "linked", trap_scope = "target", ok = TRUE,
    cause = list(""), assay = list(list(
      evaluation = data.frame(criterion = "x", status = "pass"),
      trap_scope = "target"
    ))
  ))
  design_panel <- function(sel) {
    if (identical(sel$target_id[[1L]], "lead")) lead_dirty else linked_clean
  }
  retry <- crate_retry_linked(
    lead_dirty, selected, selection,
    offsets = NULL, reasons = character(), design_panel = design_panel
  )
  expect_identical(retry$selected$pos, 200L)
  expect_identical(retry$selection$status, c("not_selected", "selected"))
  expect_match(retry$reasons[["L1"]], "homolog trap")
  expect_identical(retry$selection$trap_scope[retry$selection$status == "selected"], "target")
})

test_that("the same trap set gives the same verdicts for 51 and 60 targets", {
  skip_if_no_oligoarrayaux()
  fx <- trap_fixture()
  assay <- trap_assay(fx)
  plan <- trap_plan(fx, list("*" = fx$traps))
  ids <- function(n) paste0("target-", seq_len(n))
  verdicts <- function(ids) {
    vapply(ids, function(id) {
      m <- marker_apply_traps(assay, plan, target_id = id)
      if (is.null(m$verdict)) "pass" else m$verdict
    }, character(1))
  }
  v51 <- verdicts(ids(51L))
  v60 <- verdicts(ids(60L))
  expect_identical(unname(v51), rep("fail", 51L))
  expect_identical(unname(v60), rep("fail", 60L))
  expect_identical(v60[seq_len(51L)], v51)
})
