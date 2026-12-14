# =============================================================================
#  A: the off-target classes and tolerant products are criteria rows
# =============================================================================

crit_assay <- function() {
  p <- kasp_primers()
  list(
    assay = tibble::tibble(
      amplicon = 90L, as_ref = p[["AS_ref"]], as_alt = p[["AS_alt"]], com = p[["COM"]],
      com_tm = 60, as_gc = 0.5, com_gc = 0.5, n_var = 0L, as_n_3p = 0L,
      as_n_var = 0L, as_dropout = 0, as_foot_dropout = 0, com_dropout = 0
    ),
    snp = tibble::tibble(chrom = "Chr1", pos = 300L, ref = "A", alt = "G"),
    thermo = tibble::tibble(
      name = names(p), tm = c(57, 57, 60), gc = c(0.5, 0.5, 0.5),
      hairpin_dg = c(-1, -1, -1)
    ),
    complementarity = tibble::tibble(
      a = rep(names(p), each = 3), b = rep(names(p), times = 3),
      dg = c(-2, -3, -4, -3, -2, -4, -4, -4, -3)
    ),
    amplicons = tibble::tibble(
      primer = c("AS_ref", "AS_alt"),
      n_products = c(1L, 0L), width = c(90L, NA_integer_)
    ),
    ideogram = list(hits = tibble::tibble(
      primer = c("AS_ref", "AS_alt", "COM")
    )),
    efficiency = tibble::tibble(discrimination = 0.9),
    off_target_classes = list(
      AS_ref = list(exact = 0L, body = 0L, seed = 0L),
      AS_alt = list(exact = 0L, body = 0L, seed = 0L),
      COM = list(exact = 0L, body = 0L, seed = 0L)
    ),
    products = list(
      AS_ref = tibble::tibble(
        chrom = "Chr1", start = 100L, end = 190L, width = 91L,
        n_mismatch = 0L, product_class = "exact"
      )
    )
  )
}

test_that("a body off-target site flips the body criterion", {
  ch <- marker_design_checks(crit_assay())
  i <- ch$criterion == "off-target body sites (n)"
  expect_equal(nrow(ch[i, ]), 1L)
  expect_equal(as.character(ch$status[i]), "pass")

  a <- crit_assay()
  a$off_target_classes$AS_ref$body <- 3L
  ch2 <- marker_design_checks(a)
  expect_equal(as.character(ch2$status[ch2$criterion == "off-target body sites (n)"]), "fail")
  expect_equal(ch2$observed[ch2$criterion == "off-target body sites (n)"], 3)
})

test_that("a seed-mismatch site flips the seed criterion", {
  ch <- marker_design_checks(crit_assay())
  i <- ch$criterion == "off-target seed-mismatch sites (n)"
  expect_equal(nrow(ch[i, ]), 1L)
  expect_equal(as.character(ch$status[i]), "pass")

  a <- crit_assay()
  a$off_target_classes$COM$seed <- 1L
  ch2 <- marker_design_checks(a)
  expect_equal(
    as.character(ch2$status[ch2$criterion == "off-target seed-mismatch sites (n)"]),
    "fail"
  )
})

test_that("a tolerant product flips the tolerant-product criterion", {
  ch <- marker_design_checks(crit_assay())
  i <- ch$criterion == "tolerant in-silico PCR products (n)"
  expect_equal(nrow(ch[i, ]), 1L)
  expect_equal(as.character(ch$status[i]), "pass")

  a <- crit_assay()
  a$products$AS_ref$product_class <- "tolerant"
  a$products$AS_ref$n_mismatch <- 1L
  ch2 <- marker_design_checks(a)
  expect_equal(
    as.character(ch2$status[ch2$criterion == "tolerant in-silico PCR products (n)"]),
    "fail"
  )
})

test_that("the new criteria carry the T11 severities", {
  crit <- marker_criteria()
  sev <- function(id) crit$severity[crit$id == id]
  expect_equal(sev("offtarget_body"), "warning")
  expect_equal(sev("offtarget_seed"), "warning")
  expect_equal(sev("tolerant_product"), "blocking")
})
