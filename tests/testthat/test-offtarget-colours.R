# =============================================================================
#  T20: off-target / product class colour scale (mapping, not pixels)
# =============================================================================

test_that("the severity scale runs clean -> warn -> product with named colours", {
  sc <- severity_scale()
  expect_true(all(c("class", "label", "colour") %in% names(sc)))
  expect_true(all(c(
    "clean", "site_body", "site_seed", "site_exact",
    "tolerant_product", "product_offtarget"
  ) %in% sc$class))
  expect_true(any(grepl("clean", sc$label)))
  expect_true(any(grepl("warn", sc$label)))
  expect_true(any(grepl("product", sc$label)))
  caption <- tidymarkers:::severity_scale_caption()
  expect_match(caption, "clean")
  expect_match(caption, "warn")
  expect_match(caption, "product")
  expect_identical(tidymarkers:::offtarget_class_colour("exact"), "#c7e021")
  expect_identical(tidymarkers:::offtarget_class_colour("body"), "#a6d96a")
  expect_identical(tidymarkers:::offtarget_class_colour("seed"), "#a6d96a")
  expect_identical(tidymarkers:::product_class_colour("tolerant"), "#f2b134")
  expect_identical(tidymarkers:::product_class_colour("other"), "#d7301f")
})

test_that("a marker's worst class picks its colour", {
  clean <- list(
    off_target_classes = list(AS_ref = list(exact = 0L, body = 0L, seed = 0L)),
    products = list(p = tibble::tibble(product_class = "exact"))
  )
  expect_identical(tidymarkers:::marker_severity_class(clean), "clean")
  expect_identical(
    tidymarkers:::marker_severity_colour(clean),
    tidymarkers:::severity_colour("clean")
  )
  exact_site <- list(
    off_target_classes = list(AS_ref = list(exact = 1L, body = 0L, seed = 0L)),
    products = list(p = tibble::tibble(product_class = "exact"))
  )
  expect_identical(tidymarkers:::marker_severity_class(exact_site), "site_exact")
  expect_identical(
    tidymarkers:::marker_severity_colour(exact_site),
    tidymarkers:::severity_colour("site_exact")
  )
  tolerant <- list(
    off_target_classes = list(AS_ref = list(exact = 1L, body = 0L, seed = 0L)),
    products = list(p = tibble::tibble(product_class = "tolerant"))
  )
  expect_identical(
    tidymarkers:::marker_severity_class(tolerant), "tolerant_product"
  )
  expect_identical(
    tidymarkers:::marker_severity_colour(tolerant),
    tidymarkers:::severity_colour("tolerant_product")
  )
  off_product <- list(
    off_target_classes = list(AS_ref = list(exact = 1L, body = 0L, seed = 0L)),
    products = list(p = tibble::tibble(product_class = "other"))
  )
  expect_identical(
    tidymarkers:::marker_severity_class(off_product), "product_offtarget"
  )
  expect_identical(
    tidymarkers:::marker_severity_colour(off_product),
    tidymarkers:::severity_colour("product_offtarget")
  )
})

test_that("check badges colour the new criteria by class", {
  chk <- tibble::tibble(
    criterion = c(
      "off-target exact primer hits (n)", "off-target body sites (n)",
      "off-target seed-mismatch sites (n)", "tolerant in-silico PCR products (n)",
      "amplicon length (bp)"
    ),
    status = marker_check_status(c("fail", "fail", "pass", "fail", "pass"))
  )
  got <- tidymarkers:::check_badge_colours(chk)
  expect_identical(got$badge_colour[[1]], tidymarkers:::severity_colour("site_exact"))
  expect_identical(got$badge_colour[[2]], tidymarkers:::severity_colour("site_body"))
  expect_identical(got$badge_colour[[3]], tidymarkers:::severity_colour("site_seed"))
  expect_identical(got$badge_colour[[4]], tidymarkers:::severity_colour("tolerant_product"))
  expect_identical(got$badge_colour[[5]], "#1b7837")
})
