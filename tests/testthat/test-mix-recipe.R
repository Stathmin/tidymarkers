# KASP reaction recipe: the AS:AS:COM = 2:2:5 ratio and volume bookkeeping.

test_that("the primer mix keeps the AS:AS:COM = 2:2:5 ratio", {
  r <- kasp_mix_recipe(mix_uL = 100)
  pm <- dplyr::filter(r, .data$stage == "primer mix")
  fam <- pm$final_uM[pm$component == "AS1_FAM"]
  hex <- pm$final_uM[pm$component == "AS2_HEX"]
  com <- pm$final_uM[pm$component == "COM"]
  expect_equal(fam, hex)
  expect_equal(com / fam, 2.5) # five parts over two
  # stock volumes are in the same 2:2:5 proportion
  mix <- dplyr::filter(pm, .data$component != "nuclease-free water")
  expect_equal(mix$total_uL, c(12, 12, 30)) # uL for a 100 uL mix
  expect_equal(sum(pm$total_uL), 100) # stocks + water fill the mix
})

test_that("the two allele-specific primers keep their own working concentration", {
  r <- kasp_mix_recipe(working_uM = c(AS1 = 8, AS2 = 10, COM = 30))
  pm <- dplyr::filter(r, .data$stage == "primer mix")
  expect_equal(pm$final_uM[pm$component == "AS1_FAM"], 8)
  expect_equal(pm$final_uM[pm$component == "AS2_HEX"], 10)
  expect_equal(pm$total_uL[pm$component != "nuclease-free water"], c(8, 10, 30))
})

test_that("the reaction volumes add up to the requested total", {
  r <- kasp_mix_recipe(n_reactions = 96, reaction_uL = 10)
  rx <- dplyr::filter(r, .data$stage == "reaction")
  expect_equal(sum(rx$per_rxn_uL), 10)
  total_rxn <- ceiling(96 * 1.1)
  expect_equal(rx$total_uL, rx$per_rxn_uL * total_rxn)
})

test_that("kasp_mix_recipe() judges every amount before the arithmetic", {
  amounts <- list(NA_real_, 0, -1, Inf, "10", c(5, 10))
  for (arg in c(
    "mix_uL", "stock_uM", "reaction_uL", "master_mix_conc"
  )) {
    for (bad in amounts) {
      args <- list(bad)
      names(args) <- arg
      expect_error(
        do.call(kasp_mix_recipe, args),
        arg,
        info = paste(arg, deparse(bad))
      )
    }
  }
  for (bad in list(
    NA_real_, "12", c(12, 12, 30), c(AS1 = 12, COM = 30),
    c(AS1 = NA, AS2 = 12, COM = 30)
  )) {
    expect_error(
      kasp_mix_recipe(working_uM = bad),
      "working_uM",
      info = paste("working_uM", deparse(bad))
    )
  }
  for (bad in list(NA_real_, -1, Inf, "1", c(1, 2))) {
    expect_error(
      kasp_mix_recipe(dna_uL = bad),
      "dna_uL",
      info = paste("dna_uL", deparse(bad))
    )
  }
  for (bad in list(NA_real_, -1, 2, "10%", c(0.1, 0.2))) {
    expect_error(
      kasp_mix_recipe(overfill = bad),
      "overfill",
      info = paste("overfill", deparse(bad))
    )
  }
  for (bad in list(0L, 96.5, -1L, NA_integer_, Inf, c(96L, 384L), "96")) {
    expect_error(
      kasp_mix_recipe(n_reactions = bad),
      "n_reactions",
      info = paste("n_reactions", deparse(bad))
    )
  }
})

test_that("the legal boundaries stay legal and the totals stay non-negative", {
  # one well, no overfill, no template: every printed volume is a real amount
  r <- kasp_mix_recipe(n_reactions = 1L, overfill = 0, dna_uL = 0)
  expect_true(all(r$total_uL >= 0))
  expect_equal(sum(dplyr::filter(r, .data$stage == "primer mix")$total_uL), 100)
})

test_that("a too-concentrated working mix is rejected", {
  withr::local_envvar(LANGUAGE = "en")
  expect_error(
    kasp_mix_recipe(stock_uM = 40, working_uM = c(AS1 = 12, AS2 = 12, COM = 30)),
    "stock"
  )
})

test_that("a mix and a reaction that need no water are accepted", {
  # shares that sum to the stock leave no water: water_share is exactly 0, and
  # 0 is a valid amount - only a negative one is impossible
  mix <- kasp_mix_recipe(stock_uM = 64, working_uM = c(AS1 = 8, AS2 = 8, COM = 48))
  pm <- dplyr::filter(mix, .data$stage == "primer mix")
  expect_equal(pm$total_uL[pm$component == "nuclease-free water"], 0)
  expect_equal(sum(pm$total_uL), 100)
  # the same boundary per reaction: water_per_rxn == 0 is not an abort
  dna_uL <- 10 - 10 / 2 - round(0.014 * 10, 3)
  r <- kasp_mix_recipe(reaction_uL = 10, master_mix_conc = 2, dna_uL = dna_uL)
  rx <- dplyr::filter(r, .data$stage == "reaction")
  expect_equal(rx$per_rxn_uL[rx$component == "nuclease-free water"], 0)
})
