# =============================================================================
#  marker_mix.R  --  reaction recipe
# =============================================================================
# =============================================================================
#  8. Reaction recipe (output / ordering)
# =============================================================================

#' Tidy KASP primer-mix + reaction recipe
#'
#' Standard KBioscience/LGC KASP chemistry: the two allele-specific primers are
#' used at half the concentration of the common primer, AS1:AS2:COM = 2:2:5 (the
#' usual working mix is 12/12/30 uM).  This returns the recipe as tidy data:
#'
#' * `stage = "primer mix"` - how to build the working primer mix from the
#'   orderable 100 uM oligo stocks;
#' * `stage = "reaction"` - the per-reaction setup (2x master mix, assay mix,
#'   DNA, water), scaled to `n_reactions` with a small `overfill` for pipetting.
#'
#' It is pure arithmetic, so it carries no chemistry assumptions beyond the
#' published LGC recipe; change `working_uM` for other chemistries.
#'
#' @param n_reactions number of wells to prepare for.
#' @param mix_uL total volume of working primer mix to prepare.
#' @param stock_uM oligo stock concentration as ordered (IDT default 100 uM).
#' @param working_uM named working concentrations `AS1`, `AS2` and `COM`; the
#'   default is the LGC recipe (12/12/30 uM).
#' @param reaction_uL final reaction volume per well.
#' @param master_mix_conc fold-concentrate of the supplied master mix.
#' @param dna_uL template DNA volume per reaction.
#' @param overfill fraction of extra volume to compensate pipetting loss.
#' @return tibble `stage`, `component`, `stock_uM`, `final_uM`, `per_rxn_uL`,
#'   `total_uL`.
#' @examples
#' kasp_mix_recipe(n_reactions = 96)
#' @family output
#' @export
kasp_mix_recipe <- function(n_reactions = 96L, mix_uL = 100,
                            stock_uM = 100,
                            working_uM = c(AS1 = 12, AS2 = 12, COM = 30),
                            reaction_uL = 10, master_mix_conc = 2,
                            dna_uL = 1, overfill = 0.10) {
  # a recipe is a pipetting plan: an unjudged amount prints negative volumes,
  # an `NA` total or a "-2x" master mix that the caller never named (ADR 0094)
  n_reactions <- check_scan_radius(n_reactions, "n_reactions", min = 1L)
  mix_uL <- check_amount(mix_uL, "mix_uL")
  stock_uM <- check_amount(stock_uM, "stock_uM")
  if (!is.numeric(working_uM) || !all(c("AS1", "AS2", "COM") %in% names(working_uM))) {
    abort_msg("`working_uM` must be a named numeric vector with `AS1`, `AS2` and `COM`.")
  }
  as1_uM <- check_amount(working_uM[["AS1"]], "working_uM")
  as2_uM <- check_amount(working_uM[["AS2"]], "working_uM")
  com_uM <- check_amount(working_uM[["COM"]], "working_uM")
  reaction_uL <- check_amount(reaction_uL, "reaction_uL")
  master_mix_conc <- check_amount(master_mix_conc, "master_mix_conc")
  dna_uL <- check_amount(dna_uL, "dna_uL", allow_zero = TRUE)
  overfill <- check_proportion(overfill, "overfill")

  ratios <- c(AS1_FAM = as1_uM, AS2_HEX = as2_uM, COM = com_uM)
  stock_share <- ratios / stock_uM # fraction of the mix
  water_share <- 1 - sum(stock_share)
  if (water_share < 0) {
    abort_msg(
      "Requested working mix ({as1_uM}/{as2_uM}/{com_uM} uM) exceeds the {stock_uM} uM stock.",
      i = "Raise `stock_uM` or lower the targets."
    )
  }

  primer_mix <- tibble::tibble(
    component = c(names(ratios), "nuclease-free water"),
    stock_uM = c(rep(stock_uM, length(ratios)), NA_real_),
    final_uM = c(unname(ratios), NA_real_),
    per_rxn_uL = NA_real_,
    total_uL = c(unname(stock_share) * mix_uL, water_share * mix_uL),
    stage = "primer mix"
  )

  assay_per_rxn <- round(0.014 * reaction_uL, 3)
  master_per_rxn <- reaction_uL / master_mix_conc
  water_per_rxn <- reaction_uL - master_per_rxn - assay_per_rxn - dna_uL
  if (water_per_rxn < 0) {
    abort_msg(
      "Reaction volumes exceed {reaction_uL} uL; check `dna_uL`/`reaction_uL`."
    )
  }
  total_rxn <- ceiling(n_reactions * (1 + overfill))

  reaction <- tibble::tibble(
    component = c(
      glue::glue("{master_mix_conc}x KASP master mix"), "primer mix",
      "template DNA", "nuclease-free water"
    ),
    stock_uM = NA_real_,
    final_uM = NA_real_,
    per_rxn_uL = c(master_per_rxn, assay_per_rxn, dna_uL, water_per_rxn),
    total_uL = c(master_per_rxn, assay_per_rxn, dna_uL, water_per_rxn) * total_rxn,
    stage = "reaction"
  )

  dplyr::bind_rows(primer_mix, reaction)
}
