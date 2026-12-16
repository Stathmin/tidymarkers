# =============================================================================
#  marker_screen_policy.R  --  plan layer and pooled screen public interfaces
# =============================================================================
#  A plan can defer per-design genome specificity and let one pooled screen
#  answer every designed marker/primer at once.  These two exported entries are
#  the public grammar seam the handoff acceptance layer and other callers use.
# =============================================================================

#' Defer genome specificity to one pooled screen
#'
#' A plan layer that tells [marker_solve()] to skip the per-design genome
#' specificity pass so the caller can run one shared pooled screen with
#' [marker_screen_system()].  Use it with [marker_plan()] and the usual layers:
#' `marker_plan(genome) + marker_screen_policy() + marker_targets(...) +
#' marker_context(...) + marker_tech(...)`.
#' @param defer logical scalar; `TRUE` (default) defers specificity to the
#'   pooled screen, `FALSE` leaves each design's own screen in place.
#' @return a plan layer (add it with `+`).
#' @examples
#' genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 40)))
#' plan <- marker_plan(genome) +
#'   marker_screen_policy() +
#'   marker_targets(data.frame(chrom = "Chr1", pos = 80L, ref = "A", alt = "G")) +
#'   marker_tech(schemes = "kasp")
#' plan$defer_specificity
#' @family plan
#' @export
marker_screen_policy <- function(defer = TRUE) {
  if (!is.logical(defer) || length(defer) != 1L || is.na(defer)) {
    abort_msg("`defer` must be TRUE or FALSE.")
  }
  marker_layer(
    function(plan) {
      plan$defer_specificity <- defer
      plan$defer_seed_screen <- defer
      plan
    },
    label = "screen policy",
    constructor = "marker_screen_policy",
    records = function(plan) {
      list(screens = list(
        defer_specificity = plan$defer_specificity,
        defer_seed_screen = plan$defer_seed_screen
      ))
    }
  )
}

#' One pooled genome screen for a set of designed markers
#'
#' Runs the shared pooled whole-primer screen over designed markers (products,
#' off-target sites, deferred specificity counts) and returns the surviving
#' markers with the honest counters and the engine that answered.  When the
#' genome carries a BLAST+ database (`blast_db=`) and no bowtie index, the
#' screen is one pooled BLAST+ query parsed with readr; an in-memory
#' `DNAStringSet` uses the shared Biostrings pass.
#'
#' @param designs named list of designed marker objects (a `NULL` entry is a
#'   chemistry or locus that designed nothing).
#' @param genome a `marker_genome` or `DNAStringSet`; a `marker_genome` with
#'   `blast_db=` and no `bowtie_index` is the BLAST+ path.
#' @param BPPARAM optional `BiocParallel` backend.
#' @return a list: `markers` (named surviving markers, rejected entries are
#'   `NULL`), `rejected` (named per-marker `cause`/`gate`/`status`/`answer`),
#'   `counters` (`genome_screens`, `blast_calls`, `unique_primers`,
#'   `duplicates`, `dropped`, `dropped_primers`, `saturated`) and `engine`
#'   (`"BLAST+"`, `"Biostrings"` or `"Rbowtie"` — the layer never chooses
#'   bowtie for the handoff path).
#' @examples
#' f <- "GAAGGTGACCAAGTTCATGCT"
#' r <- "AGCATGAACTTGGTCACCTTC"
#' genome <- Biostrings::DNAStringSet(c(
#'   chr1 = paste0(
#'     f, strrep("A", 80L),
#'     as.character(Biostrings::reverseComplement(Biostrings::DNAString(r)))
#'   )
#' ))
#' m <- structure(list(
#'   scheme = "primer", primers = list(forward = f, reverse = r),
#'   snp = tibble::tibble(chrom = "chr1", pos = 50L, ref = "A", alt = "G"),
#'   amplicon = tibble::tibble(start = 1L, end = 100L, product = 100L)
#' ), class = c("marker_fake", "marker"))
#' out <- marker_screen_system(list(a = m), genome)
#' out$engine
#' out$counters$unique_primers
#' @family specificity
#' @export
marker_screen_system <- function(designs, genome, BPPARAM = NULL) {
  if (!is.list(designs)) {
    abort_msg("`designs` must be a named list of designed markers.")
  }
  out <- screen_system(designs, genome, BPPARAM = BPPARAM)
  out$engine <- screen_engine(genome)$engine
  out
}
