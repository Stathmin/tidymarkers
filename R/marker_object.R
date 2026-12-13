# =============================================================================
#  marker_object.R  --  assay predicates, print method, batch design
# =============================================================================
#' Is `x` a KASP assay object?
#'
#' @param x object to test.
#' @return a single logical.
#' @family utilities
is_marker_assay <- function(x) inherits(x, "marker_assay")

#' Do all acceptance checks pass?
#'
#' @param assay assembled assay.
#' @param limits thresholds (see [marker_design_checks()]).
#' @return a single logical, `TRUE` when every check passes.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' assay <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "hrm"),
#'   progress = FALSE
#' )$report$marker[[1]]
#' # FALSE here: the off-target checks are `unknown` without a BLAST index
#' passes_all(assay)
#' @family checks
#' @export
passes_all <- function(assay, limits = KASP_LIMITS) {
  all(marker_design_checks(assay, limits)$pass)
}

#' AS-alt oligo sequence as ordered (the degenerate consensus of a multi-allelic
#' site), falling back to the concrete member for assays built before
#' `as_alt_degen` existed.
#' @param assay assembled assay.
#' @return a single sequence string.
#' @keywords internal
#' @noRd
as_alt_sequence <- function(assay) {
  aa <- assay$assay
  if ("as_alt_degen" %in% names(aa)) aa$as_alt_degen[1] else aa$as_alt[1]
}

#' Print a KASP assay
#'
#' Compact one-screen summary: target, the three oligos, amplicon size,
#' discrimination and the verdict (see `evaluation_verdict()`), so the first thing
#' a user reads already answers "did this design work?".
#'
#' @param x a [assemble_kasp_assay()] result.
#' @param ... unused.
#' @return `x`, invisibly.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' \dontrun{
#' assay <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci) + marker_tech(schemes = "asq"),
#'   progress = FALSE
#' )$report$marker[[1]]
#' print(assay)
#' }
#' @family utilities
#' @noRd
marker_print_assay <- function(x, ...) {
  a <- x$assay[1L, ]
  cat(
    "<marker_assay>",
    glue::glue("{x$snp$chrom}:{x$snp$pos} {x$snp$ref}>{x$snp$alt} (strand {x$strand})"), "\n"
  )
  cat("  AS-ref ", a$as_ref, "\n")
  cat("  AS-alt ", as_alt_sequence(x), "\n")
  cat("  COM    ", a$com, "\n")
  cat(" ", glue::glue("amplicon {a$amplicon} bp | discrimination {round(x$efficiency$discrimination[1L], 3)}"), "\n")
  cat(" ", glue::glue("verdict {evaluation_verdict(x)}"), "\n")
  invisible(x)
}

#' Print a doomed target
#' @param x a `marker_doomed` object (see [assemble_kasp_assay()]).
#' @param ... unused.
#' @return `x`, invisibly.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' # no candidate KASP pair survives this AT-rich window, so the target comes
#' # back doomed rather than as an error: the design is returned, not thrown away
#' \dontrun{
#' print(assemble_kasp_assay(genome, loci))
#' }
#' @family utilities
#' @noRd
marker_print_doomed <- function(x, ...) {
  cat(
    "<marker_doomed>",
    glue::glue("{x$snp$chrom}:{x$snp$pos} {x$snp$ref}>{x$snp$alt} (stage {x$stage})"), "\n"
  )
  cat(" ", x$reason, "\n")
  invisible(x)
}


# =============================================================================
#  7b. Batch design over many loci
# =============================================================================

#' Classify a variant by its REF/ALT strings
#' @param ref,alt allele strings (recycled).
#' @return a character vector: `"SNP"`, `"MNP"`, `"insertion"` or `"deletion"`.
#' @examples
#' variant_type("A", "G") # SNP
#' variant_type("ACGT", "TCGA") # MNP
#' variant_type("A", "ACGT") # insertion
#' @family design
#' @export
variant_type <- function(ref, alt) {
  dplyr::if_else(
    nchar(ref) == nchar(alt),
    dplyr::if_else(nchar(ref) == 1L, "SNP", "MNP"),
    dplyr::if_else(nchar(alt) > nchar(ref), "insertion", "deletion")
  )
}
