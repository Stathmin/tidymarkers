# =============================================================================
#  marker_tubes.R  --  which designed markers can share one tube
# =============================================================================
#  Two perfectly good markers can be useless together: their primers cross-dimerise
#  or hairpin against each other.  `marker_primers()` is the one accessor that
#  pulls the physical oligos out of any designed marker, and `marker_tubes()` runs
#  the joint compatibility screen ([primer_set_compatibility()]) over every pair of
#  solved markers - the multiplex layer on top of the per-target design.
# =============================================================================

#' Claim a named character vector as a primer set
#'
#' The tube layer takes a `primer_set` -- a named character vector of oligos --
#' not the candidate table a design step returns.  An object that already is one
#' passes through, so the accessor and its consumers agree on the type.
#' @param x a named character vector of oligos.
#' @return `x` with class `"primer_set"`.
#' @examples
#' as_primer_set(c(forward = "ACGT", reverse = "TGCA"))
#' @family plan
#' @export
as_primer_set <- function(x) {
  if (inherits(x, "primer_set")) {
    return(x)
  }
  if (!is.character(x)) {
    abort_msg("`x` must be a named character vector of oligos (a primer_set).")
  }
  structure(x, class = c("primer_set", "character"))
}

#' The oligos a designed marker would put in a tube
#'
#' One accessor over every chemistry's object, so the tube layer never has to know
#' each object's shape.  The default handles the shared flanking-pair shape
#' (`forward`/`reverse`); the methods cover the ones that differ (the KASP triple,
#' probes, the LAMP set, ...).  Returns a named character vector (empty when the
#' marker exposes no oligos).
#' @param marker a designed marker (a `marker_*` object).
#' @param ... unused.
#' @return a named character vector of oligos (may be empty).
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' \dontrun{
#' assay <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "asq"),
#'   progress = FALSE
#' )$report$marker[[1]]
#' marker_primers(assay)
#' }
#' @family plan
#' @export
marker_primers <- function(marker, ...) UseMethod("marker_primers")

#' @export
marker_primers.default <- function(marker, ...) {
  p <- marker$primers
  out <- if (is.list(p) && all(c("forward", "reverse") %in% names(p))) {
    c(forward = p$forward, reverse = p$reverse)
  } else {
    character(0)
  }
  as_primer_set(out)
}

#' @export
marker_primers.marker_assay <- function(marker, ...) {
  out <- if (identical(marker$scheme, "primer")) {
    a <- marker$assay
    plus <- identical(as.character(a$strand[[1L]] %||% "+"), "+")
    # the marker-agnostic primer core is a reference-matching two-primer pair
    if (plus) {
      c(forward = a$as_ref[1L], reverse = a$com[1L])
    } else {
      c(forward = a$com[1L], reverse = a$as_ref[1L])
    }
  } else {
    a <- marker$assay
    c(AS_ref = a$as_ref[1L], AS_alt = a$as_alt[1L], COM = a$com[1L])
  }
  as_primer_set(out)
}

#' The oligos of every assay in a multi-assay marker, named by assay
#'
#' One assay's oligos come from `marker_primers()`; each name is suffixed with
#' the assay's index so the tube layer can tell them apart.  The shared shape of
#' a no-haplotype `marker_lax` and a `marker_duplex`.
#' @keywords internal
#' @noRd
primers_by_assay <- function(assays) {
  purrr::imap(assays, function(a, i) {
    p <- marker_primers(a)
    if (!length(p)) {
      return(character(0))
    }
    nm <- names(p)
    if (is.null(nm)) nm <- rep("primer", length(p))
    stats::setNames(p, paste0(nm, "_", i))
  }) |>
    unlist(use.names = TRUE)
}

#' @export
marker_primers.marker_lax <- function(marker, ...) {
  out <- if (!is.null(marker$pool)) {
    marker$pool
  } else if (!is.null(marker$base)) {
    marker_primers(marker$base)
  } else {
    # the no-haplotype form: one plain KASP assay per (single) ALT
    primers_by_assay(marker$assays)
  }
  as_primer_set(out)
}

#' @export
marker_primers.marker_duplex <- function(marker, ...) {
  out <- {
    primers_by_assay(marker$assays)
  }
  as_primer_set(out)
}

#' The flanking pair and the hydrolysis probes of a probe-based marker
#'
#' The shared shape of a `marker_taqman` and a `marker_dpcr`: the pair plus one
#' named entry per probe allele.
#' @keywords internal
#' @noRd
probe_primers <- function(marker) {
  out <- c(forward = marker$primers$forward, reverse = marker$primers$reverse)
  pr <- marker$probes
  if (!is.null(pr) && all(c("probe", "allele") %in% names(pr))) {
    out <- c(out, stats::setNames(pr$probe, paste0("probe_", pr$allele)))
  }
  out
}

#' @export
marker_primers.marker_taqman <- function(marker, ...) as_primer_set(probe_primers(marker))

#' @export
marker_primers.marker_dpcr <- function(marker, ...) as_primer_set(probe_primers(marker))

#' @export
marker_primers.marker_castpcr <- function(marker, ...) {
  out <- {
    c(
      AS = marker$primers$as_primer, forward = marker$primers$forward,
      reverse = marker$primers$reverse, probe = marker$probe$sequence
    )
  }
  as_primer_set(out)
}

#' @export
marker_primers.marker_rpa <- function(marker, ...) {
  out <- {
    out <- c(forward = marker$primers$forward, reverse = marker$primers$reverse)
    if (!is.null(marker$probe)) out[["probe"]] <- marker$probe$sequence
    out
  }
  as_primer_set(out)
}

#' @export
marker_primers.marker_snapshot <- function(marker, ...) {
  out <- {
    amp <- marker$amplification
    ext <- marker$extension
    c(
      forward = if (!is.null(amp)) amp$forward else NULL,
      reverse = if (!is.null(amp)) amp$reverse else NULL,
      extension = if (!is.null(ext)) ext$primer else NULL
    )
  }
  as_primer_set(out)
}

#' @export
marker_primers.marker_lamp <- function(marker, ...) as_primer_set(unlist(marker$primers))

#' @export
marker_primers.marker_arms <- function(marker, ...) {
  out <- {
    c(
      outer_forward = marker$outer$forward, outer_reverse = marker$outer$reverse,
      AS_ref = marker$inner$ref$primer, AS_alt = marker$inner$alt$primer
    )
  }
  as_primer_set(out)
}

#' @export
marker_primers.marker_crispr <- function(marker, ...) {
  out <- {
    amp <- marker$amplicon
    out <- c(guide = marker$guide)
    if (!is.null(amp) && all(c("forward", "reverse") %in% names(amp))) {
      out <- c(forward = amp$forward, reverse = amp$reverse, out)
    }
    out
  }
  as_primer_set(out)
}

#' @export
marker_primers.marker_sanger <- function(marker, ...) {
  out <- {
    out <- c(PCR_F = marker$primers$forward, PCR_R = marker$primers$reverse)
    sp <- marker$seq_primers
    if (!is.null(sp)) {
      if (!identical(sp$forward, marker$primers$forward)) {
        out <- c(out, read_F = sp$forward)
      }
      if (!identical(sp$reverse, marker$primers$reverse)) {
        out <- c(out, read_R = sp$reverse)
      }
    }
    out
  }
  as_primer_set(out)
}

#' Which solved markers can share one tube without interfering
#'
#' The multiplex layer: for every pair of *solved* markers it pools their oligos
#' and runs the joint compatibility screen ([primer_set_compatibility()] over all
#' of them at once), so a pair whose primers cross-dimerise or hairpin is flagged
#' before it reaches the bench.  Markers exposing no oligos are skipped.
#' @param solved a `marker_solved` (see [marker_solve()]).
#' @param min_cross_run,max_selfcomp the base-pair rules (see
#'   [primer_set_compatibility()]).
#' @return a tibble, one row per marker pair: `a`, `b`, `n_pairs` (inter-marker
#'   oligo pairs checked), `worst_run` (the longest inter-primer complementary
#'   stretch) and `pass`.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' # the bundled region holds one target, so list it twice: the shared oligos
#' # are screened for cross-dimerisation, and identical sets fail
#' targets <- dplyr::bind_rows(loci, loci)
#' targets$id <- c("t1", "t2")
#' plan <- marker_plan(genome) +
#'   marker_targets(data = targets) +
#'   marker_tech(schemes = "hrm")
#' marker_tubes(marker_solve(plan))
#' @family plan
#' @export
marker_tubes <- function(solved, min_cross_run = 6L, max_selfcomp = 5L) {
  if (!inherits(solved, "marker_solved")) {
    abort_msg("`solved` must be a marker_solved (see marker_solve()).")
  }
  r <- solved$report
  keep <- which(r$ok)
  empty <- tibble::tibble(
    a = character(), b = character(), n_pairs = integer(), worst_run = integer(), pass = logical()
  )
  if (length(keep) < 2L) {
    return(empty)
  }
  labels <- r$label[keep]
  pools <- purrr::map(r$marker[keep], marker_primers)
  combos <- utils::combn(length(keep), 2L)
  out <- purrr::map(seq_len(ncol(combos)), function(j) {
    i1 <- combos[1L, j]
    i2 <- combos[2L, j]
    p1 <- pools[[i1]]
    p2 <- pools[[i2]]
    if (!length(p1) || !length(p2)) {
      return(NULL)
    }
    pooled <- c(
      stats::setNames(p1, paste0(labels[i1], ":", names(p1))),
      stats::setNames(p2, paste0(labels[i2], ":", names(p2)))
    )
    # the tube verdict is the *inter-marker* compatibility; each primer's own
    # self-complementarity is a single-primer property already screened at design
    # time, so it does not belong in a pairwise "can these share a tube" answer
    cc <- primer_set_compatibility(pooled, min_cross_run = min_cross_run, max_selfcomp = max_selfcomp)
    cross <- cc[cc$kind == "cross", , drop = FALSE]
    tibble::tibble(
      a = labels[i1], b = labels[i2], n_pairs = nrow(cross),
      worst_run = if (nrow(cross)) max(cross$run) else 0L, pass = all(cross$pass)
    )
  }) |>
    purrr::list_rbind()
  if (nrow(out)) out else empty
}
