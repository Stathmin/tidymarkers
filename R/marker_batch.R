# =============================================================================
#  marker_batch.R  --  many loci x many traits in one call
# =============================================================================
#  `design_markers()` already walks a table of loci, but it returns a summary:
#  no assay objects, no timing, and `suppressWarnings()` + `tryCatch(NULL)` collapse
#  the warnings and the error message, so a doomed locus cannot say why.  This
#  runner returns the design itself per locus, with status, timing and message.

#' Run a per-locus design (or any single-locus call) over many loci, in parallel
#'
#' `design_markers()` is the summary of a design table; this is the batch that
#' keeps the result.  For a data frame of loci x traits it runs one design per
#' locus - the ladder from [rescue_strategy()], or one scheme, or an
#' arbitrary function of the locus row - and returns one row per locus with the
#' status (`"ok"` / `"fail"`), the message, the elapsed time and the object
#' itself.  A locus that errors is captured (`status = "fail"`, the error message
#' in `message`); it never aborts the batch.
#'
#' The results are identical to looping the same call by hand, and the loop is
#' literally the serial path: `BPPARAM = NULL` runs in this session.  Passing a
#' `MulticoreParam(k)` or `SnowParam(k)` runs the loci on `k` workers; the
#' inner call is forced to one core so the machine is not oversubscribed.
#'
#' The per-locus work runs with `cores = 1`: an outer pool that also forked inside
#' each worker would oversubscribe the machine (`k^2` processes), the same rule
#' the plan grammar ([marker_solve()]) follows.
#'
#' @param genome a `marker_genome` or `DNAStringSet`.
#' @param loci data frame/tibble of loci; needs `chrom`, `pos`, `ref`, `alt` when
#'   `design` is a scheme or `NULL`.
#' @param design a scheme id (e.g. `"kasp"`), `NULL` for the rescue ladder
#'   (the rescue ladder), or a function of one locus row returning the object
#'   to keep.
#' @param BPPARAM optional `BiocParallel` backend; `NULL` (the default) runs
#'   serially in this session.
#' @param ... passed to the per-locus call (e.g. `flank`).
#' @param keep `"result"` (the default) keeps the designed object and the
#'   diagnostics per locus; `"summary"` returns the thin
#'   `chrom`/`pos`/`ref`/`alt`/`scheme`/`ok` table that
#'   [design_markers()] returns.  Both are the same run, so the summary cannot
#'   drift from the batch.
#' @return with `keep = "result"`, a tibble, one row per input locus: the
#'   `loci` columns, `status`, `scheme`, `message`, `elapsed` (s) and `result`
#'   (list-column of the returned object, `NULL` when the locus failed).  With
#'   `keep = "summary"`, `chrom`, `pos`, `ref`, `alt`, `scheme` and `ok`.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' batch <- design_marker_batch(genome, loci)
#' batch[, c("chrom", "pos", "status", "scheme")]
#' @seealso [design_markers()], [marker_solve()]
#' @family design
#' @export
design_marker_batch <- function(genome, loci, design = NULL, BPPARAM = NULL,
                                ..., keep = c("result", "summary")) {
  keep <- match.arg(keep)
  if (!is.null(design) && !is.function(design)) {
    # one registered chemistry, judged before the loop: a per-locus tryCatch
    # reports a typo (or a vector, or a number) as "not designable for this
    # scheme", and the summary table drops the message (ADR 0188)
    marker_scheme(design)
  }
  if (is.null(design) || is.character(design)) {
    need_cols(loci, c("chrom", "pos", "ref", "alt"), arg = "loci")
  }
  dots <- rlang::list2(...)
  one <- function(i) {
    row <- loci[i, , drop = FALSE]
    t0 <- proc.time()[[3]]
    warned <- character(0)
    # The outcome is *returned*, never assigned into an enclosing list: under
    # `pkgload::load_all()` an assignment made inside a `tryCatch` handler does
    # not reach the enclosing frame, so a box-based version silently lost the
    # error.  Warnings are collected here and turned into the row message.
    outcome <- withCallingHandlers(
      tryCatch(
        {
          res <- marker_batch_design_one(genome, row, design, dots)
          scheme <- if (is.character(design) && length(design) == 1L) {
            design
          } else if (is.null(design)) {
            res$scheme
          } else {
            NA_character_
          }
          # the ladder treats a doomed locus as a valid (negative) answer; a named
          # scheme is only ok when it actually produced a designable marker
          ok <- if (is.null(design) || is.function(design)) {
            TRUE
          } else {
            is_target_designable(res)
          }
          list(
            status = if (ok) "ok" else "fail", scheme = as.character(scheme),
            message = if (ok) NA_character_ else "not designable for this scheme",
            result = res
          )
        },
        error = function(e) {
          list(
            status = "fail",
            scheme = if (is.character(design) && length(design) == 1L) design else NA_character_,
            message = conditionMessage(e), result = NULL
          )
        }
      ),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (length(warned)) {
      seen <- if (is.na(outcome$message)) character(0) else outcome$message
      outcome$message <- paste(c(seen, unique(warned)), collapse = "; ")
    }
    tibble::tibble(
      status = outcome$status, scheme = outcome$scheme, message = outcome$message,
      elapsed = proc.time()[[3]] - t0, result = list(outcome$result)
    )
  }

  # `serial_backend()` says `MulticoreParam` is serial (the workers do not get a
  # BiocParallel pool); that is right for the *inner* call and wrong here, where
  # the backend is the outer pool.  Only a backend with > 1 worker parallelises.
  if (is.null(BPPARAM) || marker_ncores(BPPARAM) == 1L) {
    rows <- purrr::map(seq_len(nrow(loci)), one)
  } else {
    # one parent build, then every worker only opens an existing shard
    index_prebuild(genome)
    rows <- bp_lapply(seq_len(nrow(loci)), function(i) {
      worker_biostrings()
      one(i)
    }, BPPARAM)
  }
  # `cbind()` loses the tibble class (tibble has no `cbind.tbl_df`) and cannot
  # hold a list-column at all, so the design columns are assigned in place
  out <- tibble::as_tibble(loci)
  out$status <- purrr::map_chr(rows, "status")
  out$scheme <- purrr::map_chr(rows, "scheme")
  out$message <- purrr::map_chr(rows, "message")
  out$elapsed <- vapply(rows, function(r) r$elapsed, numeric(1))
  out$result <- lapply(rows, function(r) r$result[[1L]])
  if (identical(keep, "summary")) {
    # `design_markers()` is this table minus the objects and the diagnostics
    # a bad row is reported as NA, never truncated to a plausible neighbour
    pos <- ifelse(bad_position(out$pos), NA_integer_, as.integer(out$pos))
    return(tibble::tibble(
      chrom = as.character(out$chrom),
      pos = pos,
      ref = as.character(out$ref),
      alt = as.character(out$alt),
      scheme = out$scheme,
      ok = vapply(out$result, is_target_designable, logical(1))
    ))
  }
  out
}

#' One locus through the batch runner's dispatch, with the per-locus cores forced
#' @param genome,loc,design,dots see `design_marker_batch()`.
#' @return the designed object (or the `design` function's return value).
#' @keywords internal
#' @noRd
marker_batch_design_one <- function(genome, loc, design, dots) {
  if (is.function(design)) {
    return(rlang::exec(design, loc))
  }
  # the built-in designers get the same canonical row `design_markers()` builds
  # (`alt2`/`strand` filled in); a caller's own `design` function above still gets
  # its row untouched, because its input shape is the caller's contract
  snp <- locus_row(loc)
  dots$cores <- 1L
  if (is.null(design)) {
    return(rlang::exec(design_auto_marker_engine, genome, snp, !!!dots))
  }
  rlang::exec(marker_design_at, genome, snp, design, !!!dots)
}

#' Continue a design as a solved object
#'
#' A solved plan is already the typed object; a panel carries its own solved
#' plan.  The entry exists so a script can hand either to the pipeline without
#' branching.
#'
#' @param x a `marker_solved` (returned unchanged) or a `marker_panel` (its
#'   `solved`).
#' @return a `marker_solved`.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' \dontrun{
#' solved <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "kasp"),
#'   progress = FALSE
#' )
#' identical(as_marker_solved(solved), solved)
#' }
#' @family design
#' @export
as_marker_solved <- function(x) {
  UseMethod("as_marker_solved")
}

#' @export
as_marker_solved.marker_solved <- function(x) x

#' @export
as_marker_solved.marker_panel <- function(x) {
  out <- x$solved
  attr(out, "panel") <- x$artefact$manifest$plan$panel
  out
}
#' @export
as_marker_solved.default <- function(x) {
  abort_msg("`x` must be a marker_solved or a marker_panel.")
}
