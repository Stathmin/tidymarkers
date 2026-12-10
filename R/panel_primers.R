# =============================================================================
#  panel_primers.R  --  design the primers a candidate panel needs to screen
# =============================================================================
#  `panel_from_gwas()` deliberately stops at candidate loci: it does not touch a
#  genome.  A one-pot claim needs the cross-dimer screen, and that needs primers,
#  so this is the bridge from a candidate panel to `optimize_panel()` input.
#
#  A locus is designed only when the genome has its chromosome and the requested
#  flank lies inside it.  Every locus is reported in `design` as `designed`,
#  `failed` (no primer set cleared the arms gates) or `no_sequence` (chromosome
#  or flank unavailable), so a missing genome cannot read as a clean panel.
# =============================================================================

#' Design primers for a candidate panel
#'
#' Designs one [design_arms_marker()] tetra-primer set per candidate locus and
#' returns the `assays` data frame [optimize_panel()] needs, including the
#' `primers` list-column that turns on its cross-dimer screen.
#'
#' @param panel A `marker_panel_candidates` (from [panel_from_gwas()]) or a data
#'   frame with `locus`, `chrom`, `pos`, `ref` and `alt`.
#' @param genome A `marker_genome` (or `DNAStringSet`) covering every `chrom`.
#' @param flank Flanking bases on each side handed to [design_arms_marker()].
#' @param on_failure What to do when the first locus cannot be designed
#'   (`failed` or `no_sequence`): `"stop"` (default) aborts with the locus,
#'   reason and counts so far; `"collect"` records it and continues, which is
#'   only appropriate when the caller wants the full table.
#' @param max_seconds_per_locus Screen budget for one locus, in seconds
#'   (`Inf` disables it).  The arms grid charges the projected cost of all its
#'   genome screens up front, so a locus whose walk cannot finish inside the
#'   budget is recorded as `timeout` instead of being paid in full.
#' @param ... Further arguments passed to [design_arms_marker()].
#' @return An S3 `marker_panel_assays` list:
#' * `assays` - one row per designed locus: `label`, `locus`, `chrom`, `pos`,
#'   `ref`, `alt`, `scheme`, `tm`, `amplicon`, `cost` and the `primers`
#'   list-column;
#' * `design` - one row per input locus: `locus`, `status` (`designed`,
#'   `failed`, `timeout`, `no_sequence`), `reason` and `elapsed` seconds;
#' * `counts` - named counts of `designed`, `failed`, `timeout` and
#'   `no_sequence`;
#' * `genome` - the genome `build` and `path` when known.
#' @details A locus whose chromosome or flank is absent is `no_sequence`, not a
#'   failed design: the difference says whether another genome could help.  A
#'   panel `build` that disagrees with `genome$build` is an error.  The default
#'   `on_failure = "stop"` makes a systematic design failure fail fast instead of
#'   dissolving into a long `design` table; pass `"collect"` explicitly to keep
#'   going.  Each locus prints `locus i/n status=... reason=... s=...` so a slow
#'   run leaves a progress trail.
#' @examples
#' genome <- read_genome_fasta(
#'   system.file("extdata", "example_region.fa", package = "tidymarkers")
#' )
#' panel <- data.frame(
#'   locus = "missing", chrom = "Chr9", pos = 100L, ref = "A", alt = "G"
#' )
#' panel_design_primers(panel, genome, flank = 300L, on_failure = "collect")$counts
#' @family plan
#' @export
panel_design_primers <- function(panel, genome, flank = 300L,
                                 on_failure = c("stop", "collect"),
                                 max_seconds_per_locus = 21600, ...) {
  on_failure <- match.arg(on_failure)
  budget_ok <- is.numeric(max_seconds_per_locus) &&
    length(max_seconds_per_locus) == 1L &&
    !is.na(max_seconds_per_locus) &&
    max_seconds_per_locus > 0
  if (!budget_ok) {
    abort_msg("`max_seconds_per_locus` must be one positive number or `Inf`.")
  }
  if (inherits(panel, "marker_panel_candidates")) {
    panel <- panel$candidates
  }
  if (!is.data.frame(panel)) {
    abort_msg("`panel` must be a data frame or a `marker_panel_candidates`.")
  }
  need_cols(
    panel, c("locus", "chrom", "pos", "ref", "alt"),
    arg = "panel",
    i = gettext("A candidate locus needs {.field locus}, {.field chrom}, {.field pos}, {.field ref} and {.field alt}.")
  )
  if (!is_whole_number(flank) || flank < 0L) {
    abort_msg("`flank` must be one non-negative whole number, not {.val {flank}}.")
  }
  flank <- as.integer(flank)
  if (!inherits(genome, "marker_genome") && !inherits(genome, "DNAStringSet")) {
    abort_msg("`genome` must be a `marker_genome` or a `DNAStringSet`.")
  }
  check_build <- "build" %in% names(panel) && inherits(genome, "marker_genome")
  if (check_build && !is.null(genome$build)) {
    bad <- unique(panel$build[!is.na(panel$build) & panel$build != genome$build])
    if (length(bad)) {
      abort_msg(
        "`panel` build {.val {bad}} is not the genome build {.val {genome$build}}.",
        i = "Design the panel against the genome it was called on."
      )
    }
  }

  n <- nrow(panel)
  assays <- vector("list", n)
  status <- rep(NA_character_, n)
  reason <- rep(NA_character_, n)
  elapsed_s <- rep(NA_real_, n)

  for (i in seq_len(n)) {
    t0 <- proc.time()[["elapsed"]]
    row <- panel[i, , drop = FALSE]
    locus <- as.character(row$locus)
    chrom <- as.character(row$chrom)
    pos <- check_coord(row$pos, "pos")
    len <- tryCatch(genome_length(genome, chrom), error = function(e) NULL)
    if (is.null(len)) {
      status[[i]] <- "no_sequence"
      reason[[i]] <- paste0("unknown sequence ", chrom)
    } else if (pos - flank < 1L || pos + flank > len) {
      status[[i]] <- "no_sequence"
      reason[[i]] <- paste0("flank ", flank, " outside ", chrom, " (", len, " bp)")
    } else {
      snp <- data.frame(
        chrom = chrom, pos = pos,
        ref = as.character(row$ref), alt = as.character(row$alt)
      )
      design_msgs <- character()
      marker <- tryCatch(
        withCallingHandlers(
          design_arms_marker(
            genome, snp,
            flank = flank, max_seconds = max_seconds_per_locus, ...
          ),
          message = function(m) {
            design_msgs <<- c(design_msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
          }
        ),
        error = function(e) e
      )
      if (inherits(marker, "marker_locus_timeout")) {
        status[[i]] <- "timeout"
        reason[[i]] <- conditionMessage(marker)
      } else if (is.null(marker) || inherits(marker, "error")) {
        status[[i]] <- "failed"
        reason[[i]] <- if (inherits(marker, "error")) {
          conditionMessage(marker)
        } else if (length(design_msgs)) {
          paste(unique(trimws(design_msgs)), collapse = "; ")
        } else {
          "no primer set cleared the arms gates"
        }
      } else {
        designed_row <- tryCatch(
          {
            primers <- marker_primers(marker)
            tibble::tibble(
              label = locus, locus = locus, chrom = chrom, pos = pos,
              ref = as.character(row$ref), alt = as.character(row$alt),
              scheme = "arms",
              tm = mean(primer_tm(primers, conditions = scheme_conditions("arms"))),
              amplicon = as.numeric(marker$outer$product),
              cost = unname(KASP_TECH_COSTS[["arms"]]),
              primers = list(primers)
            )
          },
          error = function(e) e
        )
        if (inherits(designed_row, "error")) {
          status[[i]] <- "failed"
          reason[[i]] <- conditionMessage(designed_row)
        } else {
          assays[[i]] <- designed_row
          status[[i]] <- "designed"
        }
      }
    }
    elapsed <- round(proc.time()[["elapsed"]] - t0, 1)
    elapsed_s[[i]] <- elapsed
    cat(sprintf(
      "locus %d/%d %s status=%s reason=%s s=%.1f\n",
      i, n, locus, status[[i]],
      if (is.na(reason[[i]])) "-" else reason[[i]], elapsed
    ))
    if (!identical(status[[i]], "designed") && identical(on_failure, "stop")) {
      counts <- c(
        designed = sum(status[seq_len(i)] == "designed"),
        failed = sum(status[seq_len(i)] == "failed"),
        timeout = sum(status[seq_len(i)] == "timeout"),
        no_sequence = sum(status[seq_len(i)] == "no_sequence")
      )
      abort_msg(sprintf(
        paste0(
          "`panel_design_primers()` stopped at locus %d/%d (%s): %s - %s. ",
          "Counts so far: designed=%d, failed=%d, timeout=%d, no_sequence=%d. ",
          "Use `on_failure = \"collect\"` to continue."
        ),
        i, n, locus, status[[i]], sub("[.]+$", "", reason[[i]]),
        counts[["designed"]], counts[["failed"]], counts[["timeout"]],
        counts[["no_sequence"]]
      ))
    }
  }

  designed <- status == "designed"
  structure(
    list(
      assays = if (any(designed)) purrr::list_rbind(assays[designed]) else empty_panel_assays(),
      design = tibble::tibble(
        locus = as.character(panel$locus), status = status,
        reason = reason, elapsed = elapsed_s
      ),
      counts = c(
        designed = sum(designed),
        failed = sum(status == "failed"),
        timeout = sum(status == "timeout"),
        no_sequence = sum(status == "no_sequence")
      ),
      genome = list(
        build = if (inherits(genome, "marker_genome")) genome$build else NA_character_,
        path = if (inherits(genome, "marker_genome")) genome$path else NA_character_
      )
    ),
    class = c("marker_panel_assays", "list")
  )
}

empty_panel_assays <- function() {
  tibble::tibble(
    label = character(), locus = character(), chrom = character(), pos = integer(),
    ref = character(), alt = character(), scheme = character(), tm = numeric(),
    amplicon = numeric(), cost = numeric(), primers = list()
  )
}

#' @export
#' @method print marker_panel_assays
print.marker_panel_assays <- function(x, ...) {
  cat(glue::glue(
    "<marker_panel_assays> {x$counts[['designed']]} designed, ",
    "{x$counts[['failed']]} failed, {x$counts[['timeout']]} timeout, ",
    "{x$counts[['no_sequence']]} no sequence\n"
  ))
  timed_out <- x$design$locus[x$design$status == "timeout"]
  if (length(timed_out)) {
    cat("timed out:", paste(timed_out, collapse = ", "), "\n")
  }
  invisible(x)
}
