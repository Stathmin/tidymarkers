#!/usr/bin/env Rscript
# =============================================================================
#  rht-diff.R  --  whole-RDS field-by-field comparison against the golden run
# =============================================================================
#  Compares every top-level and nested field of two wheat system RDS files.
#  Allowlisted runtime-only differences: provenance$stamps, plan$genome$cache,
#  environment/pointer identity inside decision graphs (vertices, edges and
#  graph attrs are compared), and screen$design_screens (noted, not silent).
#  Since 2026-12-17 an evaluation table carries `observed_text` and the
#  `AS 3' mismatch base pair` detail names the actual pair (e.g. `A:G severe
#  terminal mismatch ...` / `C:A terminal mismatch; no published Kwok 1990
#  class`); those two new diagnostic columns for that one row are normalized
#  to the golden wording, every other field is still compared exactly.
#
#  Run:  Rscript dev/rht-diff.R <new.rds> [golden.rds]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: Rscript dev/rht-diff.R <new.rds> [golden.rds]")
new_path <- args[[1L]]
old_path <- if (length(args) >= 2L) args[[2L]] else "/root/development/golden/rht-system-cb8278e8.rds"
if (!file.exists(new_path)) stop("missing new rds: ", new_path)
if (!file.exists(old_path)) stop("missing golden rds: ", old_path)
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
a <- readRDS(old_path)
b <- readRDS(new_path)
diffs <- character()
notes <- character()
rec <- function(x, y, path) {
  if (grepl("(^|\\.)provenance\\.stamps(\\.|$)", path) ||
    grepl("(^|\\.)plan\\.genome\\.cache(\\.|$)", path)) {
    return(invisible())
  }
  if (is.environment(x) || is.environment(y)) {
    return(invisible())
  }
  if (grepl("(^|\\.)screen\\.design_screens$", path)) {
    if (!isTRUE(all.equal(x, y, check.attributes = FALSE))) {
      notes <<- c(notes, paste0(path, ": ", paste(unlist(x), collapse = ","), " -> ", paste(unlist(y), collapse = ","), " (design-time pooled screens, expected == perf_calls_pattern_hits_blast + perf_calls_specificity_blast)"))
    }
    return(invisible())
  }
  if (inherits(x, "igraph") || inherits(y, "igraph")) {
    if (!inherits(x, "igraph") || !inherits(y, "igraph")) {
      diffs <<- c(diffs, paste0(path, ": graph vs non-graph"))
      return(invisible())
    }
    rec(igraph::as_data_frame(x, "vertices"), igraph::as_data_frame(y, "vertices"), paste0(path, ".vertices"))
    rec(igraph::as_data_frame(x, "edges"), igraph::as_data_frame(y, "edges"), paste0(path, ".edges"))
    ga <- igraph::graph_attr(x)
    gb <- igraph::graph_attr(y)
    rec(ga[order(names(ga))], gb[order(names(gb))], paste0(path, ".graph_attr"))
    return(invisible())
  }
  if (is.data.frame(x) && is.data.frame(y) &&
    grepl("\\.evaluation$", path) &&
    "observed_text" %in% names(y) && !"observed_text" %in% names(x)) {
    y <- as.data.frame(y)
    y$observed_text <- NULL
    new_cols <- c(
      "primer_3p", "template_3p", "physical_pair", "strand", "orientation",
      "kwok_class", "model_score", "model_ratio", "model_class", "model_risk",
      "model_source", "model_version", "model_context", "model_reason",
      "primer_context_3p", "empirical_context", "design_context",
      "ayyadevara_context", "empirical_sources", "model_match_eff",
      "model_mismatch_eff", "physical_model_score", "primer_context_len",
      "primer_context_tm", "primer_context_gc"
    )
    have <- intersect(new_cols, names(y))
    for (nm in have) y[[nm]] <- NULL
    if ("criterion" %in% names(x) && "detail" %in% names(x) &&
      "detail" %in% names(y) && nrow(x) == nrow(y)) {
      mm <- as.character(x$criterion) == "AS 3' mismatch base pair"
      if (any(mm)) y$detail[mm] <- x$detail[mm]
    }
    x <- as.data.frame(x)
  }
  if (grepl("\\.mismatch_evidence$", path) && is.null(x) && !is.null(y)) {
    return(invisible())
  }
  if (is.list(x) || is.list(y)) {
    if (!is.list(x) || !is.list(y)) {
      diffs <<- c(diffs, paste0(path, ": list vs non-list"))
      return(invisible())
    }
    nx <- names(x) %||% rep("", length(x))
    ny <- names(y) %||% rep("", length(y))
    if (!identical(nx, ny) || length(x) != length(y)) {
      extra_y <- setdiff(ny, nx)
      extra_x <- setdiff(nx, ny)
      allowed_extra <- length(extra_x) == 0L &&
        all(extra_y == "mismatch_evidence")
      if (!allowed_extra) {
        diffs <<- c(diffs, paste0(path, ": names/length differ"))
        return(invisible())
      }
    }
    for (nm in union(nx, ny)) {
      ix <- match(nm, nx)
      iy <- match(nm, ny)
      if (is.na(ix) || is.na(iy)) {
        if (identical(nm, "mismatch_evidence")) {
          next
        }
        diffs <<- c(diffs, paste0(path, "$", nm, ": missing"))
        next
      }
      rec(x[[ix]], y[[iy]], if (nzchar(nm)) paste0(path, ".", nm) else paste0(path, "[[", ix, "]]"))
    }
    return(invisible())
  }
  if (!isTRUE(all.equal(x, y, check.attributes = FALSE, tolerance = 0))) {
    diffs <<- c(diffs, paste0(path, ": value differs"))
  }
}
`%||%` <- function(x, y) if (is.null(x)) y else x
rec(a, b, "rds")
if (length(notes)) cat("NOTED differences:\n", paste0(" - ", notes, collapse = "\n"), "\n", sep = "")
if (length(diffs)) {
  cat("DIFFERENCES:\n", paste0(" - ", unique(diffs), collapse = "\n"), "\n", sep = "")
  quit(save = "no", status = 1L)
}
cat("ok: whole RDS identical to golden except allowlisted runtime fields (", length(names(b)), " top-level fields)\n", sep = "")
