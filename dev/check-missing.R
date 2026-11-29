#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-missing.R  --  a dropped missing value is declared, not remembered
# =============================================================================
#  ADR 0130-0133 named the rule one member at a time: a quantity built from a
#  set (a coverage ratio, a summed frequency, a Tm gap) is unknown until every
#  member is measured.  The mechanism that broke each one was the same: a
#  reducing call with `na.rm = TRUE` deleted the unmeasured member, and the
#  remainder was reported as the whole set.
#
#  This gate makes the roster checked, not remembered: a top-level function in
#  R/ that drops a missing value in a reduction must be registered in
#  `dev/missing.yml` with a reason, or keep the `NA`.  The ledger says why the
#  dropped value cannot be unknown, or why dropping it is the safe direction
#  (a bound, an optional column, a validation guard, a message chooser).
#
#  The scan is syntactic: a reduction dispatched through `rlang::exec()` is
#  outside it.  The one site, `thermo_crosscheck()` in R/marker_priors.R, binds
#  optional scheme columns, where `NA` means "this scheme has no such Tm" - the
#  documented optional-column reading (ADR 0133 amendment).
#
#  Fails when:
#    - a dropping reduction has no ledger entry   (new silent drop)
#    - a ledger entry no longer has a site        (stale justification)
#    - an entry has no reason
#    - a reduction outside the declared roster drops a missing value (ZV285):
#      the scan judges the roster in both directions, so a new head is a
#      finding, not silence
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-missing.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

source("dev/template-code.R")

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ledger gate would judge nothing")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# The reducing calls a missing value can be dropped from.  A declared roster,
# not every base function that takes `na.rm`.  The roster is judged in both
# directions (ZV285): a head outside it that drops a missing value fails the
# gate, so `range(x, na.rm = TRUE)` cannot arrive unjudged.
reduce_primitive <- c(
  "sum", "min", "max", "mean", "median", "prod", "any", "all",
  "pmin", "pmax", "sd", "var"
)

# Calls that hand `na.rm` to a reduction chosen at run time.  `exec` is the one
# head the syntactic scan cannot judge; its site is named in the header.
rm_dispatch <- c("exec")

# The bare name of a call head: `min`, `base::min` and `dplyr::first` all
# resolve to their last component.
call_name <- function(call) {
  if (!is.call(call)) {
    return(NA_character_)
  }
  name <- node_name(call)
  if (nzchar(name)) name else NA_character_
}

# The `na.rm` argument of a call as written, or NULL.  The head is not judged
# here: an in-roster reduction is a drop, an out-of-roster one is a finding of
# its own, and both need the argument.
na_rm_arg <- function(expr, name) {
  if (!identical(name, "function") && !is.na(name)) {
    args <- tryCatch(as.list(expr)[-1L], error = function(e) list())
    named <- names(args)
    if (is.null(named) || !"na.rm" %in% named) {
      return(NULL)
    }
    return(args[[which(named == "na.rm")[[1L]]]])
  }
  NULL
}

# The flag as a value, not as one spelling of it (ZV240).  `sum(x, na.rm = T)`
# drops the missing value exactly as `TRUE` does: base reserves `T` for it, and
# a scan that compares the deparsed text to "TRUE" sees neither `T` nor the
# numeric `1` that R also reads as true.  A string "TRUE" is text, not a flag.
flag_true <- function(arg) {
  if (is.logical(arg) && length(arg) == 1L) {
    return(isTRUE(arg))
  }
  if (is.name(arg) && identical(as.character(arg), "T")) {
    return(TRUE)
  }
  if (is.numeric(arg) && length(arg) == 1L) {
    return(identical(as.numeric(arg), 1))
  }
  FALSE
}

# A reduction that drops missing values, in body order; a nested definition is
# its own unit and needs its own entry.  Two rosters come out of one walk: the
# declared reductions (`drops`) and the heads outside the roster (`outside`).
scan_rm <- function(expr, found = NULL) {
  if (is.null(found)) found <- list(drops = character(), outside = character())
  if (!is.call(expr)) {
    return(found)
  }
  name <- call_name(expr)
  rm_arg <- na_rm_arg(expr, name)
  if (!is.null(rm_arg) && flag_true(rm_arg)) {
    if (name %in% reduce_primitive) {
      found$drops <- c(found$drops, name)
    } else if (!name %in% rm_dispatch) {
      found$outside <- c(found$outside, name)
    }
  }
  if (identical(name, "function")) {
    return(found)
  }
  # A template's braced spans are code the evaluator runs (ADR 0190).
  for (code in template_code(expr)) found <- scan_rm(code, found)
  for (i in seq_along(expr)) found <- scan_rm(expr[[i]], found)
  found
}

scan_field <- function(units, field) {
  out <- list()
  for (symbol in names(units)) {
    found <- list(drops = character(), outside = character())
    for (code in unit_code(units[[symbol]])) found <- scan_rm(code, found)
    if (length(found[[field]])) out[[symbol]] <- found[[field]]
  }
  out
}

scan_missing <- function(units) scan_field(units, "drops")

scan_outside <- function(units) scan_field(units, "outside")

missing_registry <- function() {
  yaml::read_yaml("dev/missing.yml")$entries %||% list()
}

check_missing <- function(registry, hits, outside = list()) {
  problems <- character()
  symbols <- vapply(registry, `[[`, character(1), "symbol")
  reason <- vapply(registry, function(e) e$reason %||% "", character(1))
  no_reason <- symbols[!nzchar(reason)]
  if (length(no_reason)) {
    problems <- c(problems, paste0("missing-value entry without a reason: ", no_reason))
  }
  if (length(outside)) {
    problems <- c(
      problems,
      paste0(
        "reduction outside the roster (add it to reduce_primitive, or drop the NA): ",
        vapply(
          names(outside),
          function(symbol) paste0(symbol, " (", paste(unique(outside[[symbol]]), collapse = ", "), ")"),
          character(1),
          USE.NAMES = FALSE
        )
      )
    )
  }
  unregistered <- setdiff(names(hits), symbols)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0(
        "undedicated missing-value drop (keep the NA, or add to dev/missing.yml): ",
        unregistered
      )
    )
  }
  stale <- setdiff(symbols, names(hits))
  if (length(stale)) {
    problems <- c(
      problems,
      paste0("dev/missing.yml is stale (the symbol no longer drops one): ", stale)
    )
  }
  problems
}

self_test <- function() {
  bodies <- c(
    dropped = "function(x) sum(x, na.rm = TRUE)",
    dropped_short = "function(x) sum(x, na.rm = T)",
    dropped_one = "function(x) mean(x, na.rm = 1)",
    kept = "function(x) sum(x)",
    literal_false = "function(x) sum(x, na.rm = FALSE)",
    quoted_true = "function(x) sum(x, na.rm = \"TRUE\")",
    nested = "function(x) mean(x, na.rm = TRUE)",
    namespaced = "function(x) base::max(x, na.rm = TRUE)",
    any_drop = "function(x) any(x < 0, na.rm = TRUE)",
    in_brace = "function(x) { y <- x; all(is.finite(y), na.rm = TRUE) }",
    strings = "function(x) paste0(\"sum(x, na.rm = TRUE)\")",
    shadowed = "function(x) { na.rm <- TRUE; sum(x) }",
    helper = "function(x) { inner <- function(y) max(y, na.rm = TRUE); inner(x) }",
    templated = "function(x) glue::glue(\"sum so far {sum(x, na.rm = TRUE)}\")",
    template_literal = "function(x) glue::glue(\"sum(x, na.rm = TRUE)\")",
    template_doubled = "function(x) glue::glue(\"{{sum(x, na.rm = TRUE)}}\")",
    # a default argument runs on every call (ZV258)
    default_drop = "function(x, total = sum(x, na.rm = TRUE)) total",
    default_kept = "function(x, total = sum(x)) total",
    # a reduction outside the roster is a finding, not silence (ZV285)
    range_drop = "function(x) range(x, na.rm = TRUE)",
    quantile_drop = "function(x) stats::quantile(x, na.rm = TRUE)",
    # the one dispatcher the scan cannot judge, named in the header
    exec_drop = "function(x) rlang::exec(\"sum\", x, na.rm = TRUE)",
    range_kept = "function(x) range(x)"
  )
  exprs <- Map(
    function(name, text) parse(text = paste0(name, " <- ", text))[[1L]],
    names(bodies), bodies
  )
  units <- list()
  for (expr in exprs) units <- collect_units(expr, "", units)
  hits <- scan_missing(units)
  outside <- scan_outside(units)
  empty <- check_missing(list(), hits, outside)
  expected <- c(
    paste0(
      "undedicated missing-value drop (keep the NA, or add to dev/missing.yml): ",
      c(
        "any_drop", "dropped", "dropped_short", "dropped_one", "in_brace", "nested",
        "namespaced", "helper/inner", "templated", "default_drop"
      )
    ),
    paste0(
      "reduction outside the roster (add it to reduce_primitive, or drop the NA): ",
      c("quantile_drop (quantile)", "range_drop (range)")
    )
  )
  if (!identical(sort(empty), sort(expected))) {
    stop(sprintf(
      "self-test: a dropped missing value was not caught (got: %s)",
      paste(sort(empty), collapse = ", ")
    ))
  }
  if (any(c("kept", "literal_false", "quoted_true", "strings", "shadowed", "default_kept") %in% names(hits))) {
    stop("self-test: a non-drop was reported")
  }
  if (any(c("range_drop", "quantile_drop") %in% names(hits))) {
    stop("self-test: an out-of-roster reduction was counted as a declared drop")
  }
  if (any(c("exec_drop", "range_kept") %in% names(outside)) ||
    !identical(outside[["range_drop"]], "range") ||
    !identical(outside[["quantile_drop"]], "quantile")) {
    stop("self-test: the out-of-roster scan named the wrong head")
  }
  kept_outside <- check_missing(
    lapply(names(hits), function(s) list(symbol = s, reason = "self-test")),
    hits, outside
  )
  if (!identical(sort(kept_outside), sort(expected[grepl("outside the roster", expected)]))) {
    stop("self-test: registering the drops did not isolate the out-of-roster finding")
  }
  if (any(c("template_literal", "template_doubled") %in% names(hits))) {
    stop("self-test: text outside a template span was read as code")
  }
  if (!identical(hits[["dropped"]], "sum") || !identical(hits[["helper/inner"]], "max") ||
    !identical(hits[["dropped_short"]], "sum")) {
    stop("self-test: a detected drop does not name its reduction")
  }
  ok <- check_missing(
    lapply(names(hits), function(s) list(symbol = s, reason = "self-test")),
    hits
  )
  if (length(ok)) {
    stop("self-test: a registered drop was flagged")
  }
  stale <- check_missing(list(list(symbol = "kept", reason = "self-test")), hits)
  if (!any(grepl("is stale", stale))) {
    stop("self-test: an entry with no site was not caught")
  }
  invisible(TRUE)
}

self_test()
units <- r_definitions()
hits <- scan_missing(units)
outside <- scan_outside(units)
registry <- missing_registry()
problems <- check_missing(registry, hits, outside)

if (length(problems)) {
  cat("missing-value gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(hits), " function(s) drop a missing value in ",
  sum(lengths(hits)), " reduction(s), ", length(registry),
  " registered with a reason; ", length(outside),
  " reduction(s) outside the roster; self-test passed\n",
  sep = ""
)
