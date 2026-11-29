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

if (!requireNamespace("yaml", quietly = TRUE)) {
  message("skip (yaml not installed)")
  quit(status = 0L)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# The reducing calls a missing value can be dropped from.  A declared roster,
# not every base function that takes `na.rm`: `range()`/`quantile()` are not
# used in R/ today, and a new one needs a row here.
reduce_primitive <- c(
  "sum", "min", "max", "mean", "median", "prod", "any", "all",
  "pmin", "pmax", "sd", "var"
)

# The bare name of a call head: `min`, `base::min` and `dplyr::first` all
# resolve to their last component.
call_name <- function(call) {
  if (!is.call(call)) {
    return(NA_character_)
  }
  head <- tryCatch(call[[1L]], error = function(e) NULL)
  if (is.name(head)) {
    return(as.character(head))
  }
  if (is.call(head)) {
    op <- tryCatch(as.character(head[[1L]]), error = function(e) "")
    if (op %in% c("::", ":::")) {
      return(as.character(tryCatch(head[[3L]], error = function(e) "")))
    }
  }
  NA_character_
}

# Every function definition in a parsed file, named by its assignment path.
collect_units <- function(expr, prefix, out) {
  if (!is.call(expr)) {
    return(out)
  }
  head <- call_name(expr)
  if (identical(head, "function")) {
    unit <- if (nzchar(prefix)) prefix else "<anonymous>"
    while (!is.null(out[[unit]])) unit <- paste0(unit, "#", length(out) + 1L)
    out[[unit]] <- expr[[3L]]
    return(collect_units(expr[[3L]], paste0(unit, "/"), out))
  }
  if (head %in% c("<-", "=") && length(expr) == 3L && identical(call_name(expr[[3L]]), "function")) {
    name <- if (is.name(expr[[2L]])) as.character(expr[[2L]]) else "<anonymous>"
    return(collect_units(expr[[3L]], paste0(prefix, name), out))
  }
  for (i in seq_along(expr)) out <- collect_units(expr[[i]], prefix, out)
  out
}

# The `na.rm` argument of a reduction as written, or NULL.
na_rm_arg <- function(expr, name) {
  if (!identical(name, "function")) {
    head <- call_name(expr)
    if (is.na(head) || !head %in% reduce_primitive) {
      return(NULL)
    }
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
  if (is.logical(arg) && length(arg) == 1L) return(isTRUE(arg))
  if (is.name(arg) && identical(as.character(arg), "T")) return(TRUE)
  if (is.numeric(arg) && length(arg) == 1L) return(identical(as.numeric(arg), 1))
  FALSE
}

# A reduction that drops missing values, in body order; a nested definition is
# its own unit and needs its own entry.
scan_drops <- function(expr, found = character()) {
  if (!is.call(expr)) {
    return(found)
  }
  name <- call_name(expr)
  rm_arg <- na_rm_arg(expr, name)
  if (!is.null(rm_arg) && flag_true(rm_arg)) {
    found <- c(found, name)
  }
  if (identical(name, "function")) {
    return(found)
  }
  for (i in seq_along(expr)) found <- scan_drops(expr[[i]], found)
  found
}

scan_missing <- function(bodies) {
  out <- list()
  for (symbol in names(bodies)) {
    drops <- scan_drops(bodies[[symbol]])
    if (length(drops)) out[[symbol]] <- drops
  }
  out
}

missing_registry <- function() {
  yaml::read_yaml("dev/missing.yml")$entries %||% list()
}

check_missing <- function(registry, hits) {
  problems <- character()
  symbols <- vapply(registry, `[[`, character(1), "symbol")
  reason <- vapply(registry, function(e) e$reason %||% "", character(1))
  no_reason <- symbols[!nzchar(reason)]
  if (length(no_reason)) {
    problems <- c(problems, paste0("missing-value entry without a reason: ", no_reason))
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
    helper = "function(x) { inner <- function(y) max(y, na.rm = TRUE); inner(x) }"
  )
  exprs <- Map(
    function(name, text) parse(text = paste0(name, " <- ", text))[[1L]],
    names(bodies), bodies
  )
  units <- list()
  for (expr in exprs) units <- collect_units(expr, "", units)
  hits <- scan_missing(units)
  empty <- check_missing(list(), hits)
  expected <- paste0(
    "undedicated missing-value drop (keep the NA, or add to dev/missing.yml): ",
    c(
      "any_drop", "dropped", "dropped_short", "dropped_one", "in_brace", "nested",
      "namespaced", "helper/inner"
    )
  )
  if (!identical(sort(empty), sort(expected))) {
    stop(sprintf(
      "self-test: a dropped missing value was not caught (got: %s)",
      paste(sort(empty), collapse = ", ")
    ))
  }
  if (any(c("kept", "literal_false", "quoted_true", "strings", "shadowed") %in% names(hits))) {
    stop("self-test: a non-drop was reported")
  }
  if (!identical(hits[["dropped"]], "sum") || !identical(hits[["helper/inner"]], "max") ||
    !identical(hits[["dropped_short"]], "sum")) {
    stop("self-test: a detected drop does not name its reduction")
  }
  ok <- check_missing(
    lapply(setdiff(names(hits), character(0)), function(s) list(symbol = s, reason = "self-test")),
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

r_functions <- function(files = list.files("R", "\\.R$", full.names = TRUE)) {
  out <- list()
  for (file in files) {
    exprs <- tryCatch(parse(file), error = function(e) NULL)
    if (is.null(exprs)) next
    for (expr in as.list(exprs)) out <- collect_units(expr, "", out)
  }
  out
}

self_test()
hits <- scan_missing(r_functions())
registry <- missing_registry()
problems <- check_missing(registry, hits)

if (length(problems)) {
  cat("missing-value gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(hits), " function(s) drop a missing value in ",
  sum(lengths(hits)), " reduction(s), ", length(registry),
  " registered with a reason; self-test passed\n",
  sep = ""
)
