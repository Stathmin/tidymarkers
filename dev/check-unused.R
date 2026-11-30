#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-unused.R  --  an assignment no code reads is registered or gone
# =============================================================================
#  `codetools::checkUsage()` judges one body at a time and finds an assignment
#  nothing reads.  Run over the package it reported 24 findings on `main` at
#  a62e8147, and every one was a false positive of the same kind: the variable
#  is read inside a `glue`/`cli` template, which is a string constant to the
#  syntax tree (ADR 0190).  That blindness is why no gate ran codetools at all;
#  with the template reader (`dev/template-code.R`) the answer is usable, and
#  the remaining finding is the one worth blocking on: a real copy that drifts.
#
#  The gate subtracts the template reads it can see and requires a ledger entry
#  (`dev/unused.yml`) for anything left.  It is deliberately narrower than
#  codetools: only the local-unused class is judged, so a missing global stays
#  another gate's question.
#
#  Fails when:
#    - an unused local has no ledger entry              (new dead assignment)
#    - a ledger entry no longer has such a finding     (stale justification)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-unused.R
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

# The names a body reads inside its templates.  The whole unit is read, nested
# definitions included: codetools reports a nested body's finding under the
# enclosing symbol, so the subtraction has to look as deep as the report does.
# It is a name-level subtraction, so a dead `x` beside a template that reads a
# different `x` is excused; that is the coarseness codetools already has.
template_reads <- function(expr, found = character()) {
  if (!is.call(expr)) {
    return(found)
  }
  code <- template_code(expr)
  if (length(code)) found <- c(found, unlist(lapply(code, all.names), use.names = FALSE))
  for (i in seq_along(expr)) found <- template_reads(expr[[i]], found)
  found
}

# The variable codetools named in its finding, or NA for any other message.
unused_variable <- function(message) {
  if (!grepl("local variable .* assigned but may not be used", message)) {
    return(NA_character_)
  }
  sub("^.*local variable \u2018([^\u2019]+)\u2019.*$", "\\1", message)
}

# One unit's body, as the closure codetools inspects.
as_closure <- function(body) {
  eval(call("function", as.pairlist(alist()), body), envir = baseenv())
}

scan_unused <- function(bodies) {
  out <- list()
  for (symbol in names(bodies)) {
    body <- bodies[[symbol]]
    messages <- character()
    codetools::checkUsage(
      as_closure(body),
      symbol,
      report = function(m) messages <<- c(messages, m),
      suppressUndefined = TRUE
    )
    found <- vapply(messages, unused_variable, character(1))
    found <- found[!is.na(found)]
    if (!length(found)) next
    read <- template_reads(body)
    left <- setdiff(unique(found), read)
    if (length(left)) out[[symbol]] <- left
  }
  out
}

unused_registry <- function() {
  yaml::read_yaml("dev/unused.yml")$entries %||% list()
}

# One "symbol: variable" key per finding and per entry, so a ledger row and a
# finding can be compared as plain strings.
finding_keys <- function(hits) {
  unlist(
    lapply(names(hits), function(symbol) paste0(symbol, ": ", hits[[symbol]])),
    use.names = FALSE
  )
}

check_unused <- function(registry, hits) {
  problems <- character()
  symbols <- vapply(registry, `[[`, character(1), "symbol")
  variables <- vapply(registry, `[[`, character(1), "variable")
  reason <- vapply(registry, function(e) e$reason %||% "", character(1))
  key <- sprintf("%s: %s", symbols, variables)
  no_reason <- key[!nzchar(reason)]
  if (length(no_reason)) {
    problems <- c(problems, paste0("unused entry without a reason: ", no_reason))
  }
  found <- finding_keys(hits)
  unregistered <- setdiff(found, key)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0("local assigned but never read (remove it, or add to dev/unused.yml): ", unregistered)
    )
  }
  stale <- setdiff(key, found)
  if (length(stale)) {
    problems <- c(
      problems,
      paste0("dev/unused.yml is stale (nothing is unused there any more): ", stale)
    )
  }
  problems
}

self_test <- function() {
  bodies <- list(
    dead = quote({
      a <- 1
      TRUE
    }),
    templated = quote({
      b <- 2
      glue::glue("value {b}")
    }),
    templated_expression = quote({
      d <- data.frame(x = 1)
      glue::glue("rows {nrow(d)}")
    }),
    read = quote({
      c <- 3
      c + 1
    }),
    literal = quote({
      e <- 4
      glue::glue("literal e")
    })
  )
  hits <- scan_unused(bodies)
  if (!identical(names(hits), c("dead", "literal"))) {
    stop(sprintf(
      "self-test: a dead assignment was missed or a template read was flagged (got: %s)",
      paste(names(hits), collapse = ", ")
    ))
  }
  if (!identical(hits[["dead"]], "a") || !identical(hits[["literal"]], "e")) {
    stop("self-test: a finding does not name its variable")
  }
  empty <- check_unused(list(), hits)
  if (!length(empty) || !any(grepl("never read", empty))) {
    stop("self-test: an unregistered dead assignment was not caught")
  }
  ok <- check_unused(
    list(
      list(symbol = "dead", variable = "a", reason = "self-test"),
      list(symbol = "literal", variable = "e", reason = "self-test")
    ),
    hits
  )
  if (length(ok)) {
    stop("self-test: a registered assignment was flagged")
  }
  stale <- check_unused(list(list(symbol = "read", variable = "c", reason = "self-test")), hits)
  if (!any(grepl("is stale", stale))) {
    stop("self-test: a ledger entry with no finding was not caught")
  }
  invisible(TRUE)
}

self_test()
hits <- scan_unused(r_functions())
registry <- unused_registry()
problems <- check_unused(registry, hits)

if (length(problems)) {
  cat("unused-assignment gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(finding_keys(hits)), " unused local(s) in ",
  length(hits), " function(s), ", length(registry), " registered with a reason; self-test passed\n",
  sep = ""
)
