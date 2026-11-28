#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-formals.R  --  no formal survives that no reader uses
# =============================================================================
#  ADR 0106 named the rule: an argument that no body reads is not API, it is a
#  promise the caller cannot keep.  ZV140-ZV142 closed three cases by hand
#  (`in_silico_pcr(pam)`, `marker_replay(tolerance)`, two internal formals), and
#  each was found by an audit that nothing repeats.  This gate makes the audit a
#  checked roster.
#
#  A top-level function in R/ whose body never names a formal fails, unless it
#  is registered in `dev/formals.yml` with a reason.  "Names" includes the
#  symbol, a default that reads it, and a `{name}` template in a cli/glue
#  message: `abort_msg("`{arg}` must be ...")` reads `arg` through the string,
#  so a scan that only looks at symbols would call every message helper dead.
#
#  Skipped in the script, because the language owns the argument:
#    - an S3 generic or method whose body calls `UseMethod()`/`NextMethod()`;
#    - `x`, `y`, `to` in a `vec_*` method (the vctrs protocol).
#  Everything else is either read or registered.
#
#  `...` is not a ledger formal: a body may forward it without naming it, so the
#  symbol scan cannot tell "forwarded" from "dropped".  For an exported function
#  that is not an S3 method or generic, the gate requires `...` to be read or
#  forwarded (ZV144 removed the last five that were neither).
#
#  Fails when:
#    - an unread formal has no ledger entry          (new dead argument)
#    - a ledger entry no longer matches an unread    (stale justification)
#    - an entry names a formal the unit reads        (the entry hides nothing)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-formals.R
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

# Top-level units only: a closure inside a body is part of that body, not an
# API, and a formal it fails to read is the parent's business (ZV142).
collect_units <- function(expr, out) {
  if (!is.call(expr)) {
    return(out)
  }
  if (identical(call_name(expr), "function")) {
    return(out)
  }
  if (call_name(expr) %in% c("<-", "=") && length(expr) == 3L &&
    identical(call_name(expr[[3L]]), "function")) {
    name <- if (is.name(expr[[2L]])) as.character(expr[[2L]]) else "<anonymous>"
    out[[name]] <- expr[[3L]]
    return(out)
  }
  for (i in seq_along(expr)) out <- collect_units(expr[[i]], out)
  out
}

# A body owns its dispatch if it calls UseMethod()/NextMethod() anywhere: the
# object is read by the dispatch, not by this frame.  `all.names()` sees the
# call head and does not force a missing argument, which a recursive walk would.
dispatches <- function(body) {
  any(all.names(body) %in% c("UseMethod", "NextMethod"))
}

# The names a body reads.  `all.names()` walks formals, closures and formulas;
# a missing formal default (the empty symbol) is skipped by `lapply`.
body_names <- function(fn) {
  defaults <- unlist(lapply(fn[[2L]], function(z) all.names(z)), use.names = FALSE)
  c(defaults, all.names(fn[[3L]]))
}

# cli/glue reads a formal through a template: `"{arg}"`, `"{.pkg {pkg}}"`.
glue_reads <- function(text, name) {
  grepl(sprintf("\\{[^{}]*\\b%s\\b", name), text)
}

protocol <- function(unit, formal) {
  formal == "..." ||
    (startsWith(unit, "vec_") && formal %in% c("x", "y", "to"))
}

# Every unread formal of one unit, as `unit|formal` keys.
unread_keys <- function(unit, fn) {
  body <- fn[[3L]]
  if (dispatches(body)) {
    return(character())
  }
  names <- names(fn[[2L]])
  if (is.null(names)) {
    return(character())
  }
  used <- body_names(fn)
  text <- paste(deparse(body, width.cutoff = 500L), collapse = " ")
  dead <- character()
  for (formal in names) {
    if (protocol(unit, formal) || formal %in% used || glue_reads(text, formal)) {
      next
    }
    dead <- c(dead, paste0(unit, "|", formal))
  }
  dead
}

scan_units <- function(files = list.files("R", "\\.R$", full.names = TRUE)) {
  units <- list()
  for (file in files) {
    exprs <- tryCatch(parse(file, keep.source = FALSE), error = function(e) NULL)
    if (is.null(exprs)) {
      next
    }
    for (expr in as.list(exprs)) units <- collect_units(expr, units)
  }
  units
}

scan_all <- function(units) {
  keys <- character()
  for (unit in names(units)) keys <- c(keys, unread_keys(unit, units[[unit]]))
  sort(unique(keys))
}

# Exported names that are plain functions.  An S3 method carries its generic's
# `...` by contract, and a generic dispatches on the object rather than reading.
exported_plain <- function(units) {
  lines <- readLines("NAMESPACE")
  exports <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", lines, value = TRUE))
  exports <- gsub("[\"`]", "", exports)
  methods <- grep("^S3method\\(", lines, value = TRUE)
  parts <- regmatches(
    methods,
    regexec("^S3method\\([\"`]?([^,\"`]+)[\"`]?,\\s*[\"`]?([^,\"`)]+)", methods)
  )
  method_names <- vapply(parts, function(z) paste0(z[[2L]], ".", z[[3L]]), character(1))
  setdiff(intersect(exports, names(units)), method_names)
}

# An exported plain function may not accept an argument it cannot read: `...`
# that no body names is not forwarding, it is a silent drop.
unread_dots <- function(units, exported) {
  bad <- character()
  for (unit in exported) {
    fn <- units[[unit]]
    if (!("..." %in% names(fn[[2L]])) || dispatches(fn[[3L]]) ||
      "..." %in% body_names(fn)) {
      next
    }
    bad <- c(bad, unit)
  }
  bad
}

registry <- function() {
  yaml::read_yaml("dev/formals.yml")$entries
}

# The keys an entry justifies: an exact symbol, or every unit the pattern
# matches, limited to the formals it names.
covered <- function(entry, keys) {
  units <- sub("\\|.*$", "", keys)
  formals <- sub("^.*\\|", "", keys)
  hit <- if (!is.null(entry$pattern)) grepl(entry$pattern, units) else units == entry$symbol
  keep <- hit & formals %in% unlist(entry$formals %||% list())
  keys[keep]
}

check_formals <- function(entries, keys) {
  problems <- character()
  if (!length(entries)) {
    if (length(keys)) {
      problems <- paste0("unread formal (remove it, or register it in dev/formals.yml): ", keys)
    }
    return(problems)
  }
  reasons <- vapply(entries, function(e) e$reason %||% "", character(1))
  if (any(!nzchar(reasons))) {
    problems <- c(problems, "dev/formals.yml entry without a reason")
  }
  justified <- character()
  for (entry in entries) {
    keys_hit <- covered(entry, keys)
    if (!length(keys_hit)) {
      label <- entry$pattern %||% entry$symbol %||% "<unnamed>"
      problems <- c(problems, paste0("dev/formals.yml is stale: ", label, " no longer covers an unread formal"))
    }
    justified <- c(justified, keys_hit)
  }
  unregistered <- setdiff(keys, justified)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0("unread formal (remove it, or register it in dev/formals.yml): ", unregistered)
    )
  }
  problems
}

self_test <- function() {
  texts <- c(
    dead = "function(a) 1",
    read = "function(a) a + 1",
    default = "function(a, b = a) b",
    glue = "function(a) abort_msg(\"`{a}` must be a number.\")",
    nested_glue = "function(a) cli::cli_abort(\"Bad {.val {a}}.\")",
    dispatch = "function(x) UseMethod(\"f\")",
    vec_probe = "function(x, y, ...) NULL",
    plain_x = "function(x) 1",
    forwarded = "function(...) list(...)",
    unread_pair = "function(a, b) a",
    dots_drop = "function(x, ...) x",
    dots_forward = "function(x, ...) list(..., x)",
    dots_dispatch = "function(x, ...) UseMethod(\"f\")"
  )
  units <- list()
  for (name in names(texts)) {
    units <- collect_units(parse(text = paste0(name, " <- ", texts[[name]]))[[1L]], units)
  }
  keys <- character()
  for (unit in names(units)) keys <- c(keys, unread_keys(unit, units[[unit]]))
  keys <- sort(unique(keys))
  # `vec_probe` is a vctrs method, so `x`/`y` are protocol; `plain_x` proves the
  # protocol exemption is not global.
  expected <- c("dead|a", "plain_x|x", "unread_pair|b")
  if (!identical(keys, expected)) {
    stop("self-test: scanner did not report the dead formals")
  }
  bad_dots <- unread_dots(units, c("dots_drop", "dots_forward", "dots_dispatch"))
  if (!identical(bad_dots, "dots_drop")) {
    stop("self-test: an exported unread `...` was not caught")
  }
  empty <- check_formals(list(), keys)
  if (length(empty) != length(keys)) {
    stop("self-test: an empty ledger did not fail every unread formal")
  }
  ok <- check_formals(
    list(
      list(symbol = "dead", formals = list("a"), reason = "self-test"),
      list(symbol = "unread_pair", formals = list("b"), reason = "self-test"),
      list(symbol = "plain_x", formals = list("x"), reason = "self-test")
    ),
    keys
  )
  if (length(ok)) {
    stop("self-test: a fully registered ledger was flagged")
  }
  stale <- check_formals(
    list(
      list(symbol = "dead", formals = list("a"), reason = "self-test"),
      list(symbol = "unread_pair", formals = list("b"), reason = "self-test"),
      list(symbol = "plain_x", formals = list("x"), reason = "self-test"),
      list(symbol = "read", formals = list("a"), reason = "self-test")
    ),
    keys
  )
  if (!any(grepl("stale", stale))) {
    stop("self-test: a stale entry was accepted")
  }
  invisible(TRUE)
}

self_test()
units <- scan_units()
keys <- scan_all(units)
entries <- registry()
problems <- check_formals(entries, keys)
exported <- exported_plain(units)
bad_dots <- unread_dots(units, exported)
if (length(bad_dots)) {
  problems <- c(
    problems,
    paste0("exported `...` with no reader (forward it, or remove it): ", bad_dots)
  )
}

if (length(problems)) {
  cat("formal gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(keys), " registered unread formal(s), ",
  length(entries), " ledger entr", if (length(entries) == 1L) "y" else "ies",
  "; `...` read by ", length(exported), " exported function(s)",
  "; self-test passed\n",
  sep = ""
)
