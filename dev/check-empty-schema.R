#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-empty-schema.R  --  an empty answer keeps its documented columns
# =============================================================================
#  ADR 0136, 0140, 0141, 0152 and 0153 named the rule one member at a time: a
#  result with no rows still answers the columns its populated call returns.
#  The mechanism that broke each one was the same: an empty path answered
#  `tibble::tibble()`, a 0x0 table that `nrow()` and `print()` hide, while
#  `$column` reads `NULL` and `dplyr::filter()` fails on a missing column.
#
#  This gate makes the roster checked, not remembered: a top-level function in
#  R/ whose body contains a bare `tibble::tibble()` must be registered in
#  `dev/empty-schema.yml` with a reason, or answer a schema instead.  The call
#  is matched regardless of the whitespace inside its parentheses (ADR 0171):
#  the same call split over two lines is the same 0x0 answer.
#
#  The second spelling of the same 0x0 answer is a bind of nothing: ADR 0181
#  named it.  `purrr::list_rbind()`, `dplyr::bind_rows()` and `purrr::map_dfr()`
#  answer a 0x0 table for an empty input, never `NULL`, so a fallback keyed on
#  `NULL` (`%||%`, or `is.null(x)` with no `nrow()`/`ncol()`/`length()` test of
#  the same name beside it) cannot fire and the 0x0 answer travels on.  Such a
#  block must read `nrow()` or be registered under `fallbacks:`.
#
#  The scan reads the shared unit registry (`dev/template-code.R`), so a
#  top-level binding is seen however R spells it — `name <- function`,
#  `"name" <- function`, a definition that starts on the next line, and
#  `name = function`.  This file kept its own line regex, and three of those
#  four spellings were invisible to it (ADR 0214, ZV283).  A literal assembled
#  through a variable or `rlang::exec()` is outside the scan, and the NULL rule
#  is name-based: a unit that tests `nrow(x)` anywhere is not asked about its
#  `is.null(x)`.  A nested definition is judged under its parent's name.
#
#  Fails when:
#    - a bare `tibble::tibble()` has no ledger entry   (new 0x0 answer)
#    - a ledger entry no longer has a site            (stale justification)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-empty-schema.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ledger gate would judge nothing")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# the one unit registry: this file read units with a private line regex, so
# `"quoted" <- function`, a definition split after `<-` and `name = function`
# were invisible to the scan (ADR 0214, ZV283)
source(file.path(root, "dev", "template-code.R"))

# Top-level units only: a nested definition is judged as part of its parent's
# name, as this gate has always attributed it.  An `<anonymous>` unit has no
# name a ledger row could carry, so it is outside the roster.
top_level <- function(definitions) {
  definitions[!grepl("/", names(definitions), fixed = TRUE) &
    names(definitions) != "<anonymous>"]
}

# The units a probe text defines, read by the same registry as the scan.
probe_units <- function(text) {
  out <- list()
  for (e in as.list(parse(text = text))) out <- collect_units(e, "", out)
  top_level(out)
}

# A call to a bare `tibble()`: no argument, whatever the namespace spelling.
empty_call <- function(e) {
  is.call(e) && length(e) == 1L && identical(call_head(e), "tibble")
}

# Does this code answer a bare `tibble()`?  The tree, not the text: a comment or
# a message that names the answer is not the answer (ADR 0195, the rule ADR 0172
# set for the other gates).  A default argument is walked too, because it runs on
# every call.
answers_empty <- function(e) {
  if (!is.call(e)) {
    return(FALSE)
  }
  if (empty_call(e)) {
    return(TRUE)
  }
  if (identical(call_head(e), "function")) {
    defaults <- as.list(e[[2L]])
    return(
      any(vapply(defaults, answers_empty, logical(1))) || answers_empty(e[[3L]])
    )
  }
  any(vapply(as.list(e)[-1L], answers_empty, logical(1)))
}

# The names of the units that answer a bare 0x0 tibble.
empty_sites <- function(units) {
  hit <- vapply(units, answers_empty, logical(1))
  names(units)[hit]
}

# The other spelling of the same 0x0 answer: a bind of nothing.  `list_rbind()`,
# `bind_rows()` and `map_dfr()` answer a 0x0 table for an empty input, never
# `NULL`, so a fallback keyed on `NULL` (`%||%`, `is.null()`) cannot fire and the
# 0x0 answer travels on (ADR 0181).  `rbind()` is not a bind here: base answers
# `NULL` for no rows, which the fallback does catch.
bind_primitive <- c("list_rbind", "bind_rows", "map_dfr")

call_head <- function(x) {
  if (!is.call(x)) {
    return(NA_character_)
  }
  h <- tryCatch(x[[1L]], error = function(e) NULL)
  if (is.name(h)) {
    return(as.character(h))
  }
  if (is.call(h) && as.character(h[[1L]]) %in% c("::", ":::")) {
    return(as.character(h[[3L]]))
  }
  NA_character_
}

is_bind <- function(x) {
  if (!is.call(x)) {
    return(FALSE)
  }
  if (call_head(x) %in% bind_primitive) {
    return(TRUE)
  }
  # a pipe is a bind when its last stage is one: `map(x, f) |> list_rbind()`
  identical(call_head(x), "|>") && is_bind(x[[length(x)]])
}

# Units that keep a NULL fallback on a value a bind produced.  A unit that
# tests `nrow()`/`ncol()`/`length()` of the same name is not reported: the
# fallback is accompanied by the emptiness test that catches the 0x0 table.
# `%||%` is always reported, because it is the fallback itself.
dead_fallbacks <- function(units) {
  hit <- vapply(units, function(ex) {
    bound <- integer()
    empty_tested <- character()
    null_tests <- integer()
    percent <- FALSE
    step <- 0L
    walk <- function(e) {
      if (!is.call(e)) {
        return(invisible(NULL))
      }
      step <<- step + 1L
      at <- step
      head <- call_head(e)
      if (identical(head, "<-") && length(e) == 3L && is.name(e[[2L]]) && is_bind(e[[3L]])) {
        bound[as.character(e[[2L]])] <<- at
      }
      if (head %in% c("nrow", "ncol", "length") && length(e) == 2L && is.name(e[[2L]])) {
        empty_tested <<- c(empty_tested, as.character(e[[2L]]))
      }
      if (identical(head, "%||%") && is_bind(e[[2L]])) {
        percent <<- TRUE
      }
      if (identical(head, "is.null") && length(e) == 2L && is.name(e[[2L]])) {
        null_tests[as.character(e[[2L]])] <<- at
      }
      for (i in seq_along(e)) walk(e[[i]])
      invisible(NULL)
    }
    walk(ex)
    # a null test counts only when the bind it tests was assigned earlier
    tested <- names(null_tests)[bound[names(null_tests)] < null_tests]
    tested <- tested[!is.na(tested)]
    percent || length(setdiff(tested, empty_tested)) > 0L
  }, logical(1))
  names(units)[hit]
}

# --- self-test ---------------------------------------------------------------
probe <- c(
  "empty_answer <- function(x) {",
  "  if (!length(x)) return(tibble::tibble())",
  "  tibble::tibble(a = 1)",
  "}",
  "with_schema <- function(x) tibble::tibble(a = character())",
  "space_spelling <- function(x) {",
  "  if (!length(x)) return(tibble::tibble( ))",
  "  tibble::tibble(a = 1)",
  "}",
  "newline_spelling <- function(x) {",
  "  if (!length(x)) return(tibble::tibble(",
  "  ))",
  "  tibble::tibble(a = 1)",
  "}",
  "commented <- function(x) {",
  "  # a bare tibble::tibble() here is prose, not a call",
  "  tibble::tibble(a = x)",
  "}",
  "messaged <- function(x) {",
  "  inform_msg(\"a bare tibble::tibble() would lose the columns\")",
  "  tibble::tibble(a = x)",
  "}",
  "default_answer <- function(x, out = tibble::tibble()) out",
  # three spellings the line regex missed: a quoted binding, a definition that
  # starts on the next line, and `=` at the top level (ADR 0214)
  "\"quoted_answer\" <- function(x) tibble::tibble()",
  "split_answer <-",
  "  function(x) tibble::tibble()",
  "equals_answer = function(x) tibble::tibble()",
  "nested_owner <- function(x) {",
  "  helper <- function(y) tibble::tibble()",
  "  helper(x)",
  "}"
)
empty_probe <- probe_units(paste(probe, collapse = "\n"))
stopifnot(identical(
  sort(empty_sites(empty_probe)),
  c(
    "default_answer", "empty_answer", "equals_answer", "nested_owner",
    "newline_spelling", "quoted_answer", "space_spelling", "split_answer"
  )
))

fallback_probe <- c(
  "dead_percent <- function(x) purrr::list_rbind(x) %||% tibble::tibble(a = 1)",
  "dead_assign <- function(x) {",
  "  y <- purrr::map_dfr(x, identity)",
  "  if (is.null(y)) tibble::tibble(a = 1) else y",
  "}",
  "dead_pipe <- function(x) x |> dplyr::bind_rows() %||% tibble::tibble(a = 1)",
  "live_rows <- function(x) {",
  "  y <- purrr::list_rbind(x)",
  "  if (nrow(y)) y else tibble::tibble(a = 1)",
  "}",
  "live_null_and_rows <- function(x) {",
  "  y <- purrr::list_rbind(x)",
  "  if (is.null(y) || !nrow(y)) tibble::tibble(a = 1) else y",
  "}",
  # the same three spellings, on the fallback roster
  "\"quoted_dead\" <- function(x) purrr::list_rbind(x) %||% tibble::tibble(a = 1)",
  "split_dead <-",
  "  function(x) purrr::list_rbind(x) %||% tibble::tibble(a = 1)",
  "equals_dead = function(x) purrr::list_rbind(x) %||% tibble::tibble(a = 1)"
)
stopifnot(identical(
  sort(dead_fallbacks(probe_units(paste(fallback_probe, collapse = "\n")))),
  c(
    "dead_assign", "dead_percent", "dead_pipe", "equals_dead", "quoted_dead",
    "split_dead"
  )
))

# --- the scan ---------------------------------------------------------------
units <- top_level(r_definitions())
sites <- sort(unique(empty_sites(units)))
fallbacks <- sort(unique(dead_fallbacks(units)))

ledger <- yaml::read_yaml("dev/empty-schema.yml")
if (is.null(ledger$entries)) {
  ledger$entries <- list()
}
if (is.null(ledger$fallbacks)) {
  ledger$fallbacks <- list()
}

# One judge for both rosters: a site needs a row, a row needs a site and a reason.
roster_problems <- function(sites, rows, what) {
  declared <- vapply(rows, function(e) e$symbol %||% NA_character_, character(1))
  reasons <- vapply(rows, function(e) e$reason %||% "", character(1))
  out <- character()
  undeclared <- setdiff(sites, declared)
  if (length(undeclared)) {
    out <- c(out, paste0("undeclared ", what, ": ", undeclared, "()"))
  }
  stale <- setdiff(declared, sites)
  if (length(stale)) {
    out <- c(out, paste0("ledger ", what, " entry has no site: ", stale, "()"))
  }
  blank <- declared[nzchar(declared) & !nzchar(reasons)]
  if (length(blank)) {
    out <- c(out, paste0("ledger ", what, " entry has no reason: ", blank, "()"))
  }
  duplicated <- declared[duplicated(declared)]
  if (length(duplicated)) {
    out <- c(out, paste0("ledger ", what, " entry is listed twice: ", unique(duplicated), "()"))
  }
  out
}

failures <- c(
  roster_problems(sites, ledger$entries, "0x0 answer"),
  roster_problems(fallbacks, ledger$fallbacks, "dead NULL fallback")
)

if (length(failures)) {
  for (f in failures) {
    message("  fail ", f)
  }
  message("fail: ", length(failures), " empty-schema problem(s)")
  quit(status = 1L)
}

message(
  "  ok   ", length(sites), " empty answer(s), ",
  length(ledger$entries), " registered; ",
  length(fallbacks), " dead NULL fallback(s), ",
  length(ledger$fallbacks), " registered; self-test passed"
)
