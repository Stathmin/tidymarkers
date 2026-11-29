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
#  The scan is over the block a top-level `name <- function` opens.  A literal
#  assembled through a variable or `rlang::exec()` is outside it, and the NULL
#  rule is name-based: a block that tests `nrow(x)` anywhere is not asked about
#  its `is.null(x)`.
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
  message("skip (yaml not installed)")
  quit(status = 0L)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# The blocks one file opens with a top-level `name <- function`; a definition
# ends where the next one starts.  Indented helpers inside a function are part
# of that function's block.
function_blocks <- function(lines) {
  starts <- grep("^[A-Za-z_.][A-Za-z0-9_.]*[[:space:]]*<-[[:space:]]*function", lines)
  if (!length(starts)) {
    return(list())
  }
  ends <- c(starts[-1L] - 1L, length(lines))
  out <- vector("list", length(starts))
  for (i in seq_along(starts)) {
    name <- sub("[[:space:]]*<-.*$", "", lines[[starts[[i]]]])
    out[[i]] <- list(name = name, text = paste(lines[starts[[i]]:ends[[i]]], collapse = "\n"))
  }
  out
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

# The names of the blocks that answer a bare 0x0 tibble.
empty_sites <- function(lines) {
  blocks <- function_blocks(lines)
  hit <- vapply(blocks, function(b) {
    ex <- tryCatch(parse(text = b$text)[[1L]], error = function(e) NULL)
    if (is.null(ex)) {
      return(FALSE)
    }
    answers_empty(ex)
  }, logical(1))
  vapply(blocks[hit], function(b) b$name, character(1))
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

# Blocks that keep a NULL fallback on a value a bind produced.  A block that
# tests `nrow()`/`ncol()`/`length()` of the same name is not reported: the
# fallback is accompanied by the emptiness test that catches the 0x0 table.
# `%||%` is always reported, because it is the fallback itself.
dead_fallbacks <- function(lines) {
  blocks <- function_blocks(lines)
  hit <- vapply(blocks, function(b) {
    ex <- tryCatch(parse(text = b$text)[[1L]], error = function(e) NULL)
    if (is.null(ex)) {
      return(FALSE)
    }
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
  vapply(blocks[hit], function(b) b$name, character(1))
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
  "default_answer <- function(x, out = tibble::tibble()) out"
)
stopifnot(identical(
  sort(empty_sites(probe)),
  c("default_answer", "empty_answer", "newline_spelling", "space_spelling")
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
  "}"
)
stopifnot(identical(
  sort(dead_fallbacks(fallback_probe)),
  c("dead_assign", "dead_percent", "dead_pipe")
))

# --- the scan ---------------------------------------------------------------
files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
lines_by_file <- lapply(files, function(f) readLines(f, warn = FALSE))
sites <- sort(unique(unlist(lapply(lines_by_file, empty_sites), use.names = FALSE)))
fallbacks <- sort(unique(unlist(lapply(lines_by_file, dead_fallbacks), use.names = FALSE)))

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
