#!/usr/bin/env Rscript
# =============================================================================
#  dev/template-code.R  --  the R code a `{...}` template carries
# =============================================================================
#  `glue::glue("pos is {as.integer(x$pos)}")` evaluates a position cast, and the
#  syntax tree sees only a string constant.  Every gate in dev/ that reads code
#  from a parsed body is therefore blind to a rule written inside a template
#  (measured: dev/check-casts.R, dev/check-missing.R and dev/check-case.R all
#  answered `ok` on planted probes in R/, ADR 0188).  This file is the one
#  reader of that code: a template head's braced spans are parsed as R.
#
#  `template_code()` answers for one call node, in body order; a caller that
#  walks a body itself calls it at each node, so no rule is counted twice.
#
#  Only a span is code.  Text outside the braces is literal, so a plain string
#  such as `paste0("as.integer(x$pos)")` carries none.  `{{` and `}}` are a
#  literal brace in glue and start no span.
#
#  cli markup (`{.code ..., .fn ...}`) is a lead-in to an evaluated argument and
#  parses as a call, so its argument is still walked; a span that does not
#  parse at all is skipped, since cli and glue both abort on it at run time.
# =============================================================================

# Heads whose string arguments are templates the evaluator runs.
template_heads <- c(
  "glue", "glue_data", "str_glue", "str_glue_data",
  "cli_abort", "cli_warn", "cli_inform", "cli_alert", "cli_alert_info",
  "cli_alert_warning", "cli_alert_danger", "cli_alert_success", "cli_text",
  "abort_msg", "warn_msg", "inform_msg"
)

# The braced spans of one string, nesting-aware, `{{`/`}}` excluded.
template_spans <- function(s) {
  chars <- strsplit(s, "", fixed = TRUE)[[1L]]
  spans <- character()
  depth <- 0L
  start <- NA_integer_
  i <- 1L
  while (i <= length(chars)) {
    ch <- chars[[i]]
    if (depth == 0L && ch == "{" && i < length(chars) && chars[[i + 1L]] == "{") {
      i <- i + 2L
      next
    }
    if (depth > 0L && ch == "}" && i < length(chars) && chars[[i + 1L]] == "}") {
      i <- i + 2L
      next
    }
    if (ch == "{") {
      if (depth == 0L) start <- i + 1L
      depth <- depth + 1L
    } else if (ch == "}" && depth > 0L) {
      depth <- depth - 1L
      if (depth == 0L) spans <- c(spans, paste(chars[start:(i - 1L)], collapse = ""))
    }
    i <- i + 1L
  }
  spans
}

# The called name of a node, without a namespace prefix; "" for a computed head.
node_name <- function(e) {
  if (!is.call(e) || length(e) < 1L) {
    return("")
  }
  head <- e[[1L]]
  if (is.name(head)) {
    return(as.character(head))
  }
  if (is.call(head)) {
    op <- tryCatch(as.character(head[[1L]]), error = function(err) "")
    if (op %in% c("::", ":::")) {
      return(as.character(tryCatch(head[[3L]], error = function(err) "")))
    }
  }
  ""
}

# The bare name of a call head, or NA when the head is computed.  Three gates
# kept a byte-identical copy of this reader; a shared reader lives in the
# registry (ADR 0200, ZV289).
call_name <- function(call) {
  if (!is.call(call)) {
    return(NA_character_)
  }
  name <- node_name(call)
  if (nzchar(name)) name else NA_character_
}

# The template code one node carries: the parsed expressions of its braced
# spans, in argument order.
template_code <- function(e) {
  out <- list()
  if (is.call(e) && length(e) >= 1L && node_name(e) %in% template_heads) {
    for (a in as.list(e)[-1L]) {
      # `glue("...")`, `glue(..., .sep = )`: only a string constant is a
      # template; a variable's value is not visible to a static reader.
      strings <- if (is.character(a)) a else character()
      for (s in strings) {
        for (span in template_spans(s)) {
          parsed <- tryCatch(parse(text = span), error = function(err) NULL)
          for (p in parsed) out[[length(out) + 1L]] <- p
        }
      }
    }
  }
  out
}

# ---------------------------------------------------------------------------
#  The body walker the gates share
# ---------------------------------------------------------------------------
#  Every gate that judges code in R/ needs the same first step: each function
#  definition, named by its assignment path, with a nested definition as its
#  own unit.  It lives here so the gates cannot drift apart on what a unit is
#  (ZV222 reached `check-case` alone and left `check-casts`/`check-missing`
#  numbering a closure package-wide).
# ---------------------------------------------------------------------------

# Every function definition in a parsed file, named by its assignment path.
#
# A unit is the whole definition, not just its body: a default argument is
# evaluated on every call, before the body, so a rule written there runs
# (ZV258, ADR 0194).  `unit_code()` answers what the unit runs; a gate that
# judges the body alone asks `unit_bodies()` for it.
collect_units <- function(expr, prefix, out) {
  if (!is.call(expr)) {
    return(out)
  }
  head <- node_name(expr)
  if (identical(head, "function")) {
    unit <- if (nzchar(prefix)) prefix else "<anonymous>"
    if (!is.null(out[[unit]])) {
      # number a closure among its own siblings: a package-wide counter renames
      # every entry below it whenever a function is added anywhere (ZV222)
      n <- 2L
      while (!is.null(out[[paste0(unit, "#", n)]])) n <- n + 1L
      base <- sub("#[0-9]+$", "", unit)
      unit <- paste0(base, "#", n)
    }
    # single-bracket, list-wrapped: `out[[unit]] <- NULL` deletes the entry,
    # so a `function() NULL` helper was dropped from every gate's roster
    # (ZV256)
    out[unit] <- list(expr)
    return(collect_units(expr[[3L]], paste0(unit, "/"), out))
  }
  if (head %in% c("<-", "=") && length(expr) == 3L && identical(node_name(expr[[3L]]), "function")) {
    # an S3 method may name itself with a string: `"+.marker_plan" <- function`
    # is the same binding as the bare spelling, so the registry keeps its name
    # instead of filing it as `<anonymous>` (ZV264, ADR 0197)
    name <- if (is.name(expr[[2L]])) {
      as.character(expr[[2L]])
    } else if (is.character(expr[[2L]])) {
      expr[[2L]]
    } else {
      "<anonymous>"
    }
    return(collect_units(expr[[3L]], paste0(prefix, name), out))
  }
  for (i in seq_along(expr)) out <- collect_units(expr[[i]], prefix, out)
  out
}

# The registry answers "what is this unit called", so it is probed on every
# run: a binding may be bare, quoted, or may not name a unit at all (ZV264).
local({
  exprs <- parse(text = paste(
    "bare <- function(a) a",
    '"quoted" <- function(b) b',
    "held[[1L]] <- function(c) c",
    sep = "\n"
  ))
  out <- list()
  for (e in as.list(exprs)) out <- collect_units(e, "", out)
  stopifnot(setequal(names(out), c("bare", "quoted", "<anonymous>")))
})

# What one unit runs, in order: each formal's default, then the body.  A
# default is evaluated before the body on every call, so a body guard cannot
# cover one; reading them in this order keeps that true for the gates.
unit_code <- function(definition) {
  out <- list()
  formals <- definition[[2L]]
  for (i in seq_along(formals)) {
    # a formal with no default holds the empty symbol: read it straight from
    # the pairlist, since forcing it into a variable errors (ADR 0193)
    if (identical(formals[[i]], quote(expr = ))) next
    # list-wrapped single bracket: a `NULL` body would delete its entry (ZV256)
    out[length(out) + 1L] <- list(formals[[i]])
  }
  out[length(out) + 1L] <- list(definition[[3L]])
  out
}

# Every function definition in R/, as a named list of definitions.
r_definitions <- function(files = list.files("R", "\\.R$", full.names = TRUE)) {
  out <- list()
  for (file in files) {
    exprs <- tryCatch(parse(file), error = function(e) NULL)
    if (is.null(exprs)) next
    for (expr in as.list(exprs)) out <- collect_units(expr, "", out)
  }
  out
}

# The bodies alone, for a gate that judges what the body does.
unit_bodies <- function(definitions) {
  lapply(definitions, function(definition) definition[[3L]])
}

# Every function definition in R/, as a named list of bodies.
r_functions <- function(files = list.files("R", "\\.R$", full.names = TRUE)) {
  unit_bodies(r_definitions(files))
}
