#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-casts.R  --  every position cast is guarded or registered
# =============================================================================
#  A position read from a file, a user table or a pointer is not necessarily a
#  whole number: `as.integer()` truncates `10.9` to `10` and turns `-5` into a
#  plausible-looking start.  ZV96-ZV104 closed that hole one reader at a time;
#  the rule behind them is ADR 0068 and its siblings: judge a position by its
#  spelling before the cast.
#
#  This gate makes the roster checked, not remembered: a top-level function in
#  R/ that casts a position-like expression with `as.integer()`, `trunc()`,
#  `floor()`, `ceiling()` or `round()` must call a
#  guard *for that expression* first, or be registered in `dev/casts.yml` with
#  a reason.  A guard for `pos` does not bless a later `as.integer(start)`:
#  the unit-wide test it replaced let one checked argument hide an unchecked
#  neighbour (ZV110).  The scan is
#  deliberately narrow: only expressions that name `pos`, `POS`, `start`, `end`,
#  `offset`, `positions`, `pos_raw` or `stab_at` are position-like, and only the
#  guards below count.  A cast on an internal integer object still needs an
#  entry, so the ledger says why it cannot receive a fraction.
#
#  A base-pair or copy *threshold* is the same question: `as.numeric()` let
#  `min_band_gap = 20.9` narrow the arms floor and `NA` reach a base R `if`
#  with a message naming no argument (ADR 0081).  A direct cast of an argument
#  named `min_*`/`max_*` is therefore a cast of the same kind; a threshold
#  merely mentioned inside a comparison casts the comparison's logical result,
#  not the threshold, and is not reported.
#
#  Fails when:
#    - an unguarded cast has no ledger entry        (new unguarded cast)
#    - a ledger entry no longer has a cast          (stale justification)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-casts.R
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

# The names a position can be spelled with.  `start`/`end` are included: an
# interval bound comes from a file or a caller's table exactly like `pos`
# (ZV106), and the earlier exclusion hid `normalise_features()`.  A cast on an
# internal interval is registered, not exempted.  `bp` is the spelling a
# locus dossier uses (ZV151); it is a position, never a raw length, when it is
# cast to integer from a record.
position_name <- c(
  "pos", "POS", "pos_raw", "positions", "stab_at", "start", "end",
  # the dossier reads `bp`, and keeps the raw value next to its cast (ZV151)
  "bp", "bp_raw", "abd_raw",
  # a restriction enzyme's `cut` is the top-strand offset of the cut from the
  # site's first base, read from a caller's table (ADR 0120)
  "cut"
)

# A count of base pairs or copies carries the same whole-in-its-spelling rule
# when it gates a design (ADR 0081).
threshold_name <- "^(min|max)_"

# A guard refuses or normalises a position; it does not merely report one.
guard_primitive <- c(
  "bad_position", "check_target_pos", "check_depth_pos", "check_coord",
  "check_scan_radius", "check_nucleotide_length", "is_whole_number",
  "check_base_pairs", "check_worker_count"
)

# The heads that round or truncate a position value itself.  `trunc()` is
# `as.integer()` under another name, and `floor()`/`ceiling()`/`round()` change
# a fractional position as silently: a guard is owed to all of them (ZV238).
# They are matched on the position *value*, not on an arithmetic expression
# that mentions one: `round(bp / 1e6 * n)` is an estimate in seconds, not a
# position, and no spelling tells the two apart.
rounding_primitive <- c("trunc", "floor", "ceiling", "round")

# The called name without a namespace prefix, or NA for a computed head.
call_name <- function(call) {
  if (!is.call(call)) {
    return(NA_character_)
  }
  name <- node_name(call)
  if (nzchar(name)) name else NA_character_
}

# TRUE when the expression names a position, directly or through `$`/`[[`.
mentions_position <- function(e) {
  if (is.name(e)) {
    return(as.character(e) %in% position_name)
  }
  if (!is.call(e)) {
    return(FALSE)
  }
  head <- call_name(e)
  if (head %in% c("$", "[[") && length(e) >= 3L) {
    tag <- tryCatch(e[[3L]], error = function(err) NULL)
    if (is.name(tag) && nzchar(as.character(tag)) && as.character(tag) %in% position_name) {
      return(TRUE)
    }
    if (is.character(tag) && any(tag %in% position_name)) {
      return(TRUE)
    }
  }
  for (i in seq_along(e)) {
    if (mentions_position(e[[i]])) {
      return(TRUE)
    }
  }
  FALSE
}

# TRUE when the expression *is* a position (a name, or a `$`/`[[` of one),
# rather than an arithmetic expression that merely mentions one.
position_value <- function(e) {
  if (is.name(e)) {
    return(as.character(e) %in% position_name)
  }
  if (!is.call(e)) {
    return(FALSE)
  }
  head <- call_name(e)
  if (!head %in% c("$", "[[") || length(e) < 3L) {
    return(FALSE)
  }
  tag <- tryCatch(e[[3L]], error = function(err) NULL)
  if (is.name(tag)) {
    return(nzchar(as.character(tag)) && as.character(tag) %in% position_name)
  }
  is.character(tag) && any(tag %in% position_name)
}

# TRUE when the expression *is* a threshold name (or a `$`/`[[` of one).
# A threshold nested inside a comparison is not a cast of the threshold: the
# value cast there is the comparison's logical result.
directly_names_threshold <- function(e) {
  if (is.name(e)) {
    return(grepl(threshold_name, as.character(e)))
  }
  if (!is.call(e)) {
    return(FALSE)
  }
  head <- call_name(e)
  if (head %in% c("$", "[[") && length(e) >= 3L) {
    tag <- tryCatch(e[[3L]], error = function(err) NULL)
    if (is.name(tag)) {
      return(grepl(threshold_name, as.character(tag)))
    }
    if (is.character(tag)) {
      return(any(grepl(threshold_name, tag)))
    }
  }
  FALSE
}

# Cast and guard calls in one unit, in body order, not descending into a
# nested definition: that definition is its own unit and needs its own guard.
scan_calls <- function(expr, found = list()) {
  if (!is.call(expr)) {
    return(found)
  }
  name <- call_name(expr)
  if (!is.na(name) && name %in% guard_primitive) {
    found <- c(found, list(guard_call(expr, name)))
  }
  position_cast <- (identical(name, "as.integer") && length(expr) >= 2L &&
    mentions_position(expr[[2L]])) ||
    (name %in% rounding_primitive && length(expr) >= 2L &&
      position_value(expr[[2L]]))
  threshold_cast <- name %in% c("as.integer", "as.numeric", "as.double") &&
    length(expr) == 2L && directly_names_threshold(expr[[2L]])
  if (position_cast || threshold_cast) {
    found <- c(found, list(list(kind = "cast", name = name, arg = deparse_text(expr[[2L]]))))
  }
  if (identical(name, "function")) {
    return(found)
  }
  # A template's braced spans are code the evaluator runs, invisible to the
  # tree above (ADR 0188).
  template <- template_code(expr)
  for (code in template) found <- scan_calls(code, found)
  for (i in seq_along(expr)) found <- scan_calls(expr[[i]], found)
  found
}

deparse_text <- function(e) paste(deparse(e), collapse = "")

# One guard call: the expressions it judges and the labels it names them by.
# `check_base_pairs(min_gap, "min_gap")` judges `min_gap` twice: as a value and
# as the name in its message, so both spellings cover a later cast.
guard_call <- function(expr, name) {
  args <- as.list(expr)[-1L]
  labels <- vapply(
    args,
    function(a) if (is.character(a) && length(a) == 1L && !is.na(a)) a else NA_character_,
    character(1)
  )
  list(
    kind = "guard", name = name,
    args = vapply(args, deparse_text, character(1)),
    labels = labels[!is.na(labels)]
  )
}

# TRUE when one guard judged the expression a cast reads.  The guard's
# expression must match the cast's text (the same value), its message label
# must name it, or the cast must index a vector the guard judged whole
# (`d$POS[idx]` after `bad_position(d$POS)`).
guard_covers <- function(guard, cast_arg) {
  if (identical(guard$kind, "cast")) {
    return(FALSE)
  }
  any(guard$args == cast_arg) ||
    any(guard$labels == cast_arg) ||
    any(startsWith(cast_arg, paste0(guard$args, "[")))
}

scan_casts <- function(units) {
  out <- list()
  for (symbol in names(units)) {
    calls <- list()
    for (code in unit_code(units[[symbol]])) calls <- c(calls, scan_calls(code))
    kinds <- vapply(calls, `[[`, character(1), "kind")
    if (!"cast" %in% kinds) next
    cast_at <- which(kinds == "cast")
    guarded <- vapply(
      cast_at,
      function(i) {
        before <- calls[seq_len(i - 1L)]
        any(vapply(before, guard_covers, logical(1), cast_arg = calls[[i]]$arg))
      },
      logical(1)
    )
    out[[symbol]] <- list(casts = length(cast_at), guarded = all(guarded))
  }
  out
}

cast_registry <- function() {
  yaml::read_yaml("dev/casts.yml")$entries %||% list()
}

check_casts <- function(registry, hits) {
  problems <- character()
  symbols <- vapply(registry, `[[`, character(1), "symbol")
  reason <- vapply(registry, function(e) e$reason %||% "", character(1))
  no_reason <- symbols[!nzchar(reason)]
  if (length(no_reason)) {
    problems <- c(problems, paste0("cast entry without a reason: ", no_reason))
  }
  unguarded <- names(hits)[!vapply(hits, `[[`, logical(1), "guarded")]
  unregistered <- setdiff(unguarded, symbols)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0("unguarded position/threshold cast (guard it, or add to dev/casts.yml): ", unregistered)
    )
  }
  stale <- setdiff(symbols, unguarded)
  if (length(stale)) {
    problems <- c(
      problems,
      paste0("dev/casts.yml is stale (the symbol no longer casts unguarded): ", stale)
    )
  }
  problems
}

self_test <- function() {
  bodies <- c(
    unguarded = "function(x) as.integer(x$pos)",
    threshold = "function(x) as.numeric(x$min_gap)",
    threshold_guarded = "function(x) { check_base_pairs(x$min_gap, \"min_gap\"); as.numeric(x$min_gap) }",
    thermophilic = "function(x) as.numeric(x$as_tm)",
    unguarded_interval = "function(x) as.integer(x$start)",
    unguarded_bp = "function(x) as.integer(x$bp)",
    unguarded_bp_raw = "function(x) as.integer(x$bp_raw)",
    fractional = "function(x) as.integer(x$pos + 0.5)",
    guarded = "function(x) { bad_position(x$pos); as.integer(x$pos) }",
    guarded_interval = "function(x) { bad_position(x$end); as.integer(x$end) }",
    guarded_index = "function(x) { bad_position(x$POS); as.integer(x$POS[idx]) }",
    cross_guard = "function(x) { bad_position(x$pos); as.integer(x$start) }",
    late = "function(x) { as.integer(x$pos); check_target_pos(x$pos) }",
    integer_internal = "function(x) as.integer(x$n)",
    labelled = "function(x) as.integer(x$count)",
    strings = "function(x) paste0(\"as.integer(x$pos)\")",
    truncated = "function(x) trunc(x$pos)",
    floored = "function(x) floor(x$start)",
    ceilinged = "function(x) ceiling(x$end)",
    rounded = "function(x) round(x$pos)",
    rounded_fraction = "function(x) round(x$pos, 0L)",
    rounded_guarded = "function(x) { bad_position(x$pos); round(x$pos) }",
    rounded_tm = "function(x) round(x$tm, 2L)",
    rounded_derived = "function(x) round(x$bp / 1e6 * 2)",
    templated = "function(x) glue::glue(\"pos is {as.integer(x$pos)}\")",
    templated_guarded = "function(x) { bad_position(x$pos); glue::glue(\"pos is {as.integer(x$pos)}\") }",
    template_literal = "function(x) glue::glue(\"literal as.integer(x$pos)\")",
    template_doubled = "function(x) glue::glue(\"{{as.integer(x$pos)}}\")",
    template_other_head = "function(x) paste0(\"{as.integer(x$pos)}\")",
    # a default argument runs on every call, before the body (ZV258)
    default_cast = "function(pos = as.integer(x$pos)) pos",
    default_after_guard = "function(pos = as.integer(x$pos)) { bad_position(x$pos); pos }",
    default_guarded = "function(chk = bad_position(x$pos), pos = as.integer(x$pos)) pos"
  )
  exprs <- Map(
    function(name, text) parse(text = paste0(name, " <- ", text))[[1L]],
    names(bodies), bodies
  )
  units <- list()
  for (expr in exprs) units <- collect_units(expr, "", units)
  hits <- scan_casts(units)
  empty <- check_casts(list(), hits)
  expected <- paste0(
    "unguarded position/threshold cast (guard it, or add to dev/casts.yml): ",
    c(
      "cross_guard", "fractional", "late", "threshold", "unguarded",
      "unguarded_interval", "unguarded_bp", "unguarded_bp_raw",
      "truncated", "floored", "ceilinged", "rounded", "rounded_fraction",
      "templated", "default_cast", "default_after_guard"
    )
  )
  if (!identical(sort(empty), sort(expected))) {
    stop(sprintf(
      "self-test: an unguarded position cast was not caught (got: %s)",
      paste(sort(empty), collapse = ", ")
    ))
  }
  if (any(c("integer_internal", "labelled", "strings", "thermophilic", "rounded_tm", "rounded_derived") %in% names(hits))) {
    stop("self-test: a non-position/non-threshold cast was reported")
  }
  if (any(c("template_literal", "template_doubled", "template_other_head") %in% names(hits))) {
    stop("self-test: text outside a template span was read as code")
  }
  if (!isTRUE(hits[["templated_guarded"]]$guarded)) {
    stop("self-test: a guard did not cover a cast inside a template")
  }
  if (!isTRUE(hits[["guarded_index"]]$guarded)) {
    stop("self-test: a guard on the indexed vector did not cover its cast")
  }
  if (!isTRUE(hits[["rounded_guarded"]]$guarded)) {
    stop("self-test: a guard did not cover a rounded position")
  }
  if (!isTRUE(hits[["threshold_guarded"]]$guarded)) {
    stop("self-test: a guarded threshold cast was reported as unguarded")
  }
  if (!isTRUE(hits[["default_guarded"]]$guarded)) {
    stop("self-test: an earlier default's guard did not cover a later default's cast")
  }
  ok <- check_casts(
    list(
      list(symbol = "cross_guard", reason = "self-test"),
      list(symbol = "unguarded", reason = "self-test"),
      list(symbol = "unguarded_interval", reason = "self-test"),
      list(symbol = "unguarded_bp", reason = "self-test"),
      list(symbol = "unguarded_bp_raw", reason = "self-test"),
      list(symbol = "fractional", reason = "self-test"),
      list(symbol = "late", reason = "self-test"),
      list(symbol = "threshold", reason = "self-test"),
      list(symbol = "truncated", reason = "self-test"),
      list(symbol = "floored", reason = "self-test"),
      list(symbol = "ceilinged", reason = "self-test"),
      list(symbol = "rounded", reason = "self-test"),
      list(symbol = "rounded_fraction", reason = "self-test"),
      list(symbol = "templated", reason = "self-test"),
      list(symbol = "default_cast", reason = "self-test"),
      list(symbol = "default_after_guard", reason = "self-test")
    ),
    hits
  )
  if (length(ok)) {
    stop("self-test: a guarded body or a registered cast was flagged")
  }
  invisible(TRUE)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

self_test()
hits <- scan_casts(r_definitions())
registry <- cast_registry()
problems <- check_casts(registry, hits)

if (length(problems)) {
  cat("cast gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(hits), " position/threshold cast(s), ",
  sum(vapply(hits, `[[`, logical(1), "guarded")), " guarded in place, ",
  length(registry), " registered with a reason; self-test passed\n",
  sep = ""
)
