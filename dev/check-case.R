#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-case.R  --  a base predicate folds case, or is registered
# =============================================================================
#  ADR 0160 and ZV215 closed one member of the family by hand: a reader in the
#  plot layer compared lower-case bases literally, so `A` and `a` were different
#  bases.  The mechanism is always the same: a predicate written against the
#  literal `ACGT` is case-sensitive, and a caller that spells a base in lower
#  case gets the opposite answer.
#
#  This gate makes the roster checked, not remembered: a top-level function in
#  R/ that tests a base against an upper-case literal set must either fold case
#  in the same body (`toupper()`, `tolower()`, `str_to_upper()`,
#  `str_to_lower()`, `casefold()`), or be registered in `dev/case.yml` with a
#  reason.  The ledger says why the input cannot be lower case, or why a
#  case-sensitive answer is the safe direction.
#
#  The scan is syntactic and narrow, by design:
#    - `grepl()`/`gsub()`/`sub()`/`gregexpr()`/`regexpr()` whose pattern is an
#      upper-case character class over `ACGTN` and is not `fixed = TRUE`;
#    - `%in%`, `match()`, `setequal()` whose table is a literal `c()` of single
#      upper-case `ACGTN` letters;
#    - `chartr()` whose `from` has no lower-case letter and names a base.
#  A pattern that already spells both cases (`[ACGTacgt]`) is not a hit.
#
#  Fails when:
#    - a case-sensitive base predicate has no ledger entry (new silent fold)
#    - a ledger entry no longer has a site        (stale justification)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-case.R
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

base_letters <- c("A", "C", "G", "T", "N")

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

# A character literal as written, or NA.
literal_chr <- function(expr) {
  if (is.character(expr) && length(expr) == 1L) expr else NA_character_
}

# The literal `c()` a base set is written as, or NULL.
literal_base_set <- function(expr) {
  if (!is.call(expr) || !identical(call_name(expr), "c") || length(expr) < 2L) {
    return(NULL)
  }
  parts <- tryCatch(as.list(expr)[-1L], error = function(e) NULL)
  if (is.null(parts) || !length(parts)) {
    return(NULL)
  }
  values <- vapply(parts, literal_chr, character(1))
  if (anyNA(values)) {
    return(NULL)
  }
  if (all(nchar(values) == 1L) && all(values %in% base_letters)) values else NULL
}

# A regex pattern that tests an upper-case base class: contains `ACGT` and no
# lower-case letter.
is_case_pattern <- function(pattern) {
  if (is.na(pattern)) {
    return(FALSE)
  }
  grepl("ACGT", pattern, fixed = TRUE) && !grepl("[a-z]", pattern)
}

# `fixed = TRUE` makes the pattern a literal, not a base class.
is_fixed <- function(expr) {
  args <- tryCatch(as.list(expr)[-1L], error = function(e) list())
  named <- names(args)
  if (is.null(named) || !"fixed" %in% named) {
    return(FALSE)
  }
  identical(args[[which(named == "fixed")[[1L]]]], TRUE)
}

# The name of the base predicate in one call, or NA.
base_call <- function(expr) {
  name <- call_name(expr)
  if (is.na(name)) {
    return(NA_character_)
  }
  args <- tryCatch(as.list(expr)[-1L], error = function(e) list())
  if (name %in% c("grepl", "gsub", "sub", "gregexpr", "regexpr")) {
    if (!length(args) || is_fixed(expr)) {
      return(NA_character_)
    }
    if (is_case_pattern(literal_chr(args[[1L]]))) {
      return(name)
    }
  }
  if (name == "%in%" && length(args) == 2L && !is.null(literal_base_set(args[[2L]]))) {
    return(name)
  }
  if (name %in% c("match", "setequal") && length(args) == 2L && !is.null(literal_base_set(args[[2L]]))) {
    return(name)
  }
  if (name == "chartr" && length(args) == 3L) {
    from <- literal_chr(args[[1L]])
    if (!is.na(from) && !grepl("[a-z]", from) && grepl("[ACGT]", from)) {
      return(name)
    }
  }
  NA_character_
}

# A case fold in the same body counts as the fix (ADR 0160).
folds_case <- function(expr) {
  if (!is.call(expr)) {
    return(FALSE)
  }
  if (call_name(expr) %in% c("toupper", "tolower", "str_to_upper", "str_to_lower", "casefold")) {
    return(TRUE)
  }
  any(vapply(as.list(expr)[-1L], folds_case, logical(1)))
}

# Base predicates in body order; a nested definition is its own unit.
scan_predicates <- function(expr, found = character()) {
  if (!is.call(expr)) {
    return(found)
  }
  if (identical(call_name(expr), "function")) {
    return(found)
  }
  hit <- base_call(expr)
  if (!is.na(hit)) {
    found <- c(found, hit)
  }
  for (i in seq_along(expr)) found <- scan_predicates(expr[[i]], found)
  found
}

scan_case <- function(bodies) {
  out <- list()
  for (symbol in names(bodies)) {
    body <- bodies[[symbol]]
    if (folds_case(body)) {
      next
    }
    hits <- scan_predicates(body)
    if (length(hits)) out[[symbol]] <- hits
  }
  out
}

case_registry <- function() {
  yaml::read_yaml("dev/case.yml")$entries %||% list()
}

check_case <- function(registry, hits) {
  problems <- character()
  symbols <- vapply(registry, `[[`, character(1), "symbol")
  reason <- vapply(registry, function(e) e$reason %||% "", character(1))
  no_reason <- symbols[!nzchar(reason)]
  if (length(no_reason)) {
    problems <- c(problems, paste0("case entry without a reason: ", no_reason))
  }
  unregistered <- setdiff(names(hits), symbols)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0(
        "case-sensitive base predicate (fold case, or add to dev/case.yml): ",
        unregistered
      )
    )
  }
  stale <- setdiff(symbols, names(hits))
  if (length(stale)) {
    problems <- c(
      problems,
      paste0("dev/case.yml is stale (the symbol no longer tests a base): ", stale)
    )
  }
  problems
}

self_test <- function() {
  bodies <- c(
    grepl_class = "function(x) grepl(\"[^ACGT]\", x)",
    grepl_anchored = "function(x) grepl(\"^[ACGT]+$\", x)",
    both_cases = "function(x) grepl(\"^[ACGTacgt]+$\", x)",
    fixed_literal = "function(x) grepl(\"non-ACGT\", x, fixed = TRUE)",
    in_set = "function(x) x %in% c(\"A\", \"C\", \"G\", \"T\")",
    match_set = "function(x) match(x, c(\"A\", \"T\"))",
    chartr_upper = "function(x) chartr(\"ACGT\", \"TGCA\", x)",
    folded = "function(x) grepl(\"^[ACGT]+$\", toupper(x))",
    folded_early = "function(x) { x <- toupper(x); x %in% c(\"A\", \"C\", \"G\", \"T\") }",
    not_a_base = "function(x) x %in% c(\"foo\", \"bar\")",
    strings = "function(x) paste0(\"grepl('ACGT', x)\")",
    nested = "function(x) { inner <- function(y) grepl(\"[^ACGT]\", y); inner(x) }"
  )
  exprs <- Map(
    function(name, text) parse(text = paste0(name, " <- ", text))[[1L]],
    names(bodies), bodies
  )
  units <- list()
  for (expr in exprs) units <- collect_units(expr, "", units)
  hits <- scan_case(units)
  expected <- c("chartr_upper", "grepl_anchored", "grepl_class", "in_set", "match_set", "nested/inner")
  if (!identical(sort(names(hits)), sort(expected))) {
    stop(sprintf(
      "self-test: a case-sensitive base predicate was not caught (got: %s)",
      paste(sort(names(hits)), collapse = ", ")
    ))
  }
  if (any(c("both_cases", "fixed_literal", "folded", "folded_early", "not_a_base", "strings") %in% names(hits))) {
    stop("self-test: a non-predicate or a folded body was reported")
  }
  if (!identical(hits[["in_set"]], "%in%") || !identical(hits[["chartr_upper"]], "chartr")) {
    stop("self-test: a detected predicate does not name its call")
  }
  ok <- check_case(
    lapply(names(hits), function(s) list(symbol = s, reason = "self-test")),
    hits
  )
  if (length(ok)) {
    stop("self-test: a registered predicate was flagged")
  }
  stale <- check_case(list(list(symbol = "folded", reason = "self-test")), hits)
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
hits <- scan_case(r_functions())
registry <- case_registry()
problems <- check_case(registry, hits)

if (length(problems)) {
  cat("case gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(hits), " function(s) test a base case-sensitively in ",
  sum(lengths(hits)), " predicate(s), ", length(registry),
  " registered with a reason; self-test passed\n",
  sep = ""
)
