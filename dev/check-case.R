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
#      upper-case character class over `ACGTN` and is not `fixed = TRUE`; a
#      class names the set in any order (`[ATGC]`), and `ignore.case = TRUE`
#      is a fold, so such a call is not a case-sensitive predicate (ZV237);
#    - `%in%`, `match()`, `setequal()` whose table is a literal `c()` of single
#      upper-case `ACGTN` letters, or a name assigned that set in the same body
#      or at package level (`BASES <- c("A","C","G","T")`, ZV217); the set may
#      sit on either side, and a named argument after it (`nomatch =`) does not
#      hide the call (ZV237);
#    - `setdiff()`/`union()`/`intersect()` with such a set on either side;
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

source("dev/template-code.R")

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ledger gate would judge nothing")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

base_letters <- c("A", "C", "G", "T", "N")

# The bare name of a call head: `min`, `base::min` and `dplyr::first` all
# resolve to their last component.
call_name <- function(call) {
  if (!is.call(call)) {
    return(NA_character_)
  }
  name <- node_name(call)
  if (nzchar(name)) name else NA_character_
}

# The name an assignment binds: a bare symbol or a quoted string, else "".
bound_name <- function(lhs) {
  if (is.name(lhs)) {
    return(as.character(lhs))
  }
  if (is.character(lhs) && length(lhs) == 1L) {
    return(lhs)
  }
  ""
}

# A character literal as written, or NA.
literal_chr <- function(expr) {
  if (is.character(expr) && length(expr) == 1L) expr else NA_character_
}

# The literal `c()` a base set is written as, or NULL. A bare name resolves to
# the set it was assigned in the same body or at package level (ZV217).
literal_base_set <- function(expr, constants = list()) {
  if (is.name(expr)) {
    name <- as.character(expr)
    return(if (name %in% names(constants)) constants[[name]] else NULL)
  }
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

# One character class names the whole base set, whatever order it was written
# in: `[ACGT]`, `[ATGC]` and `[^GCATN]` ask the same question (ZV237).
class_names_base_set <- function(cls) {
  body <- sub("^\\[", "", sub("\\]$", "", cls))
  body <- sub("^\\^", "", body)
  if (!nzchar(body)) {
    return(FALSE)
  }
  letters <- unique(strsplit(body, "", fixed = TRUE)[[1L]])
  all(c("A", "C", "G", "T") %in% letters) && all(letters %in% base_letters)
}

# A regex pattern that tests an upper-case base class, in any letter order and
# with no lower-case letter.
is_case_pattern <- function(pattern) {
  if (is.na(pattern) || grepl("[a-z]", pattern)) {
    return(FALSE)
  }
  classes <- regmatches(pattern, gregexpr("\\[[^]]*\\]", pattern))[[1L]]
  any(vapply(classes, class_names_base_set, logical(1)))
}

# A named flag written true, in its long or short spelling (`TRUE`, `T`).
flag_true <- function(expr, flag) {
  args <- tryCatch(as.list(expr)[-1L], error = function(e) list())
  named <- names(args)
  if (is.null(named) || !flag %in% named) {
    return(FALSE)
  }
  value <- args[[which(named == flag)[[1L]]]]
  identical(value, TRUE) || identical(value, quote(T))
}

# `fixed = TRUE` makes the pattern a literal, not a base class; `fixed = T` is
# the same flag (ZV237).
is_fixed <- function(expr) flag_true(expr, "fixed")

# `ignore.case = TRUE` folds the case of the subject, so the call is already a
# case-insensitive predicate and there is nothing to register (ZV237).
ignores_case <- function(expr) flag_true(expr, "ignore.case")

# The name of the base predicate in one call, or NA.
base_call <- function(expr, constants = list()) {
  name <- call_name(expr)
  if (is.na(name)) {
    return(NA_character_)
  }
  args <- tryCatch(as.list(expr)[-1L], error = function(e) list())
  if (name %in% c("grepl", "gsub", "sub", "gregexpr", "regexpr")) {
    if (!length(args) || is_fixed(expr) || ignores_case(expr)) {
      return(NA_character_)
    }
    if (is_case_pattern(literal_chr(args[[1L]]))) {
      return(name)
    }
  }
  # the set may be written on either side: `c("A","C","G","T") %in% x` asks
  # which canonical bases occur in `x`, and a lower-case `x` answers differently
  if (name == "%in%" && length(args) == 2L &&
    any(vapply(args, function(a) !is.null(literal_base_set(a, constants)), logical(1)))) {
    return(name)
  }
  # `match()` takes named arguments after the table (`nomatch = 0L`); they do
  # not change which value is compared against the set (ZV237)
  if (name %in% c("match", "setequal") && length(args) >= 2L &&
    any(vapply(args[1:2], function(a) !is.null(literal_base_set(a, constants)), logical(1)))) {
    return(name)
  }
  # a set operation compares a base against a set on either side: `setdiff()`
  # names the set first, `union()`/`intersect()` are symmetric (ZV217)
  if (name %in% c("setdiff", "union", "intersect") && length(args) == 2L &&
    any(vapply(args, function(a) !is.null(literal_base_set(a, constants)), logical(1)))) {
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

# Base sets named rather than spelled at the call site (ZV217): a top-level
# `BASES <- c("A", "C", "G", "T")` in R/ and a body-local assignment both count.
# A quoted name is the same binding (`"BASES" <- ...` assigns `BASES`), so the
# reader asks for the bound name, not for a bare symbol (ZV282, ADR 0213).
base_constants <- function(expr, constants = list()) {
  if (!is.call(expr)) {
    return(constants)
  }
  if (identical(call_name(expr), "<-") && length(expr) == 3L && bound_name(expr[[2L]]) != "") {
    set <- literal_base_set(expr[[3L]])
    if (!is.null(set)) constants[[bound_name(expr[[2L]])]] <- set
  }
  for (i in seq_along(expr)) constants <- base_constants(expr[[i]], constants)
  constants
}

# Base predicates in body order; a nested definition is its own unit.
scan_predicates <- function(expr, constants = list(), found = character()) {
  if (!is.call(expr)) {
    return(found)
  }
  if (identical(call_name(expr), "function")) {
    return(found)
  }
  hit <- base_call(expr, constants)
  if (!is.na(hit)) {
    found <- c(found, hit)
  }
  # A template's braced spans are code the evaluator runs (ADR 0190).
  for (code in template_code(expr)) found <- scan_predicates(code, constants, found)
  for (i in seq_along(expr)) found <- scan_predicates(expr[[i]], constants, found)
  found
}

scan_case <- function(units, constants = list()) {
  out <- list()
  for (symbol in names(units)) {
    codes <- unit_code(units[[symbol]])
    # a fold anywhere in the unit (a default included) answers a set predicate
    if (any(vapply(codes, folds_case, logical(1)))) {
      next
    }
    body <- codes[[length(codes)]]
    local <- base_constants(body)
    consts <- constants
    if (length(local)) consts[names(local)] <- local
    hits <- character()
    for (code in codes) hits <- scan_predicates(code, consts, hits)
    if (length(hits)) out[[symbol]] <- unique(hits)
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
    grepl_reordered = "function(x) grepl(\"^[ATGC]+$\", x)",
    grepl_negated_class = "function(x) grepl(\"[^GCATN]\", x)",
    both_cases = "function(x) grepl(\"^[ACGTacgt]+$\", x)",
    fixed_literal = "function(x) grepl(\"non-ACGT\", x, fixed = TRUE)",
    fixed_short = "function(x) grepl(\"non-ACGT\", x, fixed = T)",
    ignore_case = "function(x) grepl(\"^[ACGT]+$\", x, ignore.case = TRUE)",
    in_set = "function(x) x %in% c(\"A\", \"C\", \"G\", \"T\")",
    in_set_left = "function(x) c(\"A\", \"C\", \"G\", \"T\") %in% x",
    in_set_partial = "function(x) c(\"A\", \"C\") %in% x",
    match_set = "function(x) match(x, c(\"A\", \"T\"))",
    match_nomatch = "function(x) match(x, c(\"A\", \"C\", \"G\", \"T\"), nomatch = 0L)",
    match_set_left = "function(x) match(c(\"A\", \"C\", \"G\", \"T\"), x)",
    chartr_upper = "function(x) chartr(\"ACGT\", \"TGCA\", x)",
    folded = "function(x) grepl(\"^[ACGT]+$\", toupper(x))",
    folded_early = "function(x) { x <- toupper(x); x %in% c(\"A\", \"C\", \"G\", \"T\") }",
    not_a_base = "function(x) x %in% c(\"foo\", \"bar\")",
    const_local = "function(x) { bases <- c(\"A\", \"C\", \"G\", \"T\"); x %in% bases }",
    const_quoted_local = "function(x) { \"LOCAL\" <- c(\"A\", \"C\", \"G\", \"T\"); x %in% LOCAL }",
    const_not_base = "function(x) { y <- c(\"foo\"); x %in% y }",
    const_package = "function(x) match(x, BASES)",
    set_op = "function(x) setdiff(c(\"A\", \"C\", \"G\", \"T\"), x)",
    set_op_names = "function(x) union(BASES, x)",
    set_op_other = "function(x) setdiff(x, y)",
    strings = "function(x) paste0(\"grepl('ACGT', x)\")",
    nested = "function(x) { inner <- function(y) grepl(\"[^ACGT]\", y); inner(x) }",
    templated = "function(x) glue::glue(\"bases: {x %in% c('A', 'C', 'G', 'T')}\")",
    template_literal = "function(x) glue::glue(\"x %in% c('A', 'C', 'G', 'T')\")",
    template_doubled = "function(x) glue::glue(\"{{x %in% c('A', 'C', 'G', 'T')}}\")",
    # a default argument runs on every call (ZV258)
    default_predicate = "function(kind = grepl(\"^[ACGT]+$\", x)) kind",
    default_folded = "function(kind = grepl(\"^[ACGT]+$\", toupper(x))) kind"
  )
  exprs <- Map(
    function(name, text) parse(text = paste0(name, " <- ", text))[[1L]],
    names(bodies), bodies
  )
  units <- list()
  for (expr in exprs) units <- collect_units(expr, "", units)
  hits <- scan_case(units, list(BASES = c("A", "C", "G", "T")))
  expected <- c(
    "chartr_upper", "const_local", "const_package", "const_quoted_local", "grepl_anchored", "grepl_class",
    "grepl_negated_class", "grepl_reordered", "in_set", "in_set_left", "in_set_partial",
    "match_nomatch", "match_set", "match_set_left", "nested/inner", "set_op", "set_op_names",
    "templated", "default_predicate"
  )
  if (!identical(sort(names(hits)), sort(expected))) {
    stop(sprintf(
      "self-test: a case-sensitive base predicate was not caught (got: %s)",
      paste(sort(names(hits)), collapse = ", ")
    ))
  }
  if (any(c(
    "both_cases", "const_not_base", "fixed_literal", "fixed_short", "folded",
    "folded_early", "ignore_case", "not_a_base", "set_op_other", "strings",
    "template_literal", "template_doubled", "default_folded"
  ) %in% names(hits))) {
    stop("self-test: a non-predicate or a folded body was reported")
  }
  if (!identical(hits[["in_set"]], "%in%") || !identical(hits[["chartr_upper"]], "chartr")) {
    stop("self-test: a detected predicate does not name its call")
  }
  if (!identical(hits[["in_set_left"]], "%in%") || !identical(hits[["match_nomatch"]], "match")) {
    stop("self-test: a set on the left or a named argument hid the predicate")
  }
  if (!identical(hits[["const_package"]], "match") || !identical(hits[["set_op"]], "setdiff")) {
    stop("self-test: a constant set or a set operation does not name its call")
  }
  # A quoted binding binds the same name; both readers must see it (ZV282).
  quoted_file <- tempfile(fileext = ".R")
  writeLines('"FILE_BASES" <- c("A", "C", "G", "T")', quoted_file)
  read_sets <- r_constants(quoted_file)
  unlink(quoted_file)
  if (!identical(read_sets[["FILE_BASES"]], c("A", "C", "G", "T"))) {
    stop("self-test: a quoted package-level base set was not read")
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

# Package-level base sets, e.g. `BASES <- c("A", "C", "G", "T")` in
# `R/marker_qc.R`; a name assigned inside a body is resolved per body instead.
r_constants <- function(files = list.files("R", "\\.R$", full.names = TRUE)) {
  out <- list()
  for (file in files) {
    exprs <- tryCatch(parse(file), error = function(e) NULL)
    if (is.null(exprs)) next
    for (expr in as.list(exprs)) {
      if (!is.call(expr) || !identical(call_name(expr), "<-") || length(expr) != 3L ||
        !nzchar(bound_name(expr[[2L]]))) {
        next
      }
      set <- literal_base_set(expr[[3L]])
      if (!is.null(set)) out[[bound_name(expr[[2L]])]] <- set
    }
  }
  out
}

self_test()
files <- list.files("R", "\\.R$", full.names = TRUE)
hits <- scan_case(r_definitions(files), r_constants(files))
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
