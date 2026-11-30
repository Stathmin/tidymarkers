#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-dead.R  --  a top-level helper no body names is registered or gone
# =============================================================================
#  ADR 0106 removed an argument no body reads.  The same rule applies one level
#  up: a function no body calls is not internal API either, it is a copy that
#  drifts.  Five members were removed or registered in ZV224: `two_pass()` (the
#  rule lives in the designers) and `failure_columns()` (the schema lives in
#  `failure_empty()`) were removed, while `poisson_lambda()` (the documented
#  inverse dPCR law) and the two RPA anchor readers stay as test oracles with a
#  reason.
#
#  This gate makes the roster checked, not remembered: a top-level function in
#  R/ that no other line of R/ names must be registered in `dev/dead.yml` with
#  a reason, or be removed.
#
#  Skipped in the script, because the language or the registry names them:
#    - an exported name (NAMESPACE `export()`): it is API the caller names;
#    - a name containing `.` (S3/vctrs dispatch: `print.marker_panel`,
#      `as_marker_solved.default`);
#    - a name matched by a regular-expression literal in R/ (a registry that
#      discovers functions by prefix, e.g. `"^scheme_def_"`).
#
#  The definitions come from the shared unit registry (`dev/template-code.R`),
#  so a quoted name, a definition split after `<-` and `name = function` are all
#  units; the callers are counted textually over R/, like the other rosters.  A
#  call built by `do.call()`/`get()` from a string that is neither a literal nor
#  a `paste0()` of literals is outside it; a helper reached only from tests is a
#  hit, because tests are not a caller.  A mention inside a comment is not a
#  caller either: the prose "see `orphan()`" names nothing the code runs (ADR
#  0172).  String literals still count, because `get("name")` is a call the tree
#  does make.
#
#  Fails when:
#    - an uncalled helper has no ledger entry             (new dead function)
#    - a ledger entry now has a caller                    (stale justification)
#    - a ledger entry names an exported or dotted name    (the entry hides nothing)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-dead.R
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

source(file.path(root, "dev", "namespace-read.R"))
# the one unit registry: the private line regex below read only
# `name <- function`, so a quoted, split or `=` definition was never a unit
# this gate could call dead (ADR 0215, ZV284)
source(file.path(root, "dev", "template-code.R"))

# Top-level units, by the shared registry.  A nested definition is part of its
# parent's body, and an `<anonymous>` unit has no name the ledger could carry.
unit_names <- function(definitions) {
  keep <- !grepl("/", names(definitions), fixed = TRUE) & names(definitions) != "<anonymous>"
  names(definitions)[keep]
}

# The units a probe text defines, read the same way as the scan.
units_in_text <- function(text) {
  out <- list()
  for (e in as.list(parse(text = text))) out <- collect_units(e, "", out)
  out
}

# The lines a caller can come from: comments removed, string literals kept.
# A `#` inside a string is text, not a comment (`sprintf("##synthesized_by=...")`
# in R/marker_reprex.R is that line); a quote inside a comment is prose
# (`# don't`), so one pass tracks both states.  ADR 0172.
without_comments <- function(lines) {
  vapply(lines, function(line) {
    chars <- strsplit(line, "", fixed = TRUE)[[1L]]
    quote <- ""
    escaped <- FALSE
    for (i in seq_along(chars)) {
      ch <- chars[[i]]
      if (nzchar(quote)) {
        if (escaped) {
          escaped <- FALSE
        } else if (ch == "\\") {
          escaped <- TRUE
        } else if (ch == quote) {
          quote <- ""
        }
      } else if (ch == "#") {
        return(if (i > 1L) paste(chars[seq_len(i - 1L)], collapse = "") else "")
      } else if (ch %in% c("\"", "'")) {
        quote <- ch
      }
    }
    line
  }, character(1), USE.NAMES = FALSE)
}

# How many lines name `name` as a whole symbol.  The name is escaped first: a
# quoted binding may be an operator such as `%op%`, whose characters are regex.
mentions <- function(name, lines) {
  literal <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", name)
  pattern <- paste0("(^|[^A-Za-z0-9._])", literal, "([^A-Za-z0-9._]|$)")
  sum(grepl(pattern, lines))
}

# String literals that look like a discovery pattern (`"^scheme_def_"`), in
# either quote style the tree writes.  Only an anchored prefix of plain name
# characters counts: a regex class (`"^[A-Za-z_]"`) would match every name and
# turn the whole scan off.
regex_literals <- function(lines) {
  literals <- unlist(regmatches(lines, gregexpr("\"[^\"]*\"|'[^']*'", lines)), use.names = FALSE)
  literals <- gsub("^[\"']|[\"']$", "", literals)
  literals[grepl("^\\^[A-Za-z0-9_.]+$", literals)]
}

named_by_pattern <- function(name, patterns) {
  any(vapply(patterns, function(p) isTRUE(tryCatch(grepl(p, name), error = function(e) FALSE)), logical(1)))
}

unused_names <- function(lines, units, exported = character()) {
  lines <- without_comments(lines)
  defs <- unique(unit_names(units))
  keep <- !grepl("[.]", defs) & !(defs %in% exported)
  defs <- defs[keep]
  patterns <- regex_literals(lines)
  defs[vapply(defs, function(nm) {
    mentions(nm, lines) <= 1L && !named_by_pattern(nm, patterns)
  }, logical(1))]
}

exported_names <- function() {
  namespace_file("NAMESPACE")$exports
}

# --- self-test ---------------------------------------------------------------
probe <- c(
  "used <- function() 1",
  "caller <- function() used()",
  "top <- function() caller()",
  "orphan <- function() 2",
  "print.thing <- function(x) x",
  "dispatched <- function() 3",
  "registry <- function() grep('^dispatch', ls())",
  # three spellings the line regex missed (ADR 0215)
  "\"quoted_orphan\" <- function() 7",
  "split_orphan <-",
  "  function() 8",
  "equals_orphan = function() 9"
)
stopifnot(identical(
  sort(unused_names(
    probe,
    units_in_text(paste(probe, collapse = "\n"))
  )),
  c(
    "equals_orphan", "orphan", "quoted_orphan", "registry", "split_orphan",
    "top"
  )
))
stopifnot(identical(
  sort(unused_names(
    probe, units_in_text(paste(probe, collapse = "\n")),
    exported = "orphan"
  )),
  c("equals_orphan", "quoted_orphan", "registry", "split_orphan", "top")
))

# A comment that names a helper is not a caller; a string that holds a `#` does
# not hide the call after it (ADR 0172).
commented <- c(
  "documented <- function() 4",
  "# documented() is explained here",
  "quoted <- function() 5",
  "note <- paste0('##', quoted())",
  "apostrophe <- function() 6",
  "# don't call apostrophe()"
)
stopifnot(identical(
  unused_names(commented, units_in_text(paste(commented, collapse = "\n"))),
  c("documented", "apostrophe")
))

# --- the scan ---------------------------------------------------------------
files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
lines <- unlist(lapply(files, readLines, warn = FALSE), use.names = FALSE)
site_names <- unused_names(lines, r_definitions(files), exported_names())

ledger <- yaml::read_yaml("dev/dead.yml")$entries
if (is.null(ledger)) {
  ledger <- list()
}
declared <- vapply(ledger, function(e) e$symbol %||% NA_character_, character(1))
reasons <- vapply(ledger, function(e) e$reason %||% "", character(1))

failures <- character()
undeclared <- setdiff(site_names, declared)
if (length(undeclared)) {
  failures <- c(failures, paste0("no body names ", undeclared, "(); remove it or register it in dev/dead.yml"))
}
stale <- setdiff(declared, site_names)
if (length(stale)) {
  failures <- c(failures, paste0("ledger entry now has a caller: ", stale, "()"))
}
blank <- declared[nzchar(declared) & !nzchar(reasons)]
if (length(blank)) {
  failures <- c(failures, paste0("ledger entry has no reason: ", blank, "()"))
}
duplicated <- declared[duplicated(declared)]
if (length(duplicated)) {
  failures <- c(failures, paste0("ledger entry is listed twice: ", unique(duplicated), "()"))
}

if (length(failures)) {
  for (f in failures) {
    message("  fail ", f)
  }
  message("fail: ", length(failures), " dead-code problem(s)")
  quit(status = 1L)
}

message(
  "  ok   ", length(site_names), " uncalled helper(s), ",
  length(declared), " registered with a reason; self-test passed"
)
