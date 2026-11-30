#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-writers.R  --  every writer declares the names it creates
# =============================================================================
#  ADR 0029 and its amendments (0030-0034) established one rule for every
#  function that creates a file: the names it creates are declared before the
#  first write, so a link at one of them is refused instead of followed.  The
#  rule was closed by hand, one writer at a time (ZV29/ZV33-ZV44); this gate
#  makes the roster a checked ledger, not a memory.
#
#  A top-level function in R/ that calls a write primitive must also call a
#  guard in the same body, or be registered in dev/writers.yml with a reason.
#  The heuristic is deliberately narrow: only the primitives that actually
#  create a file are listed, and `dev/writers.yml` records those whose name is
#  declared by their caller (a helper that cannot know the directory).
#
#  A write is a call with a destination, whatever its head is called: a
#  document prints into `target`, base text goes to `file`, an aligner writes
#  `output_file`.  Those pairs are named in `file_argument`, because a call
#  without the argument (`print(doc)`, `cat("x")`) writes nothing (ZV255,
#  ADR 0192).  The head alone is never enough: before that row the gate saw
#  `print(doc, target = path)` as a console print and `patent_docx_write()`
#  passed as a function that writes no file at all.
#
#  Fails when:
#    - an unguarded write has no ledger entry        (new undeclared writer)
#    - a ledger entry no longer has a write          (stale justification)
#    - an entry has no reason
#  Passes a built-in self-test on every run: the checker is run against
#  synthetic guarded and unguarded bodies, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-writers.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ledger gate would judge nothing")
}

# The unit walker is shared: check-casts/check-missing/check-case/check-unused
# read the same roster, and a private copy drifted once already (ZV222).
source("dev/template-code.R")

# The primitives that create a file.  The call form is not part of the rule: a
# package that imports `write_csv()` may call it bare, so the namespace prefix
# is optional (ADR 0035, second hole).  The rule applies to a *call*; a body
# that only builds the text `writeLines(` writes nothing (ADR 0036).
write_primitive <- c(
  "write_csv", "write_lines", "write_file", "writeLines", "saveRDS", "save",
  "ggsave", "write_xml", "download.file", "file_copy", "file_move", "file.copy",
  "file.rename", "writeBin", "write.csv", "write.table", "writeXStringSet",
  "untar", "unzip", "tar", "zip",
  # the rest of the readr writer family: the roster named three of eight, so a
  # `write_tsv()` body was invisible while its `write_csv()` sibling was not
  "write_tsv", "write_delim", "write_csv2", "write_excel_csv",
  "write_excel_csv2", "write_rds",
  # bare `write(x)` defaults to the file `data`; there is no console spelling
  "write"
)
# A write is a call with a destination, whatever its head is called: an
# officer/rmarkdown document prints into `target`/`output_file`, and base text
# goes to `file`.  The pairs are named here because `print(x)` and `cat("x")`
# write nothing; the argument is what makes the call a writer (ZV255, ADR 0192).
file_argument <- c(
  print = "target", cat = "file", sink = "file", align = "output_file"
)
# A guard refuses a name; it does not merely report one. `cache_present()` is a
# hit test (ZV44), so a body that asks it and then writes is still undeclared
# (ADR 0035).
guard_primitive <- c("refuse_links", "declared_path", "declared_index")

# A writer-shaped head that is not on the roster is a hole, not a pass: the
# roster was judged one way only until ZV288 (ADR 0219).  A function defined in
# R/ is judged by its own body, so only an imported head can land here; a head
# that merely reads like a writer is exempted below with a reason.
not_a_writer <- c()

# The write token a call is, or NA: the head itself for a roster primitive, or
# `head(argument=)` for a destination spelled as an argument.  A call without
# that argument writes nothing, so `print(doc)` stays a console print.
write_token <- function(e) {
  name <- node_name(e)
  if (!nzchar(name)) {
    return(NA_character_)
  }
  if (name %in% write_primitive) {
    return(name)
  }
  argument <- file_argument[name]
  if (!is.na(argument) && argument %in% names(e)) {
    return(paste0(name, "(", argument, "=)"))
  }
  NA_character_
}

# Write and guard calls in one unit, in body order, not descending into a
# nested definition: that definition is its own unit and needs its own guard.
calls_in <- function(expr) {
  found <- character()
  walk <- function(e) {
    if (!is.call(e)) {
      return(invisible(NULL))
    }
    name <- node_name(e)
    write <- write_token(e)
    if (!is.na(write)) {
      found <<- c(found, write)
    } else if (nzchar(name) && name %in% guard_primitive) {
      found <<- c(found, name)
    }
    if (identical(name, "function")) {
      return(invisible(NULL))
    }
    for (i in seq_along(e)) walk(e[[i]])
    invisible(NULL)
  }
  walk(expr)
  found
}

# The write tokens in one call list: a roster primitive by name, a destination
# spelled as an argument by its `head(argument=)` token.
write_tokens <- function(calls) {
  calls[calls %in% write_primitive | grepl("\\([a-z_]+=\\)$", calls)]
}

# Every write call in a unit, and whether a guard call comes before the first
# one.  Position is body order, not execution order: a guard in an untaken
# branch still counts, which is why this stays a heuristic (ADR 0037).
scan_writers <- function(units) {
  out <- list()
  for (symbol in names(units)) {
    calls <- character()
    # a default argument runs before the body, so a guard in the body cannot
    # cover a write written in a formal (ADR 0194)
    for (code in unit_code(units[[symbol]])) calls <- c(calls, calls_in(code))
    writes <- write_tokens(calls)
    if (!length(writes)) next
    guards <- which(calls %in% guard_primitive)
    out[[symbol]] <- list(
      writes = sort(unique(writes)),
      guarded = length(guards) > 0L && min(guards) < min(which(calls %in% writes))
    )
  }
  out
}

writer_registry <- function() {
  yaml::read_yaml("dev/writers.yml")$entries
}

# Heads that read like a writer but cannot be one on the roster's terms: a
# foreign name is reported so the roster is extended or the call explained.
writer_shape <- function(name) grepl("^(write|save|export)", name)

foreign_writers <- function(units) {
  # a nested unit is called by its own name, so the leaf is what a call matches
  local <- sub(".*/", "", names(units))
  out <- character()
  for (symbol in names(units)) {
    found <- character()
    walk <- function(e) {
      if (!is.call(e)) {
        return(invisible(NULL))
      }
      name <- node_name(e)
      if (
        nzchar(name) && writer_shape(name) &&
          !name %in% c(write_primitive, not_a_writer, local)
      ) {
        found <<- c(found, name)
      }
      for (i in seq_along(e)) walk(e[[i]])
      invisible(NULL)
    }
    for (code in unit_code(units[[symbol]])) walk(code)
    if (length(found)) out[symbol] <- paste(sort(unique(found)), collapse = ", ")
  }
  out
}

check_writers <- function(registry, hits, outside = character()) {
  problems <- character()
  symbols <- vapply(registry, `[[`, character(1), "symbol")
  reason <- vapply(registry, function(e) e$reason %||% "", character(1))
  no_reason <- symbols[!nzchar(reason)]
  if (length(no_reason)) {
    problems <- c(problems, paste0("writer entry without a reason: ", no_reason))
  }
  unguarded <- names(hits)[!vapply(hits, `[[`, logical(1), "guarded")]
  unregistered <- setdiff(unguarded, symbols)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0("undeclared writer (guard it, or add to dev/writers.yml): ", unregistered)
    )
  }
  stale <- setdiff(symbols, unguarded)
  if (length(stale)) {
    problems <- c(
      problems,
      paste0("dev/writers.yml is stale (the symbol no longer writes unguarded): ", stale)
    )
  }
  if (length(outside)) {
    problems <- c(
      problems,
      paste0(
        "writer outside the roster (add it to write_primitive, or to not_a_writer): ",
        names(outside), " (", outside, ")"
      )
    )
  }
  problems
}

self_test <- function() {
  bodies <- c(
    undeclared = "function(path) writeLines(\"x\", path)",
    imported = "function(path) write_csv(x, path)",
    cached = "function(path) { if (cache_present(path)) return(path); writeLines(\"x\", path) }",
    declared = "function(dir) { refuse_links(dir, \"a.csv\"); readr::write_csv(x, dir) }",
    laundered = "function(d) { f <- function(p) writeLines(\"x\", p); refuse_links(d, \"a.csv\"); f(d) }",
    nested_declared = "function(d) { f <- function(p) { refuse_links(p, \"a.csv\"); writeLines(\"x\", p) }; f(d) }",
    strings = "function(x) paste0(\"writeLines(\", x, \")\")",
    sequences = "function(p) Biostrings::writeXStringSet(x, p)",
    archive = "function(d, a) utils::untar(a, exdir = d)",
    zipped = "function(d, a) utils::unzip(a, exdir = d)",
    late = "function(p) { writeLines(\"x\", p); refuse_links(p, \"a.csv\") }",
    print_target = "function(doc, p) print(doc, target = p)",
    print_console = "function(doc) print(doc)",
    cat_file = "function(p) cat(\"x\", file = p)",
    bare_write = "function(x) write(x)",
    cat_console = "function() cat(\"x\")",
    aligned = "function(p) Rsubread::align(index = i, readfile1 = r, output_file = p)",
    # the roster named three readr writers out of eight: the sibling is a
    # writer, so `write_tsv` must be one too (ZV288)
    tsv_writer = "function(p) readr::write_tsv(x, p)",
    # a writer-shaped foreign head the roster does not name (ZV288)
    save_json_call = "function(p) save_json(x, p)",
    # a default argument runs on every call, before the body (ADR 0194)
    default_write = "function(con = writeLines(\"x\", p)) con",
    default_guarded = "function(chk = declared_path(p), con = writeLines(\"x\", p)) con",
    default_after_guard = "function(con = writeLines(\"x\", p)) { declared_path(p); con }"
  )
  exprs <- Map(
    function(name, text) parse(text = paste0(name, " <- ", text))[[1L]],
    names(bodies), bodies
  )
  units <- list()
  for (expr in exprs) units <- collect_units(expr, "", units)
  # a unit is a unit even when its body is `NULL`: `out[[unit]] <- NULL`
  # deletes the entry, which is how one helper left every roster (ZV256)
  null_unit <- parse(text = "null_body <- function(p) NULL")[[1L]]
  if (!identical(names(collect_units(null_unit, "", list())), "null_body")) {
    stop("self-test: a unit with a NULL body was dropped from the roster")
  }
  hits <- scan_writers(units)
  empty <- check_writers(list(), hits)
  expected <- paste0(
    "undeclared writer (guard it, or add to dev/writers.yml): ",
    c(
      "archive", "cached", "cat_file", "imported", "late", "laundered/f",
      "aligned", "bare_write", "print_target", "sequences", "undeclared", "zipped",
      "default_write", "default_after_guard", "tsv_writer"
    )
  )
  if (!identical(sort(empty), sort(expected))) {
    stop("self-test: an unguarded writer was not caught")
  }
  outside <- foreign_writers(units)
  if (!identical(unname(outside), "save_json")) {
    stop("self-test: a writer outside the roster was not named")
  }
  if (any(c("strings", "print_console", "cat_console") %in% names(hits))) {
    stop("self-test: a call with no destination was reported as a writer")
  }
  ok <- check_writers(
    list(
      list(symbol = "undeclared", reason = "self-test"),
      list(symbol = "imported", reason = "self-test"),
      list(symbol = "cached", reason = "self-test"),
      list(symbol = "laundered/f", reason = "self-test"),
      list(symbol = "sequences", reason = "self-test"),
      list(symbol = "archive", reason = "self-test"),
      list(symbol = "zipped", reason = "self-test"),
      list(symbol = "late", reason = "self-test"),
      list(symbol = "print_target", reason = "self-test"),
      list(symbol = "cat_file", reason = "self-test"),
      list(symbol = "aligned", reason = "self-test"),
      list(symbol = "bare_write", reason = "self-test"),
      list(symbol = "default_write", reason = "self-test"),
      list(symbol = "default_after_guard", reason = "self-test"),
      list(symbol = "tsv_writer", reason = "self-test")
    ),
    hits
  )
  if (length(ok)) {
    stop("self-test: a guarded body or a registered writer was flagged")
  }
  if (length(check_writers(list(), hits, outside)) != length(empty) + 1L) {
    stop("self-test: the out-of-roster writer was not a finding on its own")
  }
  invisible(TRUE)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

self_test()
units <- r_definitions()
hits <- scan_writers(units)
outside <- foreign_writers(units)
registry <- writer_registry()
problems <- check_writers(registry, hits, outside)

if (length(problems)) {
  cat("writer gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(hits), " writer(s), ",
  sum(vapply(hits, `[[`, logical(1), "guarded")), " guard in place, ",
  length(registry), " registered with a reason; 0 writer(s) outside the roster; ",
  "self-test passed\n",
  sep = ""
)
