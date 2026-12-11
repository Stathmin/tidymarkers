#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-examples-clean.R  --  an example is a promise to the reader
# =============================================================================
#  `dev/check-dev-scripts.R` made a working script an example: a header, no
#  ad-hoc seam, no oligo copied out of a log, no engine subprocess, no write
#  where nobody will look.  The manual and the vignettes make the same promise
#  to a reader who never opens `dev/`, and R CMD check runs every one of those
#  examples.  This gate extends the contract to them.
#
#  The roster is `dev/examples.yml`.  Its `scope` names the files under the
#  contract (`man/*.Rd`, `vignettes/*.Rmd`); an entry is an exception with a
#  reason, so a clean file needs no entry, and an exception the file no longer
#  uses fails as stale (the rule the writer ledger uses).
#
#  Code is read the way R CMD check reads it: `tools::Rd2ex()` writes the
#  `\examples{}` block, and `\dontrun{}` is uncommented because it is still
#  example code a reader will run.  Vignette chunks are read between the
#  ```{r} fences.  Prose is not code, so a `:::` or an oligo quoted in
#  `\description{}` is not a hit.
#
#  Fails when:
#    - `tidymarkers:::` names a symbol the entry does not list  (unregistered seam)
#    - the entry lists a symbol the file no longer uses         (stale exception)
#    - a literal oligo (`[ACGT]{18,}`) in code, unless the entry says
#      `primers: true`                                          (copied design)
#    - a subprocess engine call, unless the entry says `engine: true`
#    - a write in a file that never names a `tempfile()`/`tempdir()` target and
#      whose entry does not say `writes: true`
#    - an `\examples{}` block of 20+ code lines (a runnable script) without a
#      `#  <rd file>  --  <purpose>` lead comment and a `Run:` line
#    - an entry without a `reason`
#
#  A vignette's header is its YAML front matter (the engine and title R CMD
#  build reads), so the `#  <file>  --  <purpose>` rule applies to Rd examples
#  only.  A one-line call is a snippet, not a script; the line count is the
#  declared boundary between the two.
#
#  Run:  Rscript dev/check-examples-clean.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) {
    dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
  } else {
    normalizePath(getwd())
  }
})
setwd(root)

failures <- character()
source(file.path(root, "dev", "check-reporter.R"))
`%||%` <- function(x, y) if (is.null(x)) y else x

SCRIPT_LINES <- 20L

# --- reading the code, not the prose ---------------------------------------

# `tools::Rd2ex()` is the same extractor `dev/check-examples-noengine.R` and
# R CMD check use.  A NULL answer means the Rd could not be parsed, which is a
# failure, not a skip (ADR 0217); an Rd with no `\examples{}` writes no file
# and is simply empty.
rd_example_code <- function(path) {
  out <- tempfile(fileext = ".R")
  on.exit(unlink(out), add = TRUE)
  parsed <- tryCatch(
    {
      tools::Rd2ex(path, out = out)
      TRUE
    },
    error = function(e) FALSE
  )
  if (!parsed) {
    return(NULL)
  }
  if (!file.exists(out)) {
    return(character())
  }
  lines <- readLines(out, warn = FALSE)
  # `\dontrun{}` is written as `##D ...`: it is still code a reader runs.
  lines <- sub("^##D ?", "", lines)
  # Rd2ex's own `###` banner and the `## Not run:` markers are prose.
  lines[!grepl("^##", lines)]
}

# A chunk opens with ```{r ...} and closes with a bare fence.
rmd_chunk_lines <- function(lines) {
  inside <- FALSE
  out <- character()
  for (line in lines) {
    if (!inside) {
      if (grepl("^\\s*```\\{r[ ,}]", line)) {
        inside <- TRUE
      }
      next
    }
    if (grepl("^\\s*```\\s*$", line)) {
      inside <- FALSE
      next
    }
    out <- c(out, line)
  }
  out
}
rmd_chunk_code <- function(path) {
  rmd_chunk_lines(readLines(path, warn = FALSE, encoding = "UTF-8"))
}

strip_comments <- function(code) sub("#.*$", "", code)
code_lines <- function(code) {
  code <- strip_comments(code)
  code[!grepl("^\\s*$", code)]
}

# A 20-line block is a script a person runs from top to bottom; a shorter one
# is a snippet.  The boundary is declared here, not guessed per file.
is_runnable_script <- function(code) length(code_lines(code)) >= SCRIPT_LINES

has_script_header <- function(lines, name) {
  pattern <- paste0("^#  ", gsub("\\.", "\\\\.", name), "  --  ")
  any(grepl(pattern, lines)) && any(grepl("Run:", lines))
}

# The gate's own rules get a self-test, so a broken predicate fails here and
# not as a green light over 233 files.
stopifnot(
  !is_runnable_script(rep("x <- 1", SCRIPT_LINES - 1L)),
  is_runnable_script(rep("x <- 1", SCRIPT_LINES)),
  !is_runnable_script(c(rep("# a comment", SCRIPT_LINES), "")),
  has_script_header(c("#  foo.Rd  --  do the thing", "#  Run:  example(\"foo\")"), "foo.Rd"),
  !has_script_header(c("#  foo.Rd  --  do the thing"), "foo.Rd"),
  !has_script_header(c("#  bar.Rd  --  do the thing", "Run: x"), "foo.Rd"),
  identical(
    rmd_chunk_lines(c(
      "prose", "```{r setup}", "library(x)", "```", "```{r}", "y <- 1", "```"
    )),
    c("library(x)", "y <- 1")
  )
)

# --- the roster -------------------------------------------------------------

roster_path <- file.path(root, "dev", "examples.yml")
if (!file.exists(roster_path)) {
  note("dev/examples.yml is missing: the roster defines the contract")
  cat(paste0("  FAIL ", failures, collapse = "\n"), "\n")
  quit(status = 1, save = "no")
}
roster <- yaml::read_yaml(roster_path)
entries <- roster$entries %||% list()
scope <- unlist(roster$scope %||% list(), use.names = FALSE)
if (!length(scope)) {
  note("dev/examples.yml has no `scope`: nothing is under the contract")
}

files <- unique(unlist(lapply(scope, Sys.glob)))
files <- files[file.exists(files)]
registered <- vapply(entries, function(e) as.character(e$name %||% ""), character(1))
registered <- registered[nzchar(registered)]

if (anyDuplicated(registered)) {
  note(
    "dev/examples.yml: a file is registered twice (",
    paste(unique(registered[duplicated(registered)]), collapse = ", "), ")"
  )
}
for (r in setdiff(registered, files)) {
  note(sprintf("stale roster entry (no scoped file %s): remove it", r))
}

for (e in entries) {
  name <- as.character(e$name %||% "")
  if (!nzchar(name)) {
    note("dev/examples.yml: an entry has no `name`")
    next
  }
  if (!nzchar(as.character(e$reason %||% ""))) {
    note(sprintf("%s: the roster entry has no `reason`", name))
  }
  for (i in e$internals %||% list()) {
    if (!nzchar(as.character(i$reason %||% ""))) {
      note(sprintf("%s: roster symbol `%s` has no `reason`", name, as.character(i$symbol)))
    }
  }
}

for (path in files) {
  name <- path
  # an exception is declared by an entry, so a clean file carries none
  e <- NULL
  for (cand in entries) {
    if (identical(as.character(cand$name %||% ""), name)) {
      e <- cand
      break
    }
  }

  code <- if (grepl("\\.Rd$", name)) rd_example_code(path) else rmd_chunk_code(path)
  if (is.null(code)) {
    note(sprintf("%s: could not be read as example code", name))
    next
  }
  bare <- strip_comments(code)

  used <- unique(unlist(regmatches(
    bare,
    gregexpr("tidymarkers:::[A-Za-z_.][A-Za-z0-9_.]*", bare)
  )))
  used <- sub("^tidymarkers:::", "", used)
  declared <- vapply(e$internals %||% list(), function(i) as.character(i$symbol), character(1))
  for (s in setdiff(used, declared)) {
    note(sprintf("%s: `tidymarkers:::%s` is not in the roster (or use the public entry)", name, s))
  }
  for (s in setdiff(declared, used)) {
    note(sprintf("%s: roster declares `%s` but the example no longer uses it", name, s))
  }

  oligos <- unlist(regmatches(bare, gregexpr("[ACGT]{18,}", bare)))
  if (!isTRUE(e$primers) && length(oligos)) {
    note(sprintf(
      "%s: literal oligo in example code; take it from an object or declare `primers: true`",
      name
    ))
  }
  if (isTRUE(e$primers) && !length(oligos)) {
    note(sprintf("%s: roster declares `primers: true` but the code has no literal oligo", name))
  }

  engines <- unlist(regmatches(
    bare,
    gregexpr("system2\\(\\s*\"(blastn|minimap2|samtools|makeblastdb)\"", bare)
  ))
  if (!isTRUE(e$engine) && length(engines)) {
    note(sprintf("%s: calls an engine subprocess; go through the package or declare `engine: true`", name))
  }
  if (isTRUE(e$engine) && !length(engines)) {
    note(sprintf("%s: roster declares `engine: true` but the code calls no engine", name))
  }

  writes <- grepl(
    "(write\\.csv|write\\.delim|write\\.table|writeLines|write_tsv|write_csv|saveRDS|ggsave|file\\.create)\\(",
    bare
  )
  tempdir_target <- any(grepl("tempfile\\(|tempdir\\(|local_tempfile\\(", bare))
  if (any(writes) && !tempdir_target && !isTRUE(e$writes)) {
    note(sprintf(
      "%s: writes with no tempfile()/tempdir() target; move the output to tempdir()",
      name
    ))
  }
  if (isTRUE(e$writes) && !any(writes)) {
    note(sprintf("%s: roster declares `writes: true` but the code writes nothing", name))
  }

  if (grepl("\\.Rd$", name) && is_runnable_script(code) && !has_script_header(code, basename(name))) {
    note(sprintf(
      "%s: a runnable example needs `#  %s  --  <purpose>` and a `Run:` line",
      name, basename(name)
    ))
  }
}

if (length(failures)) {
  cat("example gate failed:\n")
  cat(paste0("  - ", failures, collapse = "\n"), "\n")
  quit(status = 1, save = "no")
}
ok(sprintf(
  "%d example file(s) under the contract, %d exception(s) registered",
  length(files), length(entries)
))
