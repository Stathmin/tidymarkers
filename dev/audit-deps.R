# =============================================================================
#  dev/audit-deps.R  --  the R analogue of deptry/vulture
# =============================================================================
#  Static audit of the dependency and function surface: declared-but-unused
#  `Imports`, unused `importFrom` symbols, duplicate top-level definitions,
#  internal functions nothing calls, and byte-identical bodies. It is a report,
#  not part of `dev/check.R` (CI has no reason to fail on a stale `Suggests`
#  entry), but the first three classes are failures here because they are
#  always mistakes.
#
#  Limits: this reads parsed code, not the loaded namespace. `getExportedValue()`,
#  `requireNamespace()` and NSE (a column name that matches a package) are
#  invisible; S3 methods are skipped because dispatch calls them by class, not
#  by name. A call inside a glue/cli brace (`"{f(x)}"`) is counted, text outside
#  the braces is data. A hit therefore means "look here", never "delete this".
#
#  Run:  Rscript dev/audit-deps.R [--strict] [--self-test]
#        exit 1 on unused `Imports`, a duplicate name or a dead internal;
#        `--strict` also exits 1 on identical bodies; `--self-test` checks the
#        three counting rules (comment/prose are not calls, a glue brace is).
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
} else {
  getwd()
}
setwd(root)

strict <- "--strict" %in% commandArgs(trailingOnly = TRUE)
failed <- character()
fail <- function(...) failed <<- c(failed, paste0(...))

read_lines <- function(path) {
  if (!file.exists(path)) {
    return(character())
  }
  readLines(path, warn = FALSE)
}

# --- declared dependencies -------------------------------------------------

description <- read.dcf("DESCRIPTION")
field <- function(name) {
  if (!name %in% colnames(description)) {
    return(character())
  }
  parts <- trimws(strsplit(gsub("\n", " ", description[1, name]), ",")[[1]])
  parts <- sub("\\s*\\(.*\\)$", "", parts)
  parts[nzchar(parts) & parts != "R"]
}
imports <- field("Imports")
suggests <- field("Suggests")

r_files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
r_code <- unlist(lapply(r_files, read_lines))
r_code <- r_code[!grepl("^\\s*#", r_code)]

namespace <- read_lines("NAMESPACE")
imported_symbols <- unique(gsub('"', "", sub(
  "^importFrom\\([^,]+, *\"?([^\"|)]+)\"?.*$", "\\1",
  grep("^importFrom", namespace, value = TRUE)
)))
imported_packages <- unique(gsub('"', "", sub(
  "^import\\(([^,)]+).*$", "\\1", grep("^import\\(", namespace, value = TRUE)
)))

uses_package <- function(pkg) {
  pkg %in% imported_packages ||
    any(grepl(paste0("\\b", gsub("[.]", "\\\\.", pkg), "::"), r_code))
}
unused_imports <- imports[!vapply(imports, uses_package, logical(1))]
if (length(unused_imports)) {
  fail("unused Imports: ", paste(unused_imports, collapse = ", "))
}

# Calls, not text: `parse()` drops comments and keeps string literals as data,
# so a symbol seen in the parsed code is used, while one named only in a
# comment or a message is not.  Counting words in the raw lines reported a
# function as used when its only mention was prose (found by a planted probe:
# `probe_comment_only` with a comment naming it never appeared as dead).
# A function can be called from inside a glue/cli string: `"{f(x)}"` runs `f`.
# The braces are code, the text around them is data, so the brace groups are
# parsed and walked like any other expression.
string_symbols <- function(text) {
  if (is.na(text)) {
    return(character())
  }
  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  open <- integer()
  out <- character()
  for (i in seq_along(chars)) {
    if (chars[[i]] == "{") {
      open <- c(open, i)
    } else if (chars[[i]] == "}" && length(open)) {
      from <- open[[length(open)]]
      open <- open[-length(open)]
      inner <- substr(text, from + 1L, i - 1L)
      exprs <- tryCatch(parse(text = inner), error = function(e) NULL)
      if (!is.null(exprs)) {
        out <- c(out, unlist(lapply(exprs, walk_symbols), use.names = FALSE))
      }
    }
  }
  out
}

walk_symbols <- function(e) {
  if (is.symbol(e)) {
    return(as.character(e))
  }
  if (is.character(e)) {
    return(unlist(lapply(e, string_symbols), use.names = FALSE))
  }
  if (is.call(e) || is.pairlist(e) || is.expression(e)) {
    return(unlist(lapply(as.list(e), walk_symbols), use.names = FALSE))
  }
  character()
}

# An Rmd names functions in prose constantly; only a fenced `{r}` chunk runs.
rmd_code <- function(lines) {
  in_chunk <- FALSE
  keep <- logical(length(lines))
  for (i in seq_along(lines)) {
    if (grepl("^```", lines[[i]])) {
      if (in_chunk) {
        in_chunk <- FALSE
      } else if (grepl("^```\\{r", lines[[i]])) {
        in_chunk <- TRUE
      }
      next
    }
    keep[[i]] <- in_chunk
  }
  paste(lines[keep], collapse = "\n")
}

code_refs <- function(path) {
  lines <- read_lines(path)
  text <- if (grepl("[.]Rmd$", path)) rmd_code(lines) else lines
  exprs <- tryCatch(parse(text = text), error = function(e) NULL)
  if (is.null(exprs)) {
    return(character())
  }
  unlist(lapply(exprs, walk_symbols), use.names = FALSE)
}

code_refs_all <- function(paths) {
  unlist(lapply(paths, code_refs), use.names = FALSE)
}

# Self-test: the rule is "a call is parsed code or a glue brace, never prose".
if ("--self-test" %in% commandArgs(trailingOnly = TRUE)) {
  path <- tempfile(fileext = ".R")
  writeLines(c(
    "# probe_hidden is named in this comment and nowhere else",
    "probe_hidden <- function() 1",
    "probe_live <- function() 2",
    "probe_glued <- function() 3",
    "probe_glued_caller <- function() glue::glue(\"v {probe_glued()}\")",
    "probe_text <- function() \"probe_not_called is prose, not a call\""
  ), path)
  refs <- table(code_refs(path))
  at <- function(name) if (name %in% names(refs)) as.integer(refs[[name]]) else 0L
  checks <- c(
    "a comment mention is not a call" = at("probe_hidden") == 1L,
    "a definition is exactly one reference" = at("probe_live") == 1L,
    "a glue brace is a call" = at("probe_glued") == 2L,
    "prose in a string is not a call" = at("probe_not_called") == 0L
  )
  if (!all(checks)) {
    message("self-test failed: ", paste(names(checks)[!checks], collapse = "; "))
    quit(status = 1L)
  }
  message("self-test passed: ", length(checks), " rules")
  quit(status = 0L)
}

# Every file that could call a function, including tests, scripts and chunks.
source_files <- c(
  r_files,
  list.files("tests", pattern = "[.]R$", recursive = TRUE, full.names = TRUE),
  list.files("data-raw", pattern = "[.]R$", full.names = TRUE),
  list.files("dev", pattern = "[.]R$", full.names = TRUE),
  list.files("vignettes", pattern = "[.]Rmd$", full.names = TRUE)
)
r_refs <- table(code_refs_all(r_files))
dead_symbols <- imported_symbols[!imported_symbols %in% names(r_refs)]
if (length(dead_symbols)) {
  fail(
    "importFrom symbols never called in R/: ",
    paste(dead_symbols, collapse = ", ")
  )
}

# --- definitions -----------------------------------------------------------

definitions <- lapply(r_files, function(path) {
  rows <- lapply(parse(path, keep.source = FALSE), function(e) {
    if (!is.call(e) || !identical(e[[1]], as.name("<-")) ||
      !is.call(e[[3]]) || !identical(e[[3]][[1]], as.name("function"))) {
      return(NULL)
    }
    data.frame(
      name = as.character(e[[2]]),
      file = path,
      body = paste(deparse(e[[3]]), collapse = " ")
    )
  })
  do.call(rbind, rows)
})
definitions <- do.call(rbind, definitions)

duplicate_names <- unique(definitions$name[duplicated(definitions$name)])
if (length(duplicate_names)) {
  fail(
    "functions defined more than once: ",
    paste(duplicate_names, collapse = ", ")
  )
}

exports <- gsub('"', "", sub(
  "^export\\((.*)\\)$", "\\1", grep("^export\\(", namespace, value = TRUE)
))
methods <- gsub('"', "", sub(
  "^S3method\\(([^,]+), *([^)]+)\\)$", "\\1.\\2",
  grep("^S3method", namespace, value = TRUE)
))
methods <- sub(".*::", "", methods)

# One reference count for the whole tree answers "is this name ever called?";
# the definition line itself is the one occurrence every function has.
mentions <- table(code_refs_all(source_files))

dead <- character()
for (i in seq_len(nrow(definitions))) {
  name <- definitions$name[i]
  if (name %in% c(exports, methods)) {
    next
  }
  total <- if (name %in% names(mentions)) as.integer(mentions[[name]]) else 0L
  if (total <= sum(definitions$name == name)) {
    dead <- c(dead, paste0(name, " (", definitions$file[i], ")"))
  }
}
if (length(dead)) {
  fail("internal functions never referenced: ", paste(dead, collapse = ", "))
}

twins <- definitions$body[
  duplicated(definitions$body) | duplicated(definitions$body, fromLast = TRUE)
]
if (length(twins)) {
  groups <- vapply(unique(twins), function(body) {
    paste(definitions$name[definitions$body == body], collapse = " == ")
  }, character(1))
  message("identical bodies (delegation is legitimate; check each):")
  message(paste0("  ", groups, collapse = "\n"))
  if (strict) {
    fail("identical function bodies: ", length(unique(twins)), " group(s)")
  }
}

# Never-named `Suggests` is a warning: the package may be needed only by an
# external workflow this scan does not read.
all_text <- unlist(lapply(
  c(
    list.files(".", pattern = "[.](R|Rmd|md|qmd|yml|yaml|Rproj)$", recursive = TRUE),
    list.files(".github", pattern = "[.](yml|yaml|py)$", recursive = TRUE)
  ),
  read_lines
))
unused_suggests <- suggests[!vapply(suggests, function(pkg) {
  any(grepl(paste0("\\b", gsub("[.]", "\\\\.", pkg), "\\b"), all_text))
}, logical(1))]
if (length(unused_suggests)) {
  message(
    "Suggests never named anywhere (check by hand): ",
    paste(unused_suggests, collapse = ", ")
  )
}

# --- summary ---------------------------------------------------------------

message(
  "\n", length(imports), " Imports, ", length(suggests), " Suggests, ",
  nrow(definitions), " top-level functions, ",
  sum(definitions$name %in% exports), " exported"
)
if (length(failed)) {
  message("FAIL")
  message(paste0("  - ", failed, collapse = "\n"))
  quit(status = 1L)
}
message("ok: dependency and function surface is consistent")
