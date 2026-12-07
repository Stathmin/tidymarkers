#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-api-size.R  --  a public function carries at most eight arguments
# =============================================================================
#  ADR 0225: the plan grammar is the public design entry.  A `user_facing =
#  TRUE` export is what a reader is expected to call, so it must stay readable:
#  at most eight formals.  A wider entry is either narrowed, or moved to the
#  internal registry (`user_facing = FALSE`) that a public verb calls.
#
#  The roster is docs/user-api-surface.csv; dev/check-user-api.R separately
#  proves every row's args match the R definition, so this gate reads the CSV
#  for the classification and `R/` for the count.
#
#  Fails when:
#    - a `user_facing = TRUE` export has more than eight formals
#    - the CSV names a user-facing export that `R/` does not define
#    - the scanner itself stops matching (a built-in self-test)
#
#  Run:  Rscript dev/check-api-size.R
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
} else {
  getwd()
}
setwd(root)

failures <- character()
source(file.path(root, "dev", "check-reporter.R"))
source(file.path(root, "dev", "template-code.R"))

LIMIT <- 8L

count_formals <- function(defs, unit) {
  if (!unit %in% names(defs)) {
    return(NA_integer_)
  }
  # a zero-argument function's formals are NULL, not a missing unit
  length(names(defs[[unit]][[2L]]))
}

api <- read.csv(
  file.path(root, "docs", "user-api-surface.csv"),
  colClasses = "character", check.names = FALSE
)
public <- api[api$kind == "export" & api$user_facing == "TRUE", "function"]
defs <- r_definitions(list.files(file.path(root, "R"), "\\.R$", full.names = TRUE))

# A scanner that cannot count a known nine-arg definition would pass every row.
probe <- list(`<probe>` = list(NULL, as.pairlist(alist(a = , b = , c = , d = , e = , f = , g = , h = , i = ))))
if (!identical(count_formals(probe, "<probe>"), 9L)) {
  note("formals scanner self-test failed: a nine-arg probe did not count to 9")
}

wide <- character()
missing <- character()
for (fn in public) {
  n <- count_formals(defs, fn)
  if (is.na(n)) {
    missing <- c(missing, fn)
  } else if (n > LIMIT) {
    wide <- c(wide, sprintf("%s (%d)", fn, n))
  }
}

if (length(missing)) {
  note("user-facing export has no R definition: ", paste(missing, collapse = ", "))
}
if (length(wide)) {
  note(
    "public function(s) exceed ", LIMIT, " arguments: ",
    paste(wide, collapse = ", ")
  )
}

if (!length(failures)) {
  ok(
    "every user_facing export has at most ", LIMIT, " arguments (",
    length(public), " checked)"
  )
} else {
  for (f in failures) message("FAIL api-size: ", f)
  quit(status = 1L)
}
