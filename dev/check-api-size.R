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
TIER_LIMITS <- c(grammar = 15L, ingest = 35L, user_facing = 70L)

# the tier rules: every row has a tier, a count per tier, and no internal
# row promises a user surface
tier_problems <- function(api, limits = TIER_LIMITS) {
  problems <- character()
  tier <- api$tier
  known <- c("grammar", "ingest", "internal")
  if (is.null(tier) || any(is.na(tier) | !nzchar(tier))) {
    problems <- c(problems, "row(s) without a tier")
  } else if (any(!tier %in% known)) {
    problems <- c(problems, paste0(
      "unknown tier: ", paste(unique(tier[!tier %in% known]), collapse = ", ")
    ))
  }
  if (any(api$user_facing == "TRUE" & tier == "internal")) {
    who <- if (!is.null(api[["function"]])) api[["function"]] else api$name
    problems <- c(problems, paste0(
      "internal row(s) marked user_facing: ",
      paste(who[api$user_facing == "TRUE" & tier == "internal"], collapse = ", ")
    ))
  }
  n <- table(factor(tier, levels = known))
  if (n[["grammar"]] > limits[["grammar"]]) {
    problems <- c(problems, paste0("grammar rows ", n[["grammar"]], " > ", limits[["grammar"]]))
  }
  if (n[["ingest"]] > limits[["ingest"]]) {
    problems <- c(problems, paste0("ingest rows ", n[["ingest"]], " > ", limits[["ingest"]]))
  }
  if (sum(api$user_facing == "TRUE") > limits[["user_facing"]]) {
    problems <- c(problems, paste0(
      "user_facing rows ", sum(api$user_facing == "TRUE"), " > ", limits[["user_facing"]]
    ))
  }
  problems
}

# self-test: an internal row marked user_facing is a problem; a clean ternary
# split is not
stopifnot(
  length(tier_problems(data.frame(
    name = "x", tier = "internal", user_facing = "TRUE"
  ))) > 0L,
  length(tier_problems(data.frame(
    name = c("a", "b", "c"), tier = c("grammar", "ingest", "internal"),
    user_facing = c("TRUE", "TRUE", "FALSE")
  ))) == 0L
)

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

tier_issues <- tier_problems(api)
if (length(tier_issues)) {
  for (p in tier_issues) note(p)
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
