#!/usr/bin/env Rscript
# =============================================================================
#  check-profile.R  --  a speed wave must cite a dated profile artifact
# =============================================================================
#  The rule (phase F, docs/plans/2026-12-13-af-rebuild.md): a wave labelled
#  **Speed.** in ROADMAP.md, or a NEWS section labelled speed, must have the
#  always-on profile its date names:
#
#    docs/metrics/profile/<date>-<label>/{stages.csv,top.csv,counters.json}
#
#  Without the artifact the speed claim has no stage table and no counters, so
#  the claim is unverifiable and the gate fails.  The rule starts on
#  2026-12-13, the day the recorder landed: older waves predate it and are not
#  retro-fitted.
#
#  Run:  Rscript dev/check-profile.R [--root <dir>] [--date <date>]
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
default_root <- if (length(script)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
} else {
  getwd()
}
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) NULL else args[[i + 1L]]
}
`%||%` <- function(x, y) if (is.null(x)) y else x
root <- arg_value("--root") %||% default_root
only_date <- arg_value("--date")

PROFILE_FROM <- "2026-12-13"

# date-labelled sections: a heading carries the date; **Speed.** inside it is
# the label.  A heading without a date inherits the last dated heading.
speed_dates <- function(path) {
  if (!file.exists(path)) {
    return(character())
  }
  lines <- readLines(path, warn = FALSE)
  current <- NA_character_
  found <- character()
  for (line in lines) {
    d <- regmatches(line, regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}", line))
    if (length(d) && grepl("^#", line)) {
      current <- d
    }
    labelled <- grepl("\\*\\*Speed\\.\\*\\*", line) ||
      grepl("^#+\\s+.*\\bspeed\\b", line, ignore.case = TRUE) ||
      grepl("\\bspeed wave\\b|\\bwave:?\\s+speed\\b", line, ignore.case = TRUE)
    if (labelled && !is.na(current)) {
      found <- c(found, current)
    }
  }
  unique(found)
}

dates <- unique(c(
  speed_dates(file.path(root, "ROADMAP.md")),
  speed_dates(file.path(root, "NEWS.md"))
))
dates <- dates[dates >= PROFILE_FROM]
if (!is.null(only_date)) {
  dates <- intersect(dates, only_date)
}

if (!length(dates)) {
  cat("ok: no speed-labelled wave on or after ", PROFILE_FROM, "\n", sep = "")
  quit(status = 0L)
}

failures <- character()
for (date in dates) {
  dirs <- Sys.glob(file.path(root, "docs", "metrics", "profile", paste0(date, "-*")))
  dirs <- dirs[dir.exists(dirs)]
  complete <- vapply(dirs, function(d) {
    all(file.exists(file.path(d, c("stages.csv", "top.csv", "counters.json"))))
  }, logical(1))
  if (!any(complete)) {
    failures <- c(failures, sprintf(
      "%s: speed-labelled wave has no complete profile artifact under docs/metrics/profile/%s-*/",
      date, date
    ))
  }
}

if (length(failures)) {
  cat("profile gate failed:\n", paste0("  - ", failures, "\n"), sep = "")
  quit(status = 1L)
}
cat("ok: every speed-labelled wave has a profile artifact (",
  paste(dates, collapse = ", "), ")\n", sep = "")
