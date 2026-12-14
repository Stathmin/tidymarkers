#!/usr/bin/env Rscript
# =============================================================================
#  check-profile.R  --  a profile must carry memory next to time
# =============================================================================
#  Two rules:
#
#  1. a wave labelled **Speed.** in ROADMAP.md or NEWS.md must have the dated
#     profile its date names (phase F, docs/plans/2026-12-13-af-rebuild.md);
#  2. every profile directory dated on or after 2026-12-14 must carry the
#     memory fields the recorder writes - for every run, not only a
#     speed-labelled wave:
#
#       peak_rss_bytes   finite and > 0 (the kernel's VmHWM)
#       mem_by_stage     one row per stage in stages.csv
#       session_caches   bytes per session cache
#
#  A memory budget is enforced only when TIDYMARKERS_MEM_BUDGET_BYTES is set;
#  the gate never invents one.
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
# the memory fields start the day the recorder gained them
MEM_FROM <- "2026-12-14"
budget_raw <- Sys.getenv("TIDYMARKERS_MEM_BUDGET_BYTES", "")
budget <- if (nzchar(budget_raw)) suppressWarnings(as.numeric(budget_raw)) else NULL
if (!is.null(budget) && is.na(budget)) {
  cat("profile gate failed:\n  - TIDYMARKERS_MEM_BUDGET_BYTES is not a number\n")
  quit(status = 1L)
}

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

failures <- character()
# 1. a speed-labelled wave has its artifact ---------------------------------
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

# 2. every run from MEM_FROM carries the memory fields ----------------------
profile_root <- file.path(root, "docs", "metrics", "profile")
run_dirs <- list.dirs(profile_root, recursive = FALSE, full.names = TRUE)
run_date <- function(d) regmatches(basename(d), regexpr("^[0-9]{4}-[0-9]{2}-[0-9]{2}", basename(d)))
run_dirs <- run_dirs[vapply(run_dirs, function(d) {
  dt <- run_date(d)
  length(dt) && dt >= MEM_FROM && (is.null(only_date) || dt == only_date)
}, logical(1))]

for (d in run_dirs) {
  counters <- file.path(d, "counters.json")
  stages <- file.path(d, "stages.csv")
  label <- basename(d)
  if (!file.exists(counters)) {
    failures <- c(failures, paste0(label, ": no counters.json"))
    next
  }
  rec <- tryCatch(
    jsonlite::read_json(counters, simplifyVector = FALSE),
    error = function(e) e
  )
  if (inherits(rec, "error")) {
    failures <- c(failures, paste0(label, ": counters.json is not readable"))
    next
  }
  rss <- suppressWarnings(as.numeric(rec$peak_rss_bytes %||% NA_real_))
  if (!length(rss) || !is.finite(rss) || rss <= 0) {
    failures <- c(failures, paste0(label, ": peak_rss_bytes is missing or not a positive number"))
  }
  mem <- rec$mem_by_stage
  if (is.null(mem) || !length(mem)) {
    failures <- c(failures, paste0(label, ": mem_by_stage is missing"))
  } else if (file.exists(stages)) {
    want <- utils::read.csv(stages, stringsAsFactors = FALSE)$stage
    got <- vapply(mem, function(row) as.character(row$stage[[1L]]), character(1))
    missing <- setdiff(want, got)
    if (length(missing)) {
      failures <- c(failures, paste0(
        label, ": mem_by_stage has no row for ", paste(missing, collapse = ", ")
      ))
    }
  }
  if (is.null(rec$session_caches)) {
    failures <- c(failures, paste0(label, ": session_caches is missing"))
  }
  if (length(budget) && is.finite(rss) && rss > budget) {
    failures <- c(failures, paste0(
      label, ": peak_rss_bytes ", rss, " exceeds TIDYMARKERS_MEM_BUDGET_BYTES ", budget
    ))
  }
}

if (length(failures)) {
  cat("profile gate failed:\n", paste0("  - ", failures, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "ok: ", length(dates), " speed wave(s) and ", length(run_dirs),
  " run(s) dated on/after ", MEM_FROM, " carry peak_rss_bytes, mem_by_stage",
  " and session_caches", if (length(budget)) paste0(" (budget ", budget, " B)") else "",
  "\n",
  sep = ""
)
