#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-repair-row.R  --  a shift that fixes a defect leaves a log row
# =============================================================================
#  ZV241 was found, fixed and committed before the log of that shift was
#  written: `docs/plans/self-repair-log.md` is the only source of blockers/hour
#  and MTTR, so a fix with no row is a blocker the day's numbers never see
#  (ADR 0182).  `dev/repair.R` writes the row, but a fix made by hand skips it,
#  and nothing asked whether the row exists.
#
#  The gate asks the newest commit of a shift for its row.  A shift commit is
#  one whose subject starts `fix(` or `docs(roadmap` -- the two markers the
#  roadmap names.  Its day is the committer date in UTC, and the row that names
#  it must record that commit's UTC hour (`YYYY-MM-DDTHH:MMZ`): a bare hour has
#  no offset, and the measured history holds both local and UTC in that
#  spelling (ADR 0184).  Only the newest shift is judged: older commits are
#  history the log was not written for, so a gate that reddens them forever
#  would be bypassed rather than obeyed.
#
#  Fails when:
#    - the newest `fix(` / `docs(roadmap` commit has no journal row dated its
#      own day
#    - the row that names it carries no offset, or its hour is more than 120
#      minutes from the commit it names
#  Passes a built-in self-test on synthetic pairs every run, so a scanner that
#  stopped reading git or the log is caught.
#
#  Outside the scan by design: a merge commit (it lands work another commit
#  already describes), and a tree without `.git` (a tarball has no shift).
#
#  Run:  Rscript dev/check-repair-row.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

# one reader for the log: repair_stats() already refuses a row it cannot split,
# and `days` is the set this gate compares with (dev/metrics.R).
source(file.path(root, "dev", "metrics.R"))

# the two subjects the roadmap names as a shift
is_shift <- function(subject) grepl("^(fix\\(|docs\\(roadmap)", subject)

# Newest first, as `git log` prints.  The day is the UTC day of the committer
# epoch, never `git`'s local-time rendering: the log's `YYYY-MM-DD HH:MM` (UTC)
# cell is a UTC claim, and a host three hours ahead (or fourteen) dates the same
# commit on another day (ADR 0198).
read_commits <- function(n = 60L) {
  out <- suppressWarnings(system2(
    "git",
    c("log", paste0("-n", n), "--format=%h%x1f%ct%x1f%s"),
    stdout = TRUE, stderr = FALSE
  ))
  if (!length(out) || !is.null(attr(out, "status"))) {
    return(NULL)
  }
  parts <- strsplit(out, "\x1f", fixed = TRUE)
  parts <- parts[lengths(parts) == 3L]
  if (!length(parts)) {
    return(NULL)
  }
  time <- as.POSIXct(as.numeric(vapply(parts, `[[`, character(1), 2L)),
    origin = "1970-01-01", tz = "UTC"
  )
  data.frame(
    sha = vapply(parts, `[[`, character(1), 1L),
    time = time,
    date = format(time, "%Y-%m-%d", tz = "UTC"),
    subject = vapply(parts, `[[`, character(1), 3L),
    stringsAsFactors = FALSE
  )
}

# The whole rule, as a pure function: a commit frame (newest first), the dates
# the log carries, and the hours and commit cells of its rows.  Returns the
# messages the gate prints.
#
# A row names the commit it was written for, so the hour it records is a claim
# about a commit whose own UTC time is in git: the two must agree.  A row that
# carries no offset cannot be compared and is named instead of trusted -- the
# measured history holds both local and UTC hours under the same bare spelling
# (ADR 0184).
unlogged_shift <- function(commits, log_days, log_times = NULL, log_commits = NULL) {
  if (is.null(commits) || !nrow(commits)) {
    return(character())
  }
  hit <- which(is_shift(commits$subject))
  if (!length(hit)) {
    return(character())
  }
  i <- hit[[1L]]
  if (!commits$date[[i]] %in% log_days) {
    return(sprintf(
      "commit %s (%s, %s) is a shift with no self-repair log row dated %s: append the row (dev/repair.R) or the day's blockers/hour and MTTR are short by one",
      commits$sha[[i]], commits$date[[i]], commits$subject[[i]], commits$date[[i]]
    ))
  }
  if (is.null(log_times) || is.null(log_commits)) {
    return(character())
  }
  row <- which(log_commits == commits$sha[[i]])
  if (!length(row)) {
    return(character())
  }
  at <- format(commits$time[[i]], "%Y-%m-%dT%H:%MZ", tz = "UTC")
  out <- character(0)
  for (j in row) {
    if (is.na(log_times[[j]])) {
      out <- c(out, sprintf(
        "the row for commit %s (%s) carries no offset: write the commit's UTC hour as YYYY-MM-DDTHH:MMZ",
        commits$sha[[i]], at
      ))
      next
    }
    mins <- round(as.numeric(difftime(log_times[[j]], commits$time[[i]], units = "mins")))
    if (abs(mins) > 120) {
      out <- c(out, sprintf(
        "the row for commit %s records %s, but the commit was made at %s (%d min apart): the journal's first cell is the commit's UTC hour",
        commits$sha[[i]], format(log_times[[j]], "%Y-%m-%dT%H:%MZ", tz = "UTC"), at, mins
      ))
    }
  }
  out
}

selftest <- function() {
  days <- c("2026-11-28", "2026-11-29")
  commit <- function(sha, date, subject, time = as.POSIXct(paste(date, "12:00:00"), tz = "UTC")) {
    data.frame(sha = sha, time = time, date = date, subject = subject, stringsAsFactors = FALSE)
  }
  # a fix on a logged day passes
  if (length(unlogged_shift(commit("aaa1111", "2026-11-29", "fix(gate) x"), days))) {
    stop("self-test: a fix with a row was refused", call. = FALSE)
  }
  # a fix on a day with no row fails and names the commit
  bad <- unlogged_shift(commit("bbb2222", "2026-11-30", "fix(gate) y"), days)
  if (length(bad) != 1L || !grepl("bbb2222", bad)) {
    stop("self-test: a fix with no row was not named", call. = FALSE)
  }
  # an older shift is not judged when the newest shift has its row
  two <- rbind(
    commit("ccc3333", "2026-11-29", "docs(roadmap): z"),
    commit("ddd4444", "2026-11-01", "fix(old) w")
  )
  if (length(unlogged_shift(two, days))) {
    stop("self-test: an old shift without a row was judged", call. = FALSE)
  }
  # a newer commit that is not a shift does not hide the newest shift
  plain <- rbind(
    commit("eee5555", "2026-11-30", "chore: docs"),
    commit("fff6666", "2026-11-30", "fix(gate) v")
  )
  if (length(unlogged_shift(plain, days)) != 1L) {
    stop("self-test: a non-shift commit hid the newest shift", call. = FALSE)
  }
  # a subject that only looks like a shift is not one
  if (length(unlogged_shift(commit("ggg7777", "2026-11-30", "fixture(gate) u"), days))) {
    stop("self-test: a non-shift subject was read as a shift", call. = FALSE)
  }
  # the row that names the newest shift must record that commit's UTC hour: a
  # row written from the local clock is three hours off and is named (ADR 0184)
  off <- unlogged_shift(
    commit("hhh8888", "2026-11-29", "fix(gate) t"),
    days, as.POSIXct("2026-11-29 15:00:00", tz = "UTC"), "hhh8888"
  )
  if (length(off) != 1L || !grepl("180 min apart", off, fixed = TRUE)) {
    stop("self-test: a row three hours from its commit was not named", call. = FALSE)
  }
  # the same row at the commit's hour passes
  if (length(unlogged_shift(
    commit("hhh8888", "2026-11-29", "fix(gate) t"),
    days, as.POSIXct("2026-11-29 12:10:00", tz = "UTC"), "hhh8888"
  ))) {
    stop("self-test: a row at its commit's hour was refused", call. = FALSE)
  }
  # a bare legacy hour cannot be compared, so it is named, not trusted
  bare <- unlogged_shift(
    commit("hhh8888", "2026-11-29", "fix(gate) t"),
    days, as.POSIXct(NA, tz = "UTC"), "hhh8888"
  )
  if (length(bare) != 1L || !grepl("no offset", bare, fixed = TRUE)) {
    stop("self-test: a row with no offset was trusted", call. = FALSE)
  }
  # a row for another commit is not compared with this one
  if (length(unlogged_shift(
    commit("hhh8888", "2026-11-29", "fix(gate) t"),
    days, as.POSIXct("2026-11-29 15:00:00", tz = "UTC"), "iii9999"
  ))) {
    stop("self-test: another commit's row was compared", call. = FALSE)
  }
  invisible(TRUE)
}

selftest()

if (!dir.exists(".git")) {
  message("  ok   no .git in this tree: a tarball has no shift; self-test passed")
  quit(status = 0L)
}

# The day a commit is filed under is the UTC day of its epoch.  A read that
# takes the host clock instead passes here and invents a day on a host ahead of
# UTC, so the rule is measured under a zone fourteen hours ahead (ADR 0198).
selftest_utc_day <- function() {
  old <- Sys.getenv("TZ", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("TZ") else Sys.setenv(TZ = old), add = TRUE)
  Sys.setenv(TZ = "Pacific/Kiritimati")
  read <- read_commits()
  if (is.null(read) || !nrow(read)) {
    stop("self-test: a git tree answered no commits", call. = FALSE)
  }
  if (!identical(read$date, format(read$time, "%Y-%m-%d", tz = "UTC"))) {
    stop("self-test: a commit's day came from the host clock, not its UTC epoch", call. = FALSE)
  }
  invisible(TRUE)
}

selftest_utc_day()

commits <- read_commits()
st <- repair_stats()
problems <- unlogged_shift(commits, st$days, st$times, st$commits)

if (length(problems)) {
  for (p in problems) {
    message("  fail ", p)
  }
  message("fail: ", length(problems), " shift(s) without a log row")
  quit(status = 1L)
}

newest <- commits[is_shift(commits$subject), , drop = FALSE][1L, , drop = FALSE]
message(
  "  ok   newest shift ", newest$sha, " (", newest$date, ") has a log row; self-test passed"
)
