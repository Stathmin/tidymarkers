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
#  roadmap names.  Its day is the committer date in UTC, the clock the log's
#  first cell already uses.  Only the newest shift is judged: older commits are
#  history the log was not written for, so a gate that reddens them forever
#  would be bypassed rather than obeyed.
#
#  Fails when:
#    - the newest `fix(` / `docs(roadmap` commit has no journal row dated its
#      own day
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

# Newest first, as `git log` prints.  `format-local` with TZ=UTC gives the same
# day the log's `YYYY-MM-DD HH:MM` (UTC) cell names.
read_commits <- function(n = 60L) {
  out <- suppressWarnings(system2(
    "git",
    c("log", paste0("-n", n), "--date=format-local:%Y-%m-%d", "--format=%h%x1f%cd%x1f%s"),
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
  data.frame(
    sha = vapply(parts, `[[`, character(1), 1L),
    date = vapply(parts, `[[`, character(1), 2L),
    subject = vapply(parts, `[[`, character(1), 3L),
    stringsAsFactors = FALSE
  )
}

# The whole rule, as a pure function: a commit frame (newest first) and the
# dates the log carries.  Returns the messages the gate prints.
unlogged_shift <- function(commits, log_days) {
  if (is.null(commits) || !nrow(commits)) {
    return(character())
  }
  hit <- which(is_shift(commits$subject))
  if (!length(hit)) {
    return(character())
  }
  i <- hit[[1L]]
  if (commits$date[[i]] %in% log_days) {
    return(character())
  }
  sprintf(
    "commit %s (%s, %s) is a shift with no self-repair log row dated %s: append the row (dev/repair.R) or the day's blockers/hour and MTTR are short by one",
    commits$sha[[i]], commits$date[[i]], commits$subject[[i]], commits$date[[i]]
  )
}

selftest <- function() {
  days <- c("2026-11-28", "2026-11-29")
  commit <- function(sha, date, subject) {
    data.frame(sha = sha, date = date, subject = subject, stringsAsFactors = FALSE)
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
  invisible(TRUE)
}

selftest()

if (!dir.exists(".git")) {
  message("  ok   no .git in this tree: a tarball has no shift; self-test passed")
  quit(status = 0L)
}

commits <- read_commits()
problems <- unlogged_shift(commits, repair_stats()$days)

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
