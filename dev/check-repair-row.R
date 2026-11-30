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
#  one whose subject begins with the verb `fix` or the scope `docs(roadmap`,
#  with or without a scope and a breaking marker: `fix:`, `fix(io):`,
#  `fix(io)!:` and `docs(roadmap,news):` are all the same shift, while
#  `fixture(` and `fixup!` are not (ZV277).  Its day is the committer date in
#  UTC, and the row that names it must record that commit's UTC hour
#  (`YYYY-MM-DDTHH:MMZ`): a bare hour has
#  no offset, and the measured history holds both local and UTC in that
#  spelling (ADR 0184).  Only the newest shift is judged: older commits are
#  history the log was not written for, so a gate that reddens them forever
#  would be bypassed rather than obeyed.
#
#  Fails when:
#    - no journal row names the newest `fix(` / `docs(roadmap` commit; a day
#      that already has a row is not evidence that this shift left one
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

# The two subjects the roadmap names as a shift.  The scope is optional and so
# is the breaking marker: 17 commits in this history spell a fix as `fix:` with
# no scope, and 7 spell the roadmap commit as `docs(roadmap,news):`; a prefix
# test on `fix(` saw neither (ZV277).  The verb still has to end there, so
# `fixture(...)` and `fixup!` are not shifts.
is_shift <- function(subject) {
  grepl("^fix(\\([^)]*\\))?!?(:|[[:space:]]|$)", subject) |
    grepl("^docs\\(roadmap[),+]", subject)
}

# A journal row names a commit by an abbreviation of it, and the abbreviation
# has no fixed length: 129 of 199 rows write seven hex digits, while
# `git log %h` grows to eight in this tree, so exact equality refused rows that
# did name their commit (ZV279).  An abbreviation is at least git's default
# seven characters, and it names the commit only as a prefix of the full id.
names_commit <- function(cell, sha) {
  nchar(cell) >= 7L & startsWith(sha, cell)
}

# Newest first, as `git log` prints.  The day is the UTC day of the committer
# epoch, never `git`'s local-time rendering: the log's `YYYY-MM-DD HH:MM` (UTC)
# cell is a UTC claim, and a host three hours ahead (or fourteen) dates the same
# commit on another day (ADR 0198).  The read has no commit cap: a shift older
# than the window was not judged, and the closing line said `NA` had a row
# (ADR 0199).
read_commits <- function() {
  out <- suppressWarnings(system2(
    "git",
    c("log", "--format=%h%x1f%ct%x1f%s"),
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

# The whole rule, as a pure function: a commit frame (newest first), and the
# hours and commit cells of the log's rows.  Returns the messages the gate
# prints.
#
# A row is evidence only when it names the commit it measured.  The rule used to
# accept any row dated the commit's day, so a fix made on a day that already had
# a row passed with no row of its own (found on the ZV266 commit, ADR 0199).
# With the naming row in hand the hour it records is a claim about a commit
# whose own UTC time is in git: the two must agree.  A row that carries no
# offset cannot be compared and is named instead of trusted -- the measured
# history holds both local and UTC hours under the same bare spelling (ADR 0184).
unlogged_shift <- function(commits, log_times = NULL, log_commits = NULL) {
  if (is.null(commits) || !nrow(commits)) {
    return(character())
  }
  hit <- which(is_shift(commits$subject))
  if (!length(hit)) {
    return(character())
  }
  i <- hit[[1L]]
  if (is.null(log_commits)) {
    return(character())
  }
  row <- which(names_commit(log_commits, commits$sha[[i]]))
  if (!length(row)) {
    return(sprintf(
      "commit %s (%s, %s) is the newest shift and no log row names it: append the row (dev/repair.R --commit %s) or the day's blockers/hour and MTTR are short by one",
      commits$sha[[i]], commits$date[[i]], commits$subject[[i]], commits$sha[[i]]
    ))
  }
  if (is.null(log_times)) {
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
  commit <- function(sha, date, subject, time = as.POSIXct(paste(date, "12:00:00"), tz = "UTC")) {
    data.frame(sha = sha, time = time, date = date, subject = subject, stringsAsFactors = FALSE)
  }
  # a shift whose own row names it passes
  if (length(unlogged_shift(
    commit("aaa1111", "2026-11-29", "fix(gate) x"),
    as.POSIXct("2026-11-29 12:00:00", tz = "UTC"), "aaa1111"
  ))) {
    stop("self-test: a fix with its own row was refused", call. = FALSE)
  }
  # a fix on a day the log already has rows for fails when none names it: the
  # day is not the evidence, the row is (ADR 0199)
  bad <- unlogged_shift(
    commit("bbb2222", "2026-11-29", "fix(gate) y"),
    as.POSIXct("2026-11-29 12:00:00", tz = "UTC"), "bbb2222"
  )
  if (length(bad) != 0L) {
    stop("self-test: a row that names the fix was refused", call. = FALSE)
  }
  unnamed <- unlogged_shift(
    commit("bbb2222", "2026-11-29", "fix(gate) y"),
    as.POSIXct("2026-11-29 12:00:00", tz = "UTC"), "ccc3333"
  )
  if (length(unnamed) != 1L || !grepl("bbb2222", unnamed, fixed = TRUE)) {
    stop("self-test: a shift no row names was not named", call. = FALSE)
  }
  # an older shift is not judged when the newest shift has its row
  two <- rbind(
    commit("ccc3333", "2026-11-29", "docs(roadmap): z"),
    commit("ddd4444", "2026-11-01", "fix(old) w")
  )
  if (length(unlogged_shift(two, NULL, "ccc3333"))) {
    stop("self-test: an old shift without a row was judged", call. = FALSE)
  }
  # a newer commit that is not a shift does not hide the newest shift
  plain <- rbind(
    commit("eee5555", "2026-11-30", "chore: docs"),
    commit("fff6666", "2026-11-30", "fix(gate) v")
  )
  if (length(unlogged_shift(plain, NULL, character(0))) != 1L) {
    stop("self-test: a non-shift commit hid the newest shift", call. = FALSE)
  }
  # every spelling of the shift verb is a shift, and nothing else is (ZV277):
  # the scope, the breaking marker and the colon are each optional, while a
  # verb that only starts with the same letters (`fixture`, `fixup!`) is not one
  for (subject in c(
    "fix: a bare scope", "fix!: a breaking fix", "fix(io): scoped",
    "fix(io)!: scoped breaking", "fix(io) no colon in the subject",
    "docs(roadmap,news): close two"
  )) {
    if (length(unlogged_shift(commit("jjj0000", "2026-11-30", subject), NULL, character(0))) != 1L) {
      stop("self-test: the shift `", subject, "` was not read as one", call. = FALSE)
    }
  }
  for (subject in c("fixture(gate) u", "fixup! amend", "fixes a typo", "docs(adr): 0208")) {
    if (length(unlogged_shift(commit("kkk0000", "2026-11-30", subject), NULL, character(0)))) {
      stop("self-test: `", subject, "` was read as a shift", call. = FALSE)
    }
  }
  # a row may name the commit by a shorter abbreviation than `%h` (ZV279)
  if (length(unlogged_shift(
    commit("ddd44444", "2026-11-29", "fix(gate) z"),
    as.POSIXct("2026-11-29 12:00:00", tz = "UTC"), "ddd44444"
  )) || length(unlogged_shift(
    commit("ddd44444", "2026-11-29", "fix(gate) z"),
    as.POSIXct("2026-11-29 12:00:00", tz = "UTC"), "ddd4444"
  ))) {
    stop("self-test: an abbreviation of the commit was not read as its name", call. = FALSE)
  }
  if (!length(unlogged_shift(
    commit("ddd44444", "2026-11-29", "fix(gate) z"),
    as.POSIXct("2026-11-29 12:00:00", tz = "UTC"), "ddd44"
  ))) {
    stop("self-test: a five-digit cell was read as a commit name", call. = FALSE)
  }
  # the row that names the newest shift must record that commit's UTC hour: a
  # row written from the local clock is three hours off and is named (ADR 0184)
  off <- unlogged_shift(
    commit("hhh8888", "2026-11-29", "fix(gate) t"),
    as.POSIXct("2026-11-29 15:00:00", tz = "UTC"), "hhh8888"
  )
  if (length(off) != 1L || !grepl("180 min apart", off, fixed = TRUE)) {
    stop("self-test: a row three hours from its commit was not named", call. = FALSE)
  }
  # the same row at the commit's hour passes
  if (length(unlogged_shift(
    commit("hhh8888", "2026-11-29", "fix(gate) t"),
    as.POSIXct("2026-11-29 12:10:00", tz = "UTC"), "hhh8888"
  ))) {
    stop("self-test: a row at its commit's hour was refused", call. = FALSE)
  }
  # a bare legacy hour cannot be compared, so it is named, not trusted
  bare <- unlogged_shift(
    commit("hhh8888", "2026-11-29", "fix(gate) t"),
    as.POSIXct(NA, tz = "UTC"), "hhh8888"
  )
  if (length(bare) != 1L || !grepl("no offset", bare, fixed = TRUE)) {
    stop("self-test: a row with no offset was trusted", call. = FALSE)
  }
  # the newest shift with no commit cell at all is refused, not skipped
  if (length(unlogged_shift(commit("iii9999", "2026-11-29", "fix(gate) s"), NULL, character(0))) != 1L) {
    stop("self-test: a shift with no naming row passed", call. = FALSE)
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
# UTC, so the rule is measured under a zone fourteen hours ahead.  The read must
# also cover the whole history: a window that stops short of the newest shift
# answered `NA` where a commit belonged (ADR 0198, 0199).
selftest_history <- function() {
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
  total <- suppressWarnings(system2("git", c("rev-list", "--count", "HEAD"), stdout = TRUE))
  if (is.null(attr(total, "status")) && length(total) &&
    nrow(read) != as.integer(total[[1L]])) {
    stop("self-test: the read stopped at ", nrow(read), " of ", total[[1L]],
      " commits",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

selftest_history()

commits <- read_commits()
st <- repair_stats()
problems <- unlogged_shift(commits, st$times, st$commits)

if (length(problems)) {
  for (p in problems) {
    message("  fail ", p)
  }
  message("fail: ", length(problems), " shift(s) without a log row")
  quit(status = 1L)
}

shifts <- commits[is_shift(commits$subject), , drop = FALSE]
# A tree whose history holds no shift has nothing to judge; say so instead of
# printing the `NA` a zero-row subset yields (ADR 0199).
if (!nrow(shifts)) {
  message("  ok   no shift commit in this tree's history; self-test passed")
  quit(status = 0L)
}
newest <- shifts[1L, , drop = FALSE]
message(
  "  ok   newest shift ", newest$sha, " (", newest$date, ") has a log row; self-test passed"
)
