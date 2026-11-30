#!/usr/bin/env Rscript
# =============================================================================
#  dev/metrics.R  --  run metrics: writer, validator and daily report
# =============================================================================
#  Contract: docs/plans/2026-11-27-integration-3day.md §0.1 and ADR 0011 §5.
#  One JSONL file per run, one object per stage, numbers and ids only.  There is
#  no free text: `prompt`, `content` and `sequence` are not fields, so a file
#  carrying them fails `--check` instead of becoming a debugging note.
#
#      Rscript dev/metrics.R --emit --run baseline-15a3c41 --stage design \
#          --object scenario:J2 --ms 9123 --status ok
#      Rscript dev/metrics.R --check 2026-11-27
#      Rscript dev/metrics.R --report 2026-11-27
#      Rscript dev/metrics.R --baseline 2026-11-27
#
#  Base R + jsonlite only: the gate runs before the package is loaded.
# =============================================================================

STAGES <- c(
  "scenario", "ingest", "design", "specificity", "thermo", "checks",
  "artefact", "mcp", "gate", "repair"
)
STATUSES <- c("ok", "warn", "fail", "skip", "error")
LANGUAGES <- c("en", "ru", "und")
FIELDS <- c(
  "run_id", "stage", "object_id", "duration_ms", "status", "retries",
  "tokens_in", "tokens_out", "cost_usd", "cache_hit", "queue_depth",
  "gpu_util", "language"
)

root_dir <- function() {
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) {
    return(dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))))
  }
  getwd()
}

metrics_dir <- function(root = root_dir()) file.path(root, "data", "metrics")

arg_value <- function(args, key, default = NULL) {
  i <- match(key, args)
  if (is.na(i)) {
    return(default)
  }
  if (i == length(args) || startsWith(args[[i + 1L]], "--")) {
    return(TRUE)
  }
  args[[i + 1L]]
}

as_int <- function(x, field) {
  if (is.null(x) || is.na(x) || identical(x, "null") || identical(x, "NA")) {
    return(NA_integer_)
  }
  n <- suppressWarnings(as.numeric(x))
  if (is.na(n) || n < 0 || n != floor(n)) {
    stop(field, " must be a non-negative integer", call. = FALSE)
  }
  as.integer(n)
}

as_num <- function(x) {
  if (is.null(x) || is.na(x) || identical(x, "null") || identical(x, "NA")) {
    return(NA_real_)
  }
  suppressWarnings(as.numeric(x))
}

# --- one row ----------------------------------------------------------------

# Build a row in the contract's field order.  Unknown arguments are ignored on
# purpose: the command line is not the schema, `validate_row()` is.
metrics_row <- function(run_id, stage, object_id, duration_ms,
                        status = "ok", retries = 0L, tokens_in = NA_integer_,
                        tokens_out = NA_integer_, cost_usd = NA_real_,
                        cache_hit = FALSE, queue_depth = 0L, gpu_util = NA_real_,
                        language = "und") {
  list(
    run_id = as.character(run_id),
    stage = as.character(stage),
    object_id = as.character(object_id),
    duration_ms = as_int(duration_ms, "duration_ms"),
    status = as.character(status),
    retries = as_int(retries, "retries"),
    tokens_in = as_int(tokens_in, "tokens_in"),
    tokens_out = as_int(tokens_out, "tokens_out"),
    cost_usd = as_num(cost_usd),
    cache_hit = isTRUE(cache_hit),
    queue_depth = as_int(queue_depth, "queue_depth"),
    gpu_util = as_num(gpu_util),
    language = as.character(language)
  )
}

# A row is valid when it has exactly the contract's keys and each value is in
# range.  `object_id` is an id, not text: no spaces, quotes or long ACGT runs.
# A field the contract calls an integer is one here: `1.5` is not "close
# enough", and `gpu_util` is a fraction, not a percentage (ADR 0040).
is_count <- function(x) {
  length(x) == 1L && !is.na(x) && is.finite(x) && x >= 0 && x == floor(x)
}
is_optional_count <- function(x) {
  is.null(x) || (length(x) == 1L && (is.na(x) || is_count(x)))
}
validate_row <- function(row, where = "row") {
  problems <- character()
  keys <- names(row)
  if (!setequal(keys, FIELDS)) {
    extra <- setdiff(keys, FIELDS)
    missing <- setdiff(FIELDS, keys)
    if (length(extra)) problems <- c(problems, paste0(where, ": unknown field(s) ", paste(extra, collapse = ", ")))
    if (length(missing)) problems <- c(problems, paste0(where, ": missing field(s) ", paste(missing, collapse = ", ")))
    return(problems)
  }
  add <- function(cond, msg) if (!isTRUE(cond)) problems <<- c(problems, paste0(where, ": ", msg))

  add(
    length(row$run_id) == 1L && nzchar(row$run_id) && !grepl("[[:space:]]", row$run_id),
    "run_id must be one non-empty token"
  )
  add(
    length(row$stage) == 1L && row$stage %in% STAGES,
    paste0("stage must be one of ", paste(STAGES, collapse = ", "))
  )
  add(
    length(row$object_id) == 1L && grepl("^[A-Za-z0-9_:.@/+<>-]{1,120}$", row$object_id),
    "object_id must be an id (letters, digits, _ : . @ / + < > -), at most 120 chars"
  )
  add(
    !(nchar(row$object_id) > 60L && grepl("^[ACGTNacgtn]+$", row$object_id)),
    "object_id looks like a nucleotide sequence"
  )
  add(
    is_count(row$duration_ms),
    "duration_ms must be a non-negative integer"
  )
  add(
    length(row$status) == 1L && row$status %in% STATUSES,
    paste0("status must be one of ", paste(STATUSES, collapse = ", "))
  )
  add(
    is_count(row$retries),
    "retries must be a non-negative integer"
  )
  add(
    is_optional_count(row$tokens_in),
    "tokens_in must be null or a non-negative integer"
  )
  add(
    is_optional_count(row$tokens_out),
    "tokens_out must be null or a non-negative integer"
  )
  add(
    is.null(row$cost_usd) || (length(row$cost_usd) == 1L && (is.na(row$cost_usd) || (is.finite(row$cost_usd) && row$cost_usd >= 0))),
    "cost_usd must be null or a finite non-negative number"
  )
  add(
    is.logical(row$cache_hit) && length(row$cache_hit) == 1L && !is.na(row$cache_hit),
    "cache_hit must be TRUE or FALSE"
  )
  add(
    is_count(row$queue_depth),
    "queue_depth must be a non-negative integer"
  )
  add(
    is.null(row$gpu_util) || (length(row$gpu_util) == 1L && (is.na(row$gpu_util) || (is.finite(row$gpu_util) && row$gpu_util >= 0 && row$gpu_util <= 1))),
    "gpu_util must be null or a fraction in [0, 1]"
  )
  add(
    length(row$language) == 1L && row$language %in% LANGUAGES,
    paste0("language must be one of ", paste(LANGUAGES, collapse = ", "))
  )
  problems
}

row_json <- function(row) {
  as.character(jsonlite::toJSON(row, auto_unbox = TRUE, null = "null", na = "null", digits = NA))
}

write_rows <- function(rows, path) {
  bad <- unlist(lapply(seq_along(rows), function(i) validate_row(rows[[i]], paste0(basename(path), ":", i))))
  if (length(bad)) {
    stop(paste(bad, collapse = "\n"), call. = FALSE)
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(vapply(rows, row_json, character(1)), path, useBytes = TRUE)
  invisible(path)
}

append_row <- function(row, path) {
  bad <- validate_row(row, basename(path))
  if (length(bad)) stop(paste(bad, collapse = "\n"), call. = FALSE)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  cat(row_json(row), "\n", file = path, sep = "", append = TRUE)
  invisible(path)
}

read_rows <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  lapply(seq_along(lines), function(i) {
    row <- tryCatch(
      jsonlite::fromJSON(lines[[i]], simplifyVector = FALSE),
      error = function(e) structure(list(), bad_line = conditionMessage(e))
    )
    if (length(row) == 0L) {
      list(row = NULL, error = paste0(basename(path), ":", i, ": not JSON (", attr(row, "bad_line"), ")"))
    } else {
      list(row = row, error = NULL)
    }
  })
}

files_for <- function(date, dir = metrics_dir()) {
  if (!dir.exists(dir)) {
    return(character())
  }
  list.files(dir, pattern = paste0("^", date, "-.*[.]jsonl$"), full.names = TRUE)
}

check_date <- function(date, dir = metrics_dir()) {
  files <- files_for(date, dir)
  if (!length(files)) {
    return(list(files = files, rows = 0L, problems = paste0("no metrics file for ", date, " in ", dir)))
  }
  problems <- character()
  total <- 0L
  for (f in files) {
    parsed <- read_rows(f)
    errs <- vapply(parsed, function(p) p$error %||% NA_character_, character(1))
    problems <- c(problems, errs[!is.na(errs)])
    for (p in parsed) {
      if (!is.null(p$row)) {
        total <- total + 1L
        problems <- c(problems, validate_row(p$row, basename(f)))
      }
    }
  }
  list(files = files, rows = total, problems = unique(problems))
}

# --- report -----------------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

nearest_rank <- function(x, p) {
  x <- sort(x[!is.na(x)])
  if (!length(x)) {
    return(NA_real_)
  }
  x[[max(1L, ceiling(p * length(x)))]]
}

pct <- function(x, n) if (!n) NA_real_ else 100 * sum(as.logical(x)) / n

rows_as_df <- function(rows) {
  if (!length(rows)) {
    return(data.frame(
      run_id = character(), stage = character(), object_id = character(),
      duration_ms = numeric(), status = character(), retries = numeric(),
      tokens_in = numeric(), tokens_out = numeric(), cost_usd = numeric(),
      cache_hit = logical(), queue_depth = numeric(), gpu_util = numeric(),
      language = character(), stringsAsFactors = FALSE
    ))
  }
  data.frame(
    run_id = vapply(rows, function(r) as.character(r$run_id), character(1)),
    stage = vapply(rows, function(r) as.character(r$stage), character(1)),
    object_id = vapply(rows, function(r) as.character(r$object_id), character(1)),
    duration_ms = vapply(rows, function(r) as.numeric(r$duration_ms), numeric(1)),
    status = vapply(rows, function(r) as.character(r$status), character(1)),
    retries = vapply(rows, function(r) as.numeric(r$retries), numeric(1)),
    tokens_in = vapply(rows, function(r) as.numeric(r$tokens_in %||% NA_real_), numeric(1)),
    tokens_out = vapply(rows, function(r) as.numeric(r$tokens_out %||% NA_real_), numeric(1)),
    cost_usd = vapply(rows, function(r) as.numeric(r$cost_usd %||% NA_real_), numeric(1)),
    cache_hit = vapply(rows, function(r) isTRUE(r$cache_hit), logical(1)),
    queue_depth = vapply(rows, function(r) as.numeric(r$queue_depth), numeric(1)),
    gpu_util = vapply(rows, function(r) as.numeric(r$gpu_util %||% NA_real_), numeric(1)),
    language = vapply(rows, function(r) as.character(r$language), character(1)),
    stringsAsFactors = FALSE
  )
}

REPAIR_STATUSES <- c("open", "fixed", "bypassed", "quarantined", "watchdog")

# The table's own header: time, blocker, class, action, result, commit,
# attempt, status, next task.
REPAIR_LOG_CELLS <- 9L

# The first cell names an hour: `2026-11-29T12:33Z` is UTC.  Older rows were
# written as a bare `2026-11-29 15:55` with no offset, and the file holds both
# the operator's local clock and UTC in that spelling, so a bare hour is not an
# instant and is not guessed at (ADR 0184).  Anything that is neither spelling
# is `NA` and named by the gate.
LOG_LEGACY_TIME <- "^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}$"
LOG_UTC_TIME <- "^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}Z$"

log_time <- function(x) {
  out <- rep(as.POSIXct(NA, tz = "UTC"), length(x))
  utc <- grepl(LOG_UTC_TIME, x)
  if (any(utc)) {
    out[utc] <- as.POSIXct(sub("Z$", "", x[utc]),
      format = "%Y-%m-%dT%H:%M", tz = "UTC"
    )
  }
  out
}

# The commit cell names the commit the row is about.  Markdown writes a code
# span in backticks, and 49 rows in the journal carry `` `abc1234` `` rather
# than a bare SHA; a reader that compares the raw cell to a commit id sees no
# commit at all and calls the shift unlogged (ZV278).  Ticks and angle brackets
# are markdown around the name, not part of it, so they are stripped here, once,
# beside the hour reader.
log_commit <- function(x) {
  out <- trimws(x)
  out <- sub("^[`<]+", "", out)
  sub("[`>]+$", "", out)
}

# `up_to` is the report's date: a report for 2026-11-28 counts the log as it
# stood at the end of that day, not as it stands when the report is written.
# A log that is only appended to then gives the same numbers on every rerun.
repair_stats <- function(log_path = file.path(root_dir(), "docs", "plans", "self-repair-log.md"),
                         up_to = NULL) {
  empty <- list(
    rows = 0L, fixed = 0L, bypassed = 0L, quarantined = 0L, open = 0L,
    malformed = 0L, unknown = 0L, no_date = 0L, days = character(0),
    malformed_lines = integer(0),
    malformed_cells = integer(0), unknown_lines = integer(0), no_date_lines = integer(0),
    times = as.POSIXct(character(0), tz = "UTC"), commits = character(0),
    time_na = 0L, time_lines = integer(0)
  )
  if (!file.exists(log_path)) {
    return(empty)
  }
  lines <- readLines(log_path, warn = FALSE)
  # the body of the table is every `|` line except the table's first line (the
  # header, by markdown definition) and the rule under it. Selecting rows by a
  # leading digit hid a hand-written row whose time cell began with a word: it
  # was not counted, not refused, and the gate stayed green — the same hole
  # ADR 0168 closes for a row the reader cannot split.
  pipes <- grep("^\\|", lines)
  idx <- setdiff(pipes, c(pipes[1L], grep("^\\|[ *:|-]+\\|?\\s*$", lines)))
  rows <- lines[idx]
  # the first cell is `YYYY-MM-DD HH:MM`; a row without one cannot be placed
  # in a day, so it is named by check_repair_log() instead of being dated by
  # guess. `has_day` is separate from `keep`: a row dated after `up_to` is
  # simply not written yet, a row with no date is a row the reader refuses.
  day <- substr(trimws(sub("^\\|", "", rows)), 1L, 10L)
  has_day <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", day)
  keep <- if (is.null(up_to)) rep(TRUE, length(rows)) else has_day & day <= up_to
  sel <- idx[keep]
  # `dev/repair.R` escapes a pipe inside a cell as `\|` for the markdown
  # table; splitting on every pipe turned six well-formed rows into
  # "malformed" and dropped them from the status counts.
  cells <- strsplit(rows[keep], "(?<!\\\\)\\|", perl = TRUE)
  # the header has nine cells and a leading empty one; a short row would put
  # `next task` where the status belongs, so it is named and left out, not
  # silently counted as an unknown status or allowed to crash the report.
  # The line number is kept: a row the report cannot read is a row the gate
  # has to name, or the day's self-repair numbers are a partial count.
  whole <- lengths(cells) == REPAIR_LOG_CELLS + 1L
  status <- vapply(cells[whole], function(x) trimws(x[[9]]), character(1))
  unknown <- !status %in% REPAIR_STATUSES
  # the hour is the only handle on when a shift ran, so it is parsed exactly
  # once here.  A bare legacy time has no instant by declaration; a cell that is
  # neither spelling has no hour and is named by the gate beside a row that
  # names no date (the two failures are the same refused row, so a dateless row
  # is named once, by its date).
  time_cell <- vapply(cells[whole], function(x) trimws(x[[2L]]), character(1))
  times <- log_time(time_cell)
  # a bare spelling still has to be a real hour (25:99 is not), even though it
  # carries no offset and therefore no instant
  bare_ok <- grepl(LOG_LEGACY_TIME, time_cell) &
    !is.na(as.POSIXct(time_cell, tz = "UTC", format = "%Y-%m-%d %H:%M"))
  bad_time <- is.na(times) & !bare_ok & has_day[keep][whole]
  list(
    rows = sum(keep),
    fixed = sum(status == "fixed"),
    bypassed = sum(status == "bypassed"),
    quarantined = sum(status == "quarantined"),
    open = sum(status == "open"),
    malformed = sum(!whole),
    unknown = sum(unknown),
    no_date = sum(!has_day),
    # the days a row can be placed in: `dev/check-repair-row.R` asks whether the
    # newest shift has one, so the set comes from this reader, not a copy of it
    days = day[keep & has_day],
    malformed_lines = sel[!whole],
    malformed_cells = lengths(cells)[!whole] - 1L,
    unknown_lines = sel[whole][unknown],
    no_date_lines = idx[!has_day],
    times = times,
    commits = log_commit(vapply(cells[whole], function(x) trimws(x[[7L]]), character(1))),
    time_na = sum(bad_time),
    time_lines = sel[whole][bad_time]
  )
}

# The self-repair log is the evidence that no blocker stopped the lane
# (ADR 0012), so a row the reader cannot split is a refused row, not a footnote
# in a generated report.
check_repair_log <- function(log_path = file.path(root_dir(), "docs", "plans", "self-repair-log.md")) {
  s <- repair_stats(log_path)
  problems <- character(0)
  for (i in seq_along(s$malformed_lines)) {
    problems <- c(problems, sprintf(
      "self-repair log line %d has %d cells, not %d: a pipe inside a cell is written \\|",
      s$malformed_lines[[i]], s$malformed_cells[[i]], REPAIR_LOG_CELLS
    ))
  }
  for (i in seq_along(s$unknown_lines)) {
    problems <- c(problems, sprintf(
      "self-repair log line %d names an unknown status (one of %s)",
      s$unknown_lines[[i]], paste(REPAIR_STATUSES, collapse = ", ")
    ))
  }
  for (i in seq_along(s$no_date_lines)) {
    problems <- c(problems, sprintf(
      "self-repair log line %d names no start time: the first cell is YYYY-MM-DD HH:MM",
      s$no_date_lines[[i]]
    ))
  }
  for (i in seq_along(s$time_lines)) {
    problems <- c(problems, sprintf(
      paste0(
        "self-repair log line %d names an hour the reader cannot parse: write ",
        "YYYY-MM-DDTHH:MMZ (UTC); a bare YYYY-MM-DD HH:MM is a legacy row with no offset"
      ),
      s$time_lines[[i]]
    ))
  }
  problems
}

# A scanner that stopped splitting, or a reader that stopped naming its line,
# would leave both gates green; this proves both on a fixture every run.
selftest_repair <- function() {
  path <- tempfile(fileext = ".md")
  on.exit(unlink(path), add = TRUE)
  writeLines(c(
    "| time | blocker | class | action | result | commit | attempt | status | next |",
    "| 2026-01-01 00:00 | a blocker | logic | fix | `a \\| b` | abc1234 | 1 | fixed | next |",
    "| 2026-01-01 00:01 | a blocker | logic | fix | fix | abc1234 | 1 | fixed | next |",
    "| 2026-01-01 00:02 | an unescaped `a | b` cell | logic | fix | `a | b` | abc1234 | 1 | fixed | next |",
    "| 2026-01-01 00:03 | a status nobody can act on | logic | fix | fix | abc1234 | 1 | maybe | next |"
  ), path)
  s <- repair_stats(path)
  if (s$rows != 4L || s$malformed != 1L || s$malformed_lines != 4L ||
    s$malformed_cells != 11L || s$unknown != 1L || s$unknown_lines != 5L) {
    stop("self-test: the repair-log reader miscounted a fixture row", call. = FALSE)
  }
  if (length(check_repair_log(path)) != 2L) {
    stop("self-test: the repair-log gate did not name both refused rows", call. = FALSE)
  }
  # a report for a day counts the log as it stood at the end of that day: a row
  # written the next day must not move yesterday's numbers, and a row with no
  # start time must be named rather than dated by guess.
  writeLines(c(
    "| time | blocker | class | action | result | commit | attempt | status | next |",
    "| 2026-01-01 09:00 | first | logic | fix | fix | abc1234 | 1 | fixed | next |",
    "| 2026-01-02 09:00 | second | logic | fix | fix | abc1234 | 1 | open | next |",
    "| 2026-1-3 09:00 | undated | logic | fix | fix | abc1234 | 1 | open | next |"
  ), path)
  d <- repair_stats(path, up_to = "2026-01-01")
  if (d$rows != 1L || d$fixed != 1L || d$open != 0L || d$no_date != 1L ||
    d$no_date_lines != 4L) {
    stop("self-test: the repair-log reader did not stop at the report date", call. = FALSE)
  }
  if (!any(grepl("names no start time", check_repair_log(path), fixed = TRUE))) {
    stop("self-test: the repair-log gate did not name a row with no start time", call. = FALSE)
  }
  # the hour names its offset: `...Z` is an instant, a bare legacy time is not,
  # and a cell that is neither is named rather than dated by guess.
  writeLines(c(
    "| time | blocker | class | action | result | commit | attempt | status | next |",
    "| 2026-01-01 00:00 | bare | logic | fix | fix | abc1234 | 1 | fixed | next |",
    "| 2026-01-01T00:10Z | utc | logic | fix | fix | abc1234 | 1 | fixed | next |",
    "| 2026-01-01 25:99 | not a time | logic | fix | fix | abc1234 | 1 | fixed | next |"
  ), path)
  t <- repair_stats(path)
  hours <- format(t$times, "%Y-%m-%dT%H:%M", tz = "UTC")
  if (length(hours) != 3L || !is.na(hours[[1L]]) ||
    hours[[2L]] != "2026-01-01T00:10" || !is.na(hours[[3L]])) {
    stop("self-test: the log's hour was not read as written", call. = FALSE)
  }
  if (t$time_na != 1L || length(t$time_lines) != 1L ||
    !grepl("cannot parse", paste(check_repair_log(path), collapse = " "), fixed = TRUE)) {
    stop("self-test: the repair-log gate did not name an unreadable hour", call. = FALSE)
  }
  invisible(TRUE)
}

route_of <- function(object_id) {
  m <- regmatches(tolower(object_id), regexec("^scenario:(j[1-7])(:|$)", tolower(object_id)))
  out <- vapply(m, function(x) if (length(x) > 1L) x[[2L]] else "core", character(1))
  out
}

summary_of <- function(df) {
  stages <- lapply(STAGES, function(s) {
    d <- df[df$stage == s, , drop = FALSE]
    n <- nrow(d)
    list(
      stage = s, n = n,
      p50 = if (n >= 20L) nearest_rank(d$duration_ms, 0.50) else NA_real_,
      p95 = if (n >= 20L) nearest_rank(d$duration_ms, 0.95) else NA_real_,
      fail_share = if (n) pct(d$status %in% c("fail", "error"), n) else NA_real_,
      cost = if (n && !all(is.na(d$cost_usd))) sum(d$cost_usd, na.rm = TRUE) else NA_real_,
      run_ids = sort(unique(d$run_id))
    )
  })
  # a gate cell is one stage on one route: pooling routes changes the sample
  cell_key <- paste(df$stage, route_of(df$object_id), sep = "|")
  cells <- lapply(sort(unique(cell_key)), function(k) {
    d <- df[cell_key == k, , drop = FALSE]
    n <- nrow(d)
    list(
      stage = d$stage[[1L]], route = sub("^[^|]*\\|", "", k), n = n,
      p95 = if (n >= 20L) nearest_rank(d$duration_ms, 0.95) else NA_real_,
      run_ids = sort(unique(d$run_id))
    )
  })
  routes <- lapply(paste0("J", 1:7), function(j) {
    d <- df[grepl(paste0("^scenario:", tolower(j), "(:|$)"), tolower(df$object_id)), , drop = FALSE]
    runs <- length(unique(d$run_id))
    # the local engines are unmetered: a route that ran costs 0, not `n/a`
    list(
      route = j, runs = runs,
      cost_per_run = if (!runs) {
        NA_real_
      } else {
        if (all(is.na(d$cost_usd))) 0 else sum(d$cost_usd, na.rm = TRUE) / runs
      }
    )
  })
  list(
    stages = stages, routes = routes, cells = cells, rows = nrow(df),
    runs = length(unique(df$run_id)),
    fail_share = if (nrow(df)) pct(df$status %in% c("fail", "error"), nrow(df)) else NA_real_,
    cache_hit_rate = if (nrow(df)) 100 * mean(df$cache_hit) else NA_real_,
    queue_p95 = nearest_rank(df$queue_depth, 0.95)
  )
}

fmt <- function(x, digits = 1) if (is.na(x)) "n/a" else formatC(x, format = "f", digits = digits)

report_md <- function(date, dir = metrics_dir(), baseline = NULL,
                      repair_log = file.path(root_dir(), "docs", "plans", "self-repair-log.md")) {
  chk <- check_date(date, dir)
  if (length(chk$problems)) {
    stop(paste(chk$problems, collapse = "\n"), call. = FALSE)
  }
  rows <- unlist(lapply(chk$files, function(f) lapply(read_rows(f), `[[`, "row")), recursive = FALSE)
  df <- rows_as_df(rows)
  s <- summary_of(df)
  rep_stats <- repair_stats(repair_log, up_to = date)
  failures <- sum(df$status %in% c("fail", "error"))

  base <- NULL
  base_path <- baseline %||% file.path(dir, "baseline.json")
  if (file.exists(base_path)) base <- jsonlite::fromJSON(base_path, simplifyVector = FALSE)

  out <- c(
    paste0("# Run metrics — ", date),
    "",
    paste0("Files: ", length(chk$files), "; rows: ", s$rows, "; runs: ", s$runs, "."),
    ""
  )
  out <- c(out, "## Stages", "", "| stage | n | p50 ms | p95 ms | fail share % | cost USD | delta p95 |", "| --- | --- | --- | --- | --- | --- | --- |")
  for (st in s$stages) {
    delta <- "n/a"
    if (!is.null(base)) {
      b <- Filter(function(x) identical(x$stage, st$stage), base$stages)
      bp <- if (length(b)) b[[1L]]$p95 else NULL
      if (is.null(bp)) bp <- NA_real_
      if (!is.na(bp) && !is.na(st$p95)) {
        delta <- fmt(100 * (st$p95 / bp - 1))
      } else if (is.na(st$p95)) {
        delta <- "not_run"
      }
    }
    note <- if (st$n && st$n < 20L) "insufficient_n" else fmt(st$p50, 0)
    if (is.na(st$p95)) {
      out <- c(out, sprintf("| %s | %d | %s | insufficient_n | %s | %s | %s |", st$stage, st$n, note, fmt(st$fail_share), fmt(st$cost, 2), delta))
    } else {
      out <- c(out, sprintf("| %s | %d | %s | %s | %s | %s | %s |", st$stage, st$n, fmt(st$p50, 0), fmt(st$p95, 0), fmt(st$fail_share), fmt(st$cost, 2), delta))
    }
  }
  out <- c(out, "", "## Routes J1–J7", "", "| route | runs | cost per run USD |", "| --- | --- | --- |")
  for (r in s$routes) {
    out <- c(out, sprintf("| %s | %d | %s |", r$route, r$runs, if (r$runs && !is.na(r$cost_per_run)) fmt(r$cost_per_run, 4) else "not_run"))
  }
  # --- gate: a comparable cell only ----------------------------------------
  gate <- list()
  gate_failed <- FALSE
  if (is.null(base)) {
    gate <- list(list(stage = "-", route = "-", status = "not_run", reason = "no baseline.json"))
  } else if (is.null(base$cells) || !length(base$cells)) {
    gate <- list(list(
      stage = "-", route = "-", status = "not_run",
      reason = "baseline predates per-route cells; rerun --baseline"
    ))
  } else {
    for (b in base$cells) {
      cur <- Filter(
        function(x) identical(x$stage, b$stage) && identical(x$route, b$route),
        s$cells
      )
      if (!length(cur)) {
        gate[[length(gate) + 1L]] <- list(
          stage = b$stage, route = b$route, status = "not_run", reason = "no current rows"
        )
        next
      }
      cur <- cur[[1L]]
      bruns <- sort(unlist(b$run_ids %||% character()))
      status <- "not_run"
      reason <- sprintf("n %d vs baseline %d", cur$n, b$n)
      if (!length(bruns) || !identical(bruns, cur$run_ids)) {
        reason <- sprintf(
          "run sets differ: baseline %s, current %s",
          paste(bruns, collapse = ","), paste(cur$run_ids, collapse = ",")
        )
      } else if (cur$n < 20L || b$n < 20L) {
        reason <- sprintf("n %d vs baseline %d", cur$n, b$n)
      } else if (!is.na(cur$p95) && !is.na(b$p95) && cur$p95 > b$p95) {
        status <- "fail"
        gate_failed <- TRUE
        reason <- sprintf("p95 %.0f > %.0f", cur$p95, b$p95)
      } else if (!is.na(cur$p95) && !is.na(b$p95)) {
        status <- "ok"
        reason <- sprintf("p95 %.0f <= %.0f", cur$p95, b$p95)
      }
      gate[[length(gate) + 1L]] <- list(stage = b$stage, route = b$route, status = status, reason = reason)
    }
  }
  out <- c(
    out, "", "## Gate", "",
    "| stage | route | status | reason |", "| --- | --- | --- | --- |"
  )
  for (g in gate) {
    out <- c(out, sprintf("| %s | %s | %s | %s |", g$stage, g$route, g$status, g$reason))
  }
  out <- c(
    out, "",
    "_A cell is comparable when the run ids match and both samples have n >= 20._",
    "_The stage rows above pool routes: their delta is a statistic, not a verdict._",
    ""
  )
  out <- c(
    out,
    sprintf("- failure share: %s%% (%d fail/error of %d rows)", fmt(s$fail_share), failures, s$rows),
    sprintf("- cache-hit rate: %s%%", fmt(s$cache_hit_rate)),
    sprintf("- p95 queue depth: %s", fmt(s$queue_p95, 0)),
    sprintf(
      "- self-repair: %d log line(s) up to %s, fixed %d, bypassed %d, quarantined %d, open %d",
      rep_stats$rows, date, rep_stats$fixed %||% 0L, rep_stats$bypassed %||% 0L,
      rep_stats$quarantined %||% 0L, rep_stats$open %||% 0L
    ),
    ""
  )
  if ((rep_stats$malformed %||% 0L) > 0L || (rep_stats$unknown %||% 0L) > 0L ||
    (rep_stats$no_date %||% 0L) > 0L) {
    out <- c(out, sprintf(
      paste0(
        "- self-repair log: %d malformed row(s) left out (line(s) %s), %d row(s) with ",
        "an unknown status (line(s) %s), %d row(s) with no start time (line(s) %s)"
      ),
      rep_stats$malformed %||% 0L,
      paste(rep_stats$malformed_lines %||% integer(0), collapse = ", "),
      rep_stats$unknown %||% 0L,
      paste(rep_stats$unknown_lines %||% integer(0), collapse = ", "),
      rep_stats$no_date %||% 0L,
      paste(rep_stats$no_date_lines %||% integer(0), collapse = ", ")
    ), "")
  }
  if (rep_stats$rows > 0L && !any(df$stage == "repair")) {
    out <- c(out, sprintf(
      paste0(
        "_repair rows: 0 of %d log line(s). A line without a start time has no ",
        "MTTR, so it is not counted as 0 ms; dev/repair.R emits the row for ",
        "every line it writes._"
      ),
      rep_stats$rows
    ), "")
  }
  if (is.null(base)) {
    out <- c(out, "_No baseline.json: deltas are not_run, not zero._", "")
  }
  list(md = paste(out, collapse = "\n"), failed = gate_failed)
}

# --- CLI --------------------------------------------------------------------

# A day in this file is a UTC day: the journal cells it counts are UTC (ADR
# 0184), so the day is read from the same clock, not from the operator's
# calendar.  A host ahead of UTC at 22:00Z would otherwise check, report and
# re-baseline tomorrow (ADR 0198).
utc_day <- function() format(Sys.time(), "%Y-%m-%d", tz = "UTC")

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  dir <- arg_value(args, "--dir", metrics_dir())
  date <- arg_value(args, "--date", utc_day())

  if ("--emit" %in% args || "--append" %in% args) {
    run <- arg_value(args, "--run", "run")
    # A duration that was not measured is not zero: a repair row with no MTTR
    # must fail here instead of entering p95 as an instant fix.
    ms <- arg_value(args, "--ms", NULL)
    if (is.null(ms)) {
      stop("--emit needs --ms: an unmeasured duration is not 0 ms", call. = FALSE)
    }
    row <- metrics_row(
      run_id = run,
      stage = arg_value(args, "--stage", "gate"),
      object_id = arg_value(args, "--object", "gate"),
      duration_ms = ms,
      status = arg_value(args, "--status", "ok"),
      retries = arg_value(args, "--retries", "0"),
      tokens_in = arg_value(args, "--tokens-in", NA),
      tokens_out = arg_value(args, "--tokens-out", NA),
      cost_usd = arg_value(args, "--cost", NA),
      cache_hit = isTRUE(arg_value(args, "--cache-hit", FALSE)),
      queue_depth = arg_value(args, "--queue", "0"),
      gpu_util = arg_value(args, "--gpu", NA),
      language = arg_value(args, "--language", "und")
    )
    path <- file.path(dir, paste0(date, "-", run, ".jsonl"))
    append_row(row, path)
    cat("ok metrics ", path, "\n")
    return(invisible(NULL))
  }

  if ("--check" %in% args) {
    d <- arg_value(args, "--check", utc_day())
    if (identical(d, TRUE)) d <- utc_day()
    selftest_repair()
    chk <- check_date(d, dir)
    # the self-repair log is the day's evidence, not a note: a row the reader
    # cannot split is refused here, with its line number (ADR 0168)
    chk$problems <- c(chk$problems, check_repair_log())
    # a committed report is a claim about the files beside it: when the JSONL
    # grew after the report was written, the report's row count is stale and
    # the day has two answers. Rendering it again is cheap; comparing is free.
    rep <- file.path(dir, paste0("metrics-", d, ".md"))
    if (file.exists(rep) && !length(chk$problems)) {
      fresh <- sub("\n+$", "", report_md(d, dir)$md)
      on_disk <- sub("\n+$", "", paste(readLines(rep, warn = FALSE), collapse = "\n"))
      if (!identical(on_disk, fresh)) {
        chk$problems <- c(chk$problems, sprintf(
          "the committed report %s is not what its data renders: rerun dev/metrics.R --report %s",
          rep, d
        ))
      }
    }
    if (length(chk$problems)) {
      cat("FAIL metrics: ", length(chk$problems), " problem(s)\n", sep = "")
      cat(paste0("  - ", chk$problems, collapse = "\n"), "\n")
      quit(status = 1L)
    }
    cat("ok metrics ", d, ": ", length(chk$files), " file(s), ", chk$rows, " row(s)",
      "; self-repair log rows up to ", d, ": ", repair_stats(up_to = d)$rows, "\n",
      sep = ""
    )
    return(invisible(NULL))
  }

  if ("--report" %in% args) {
    d <- arg_value(args, "--report", utc_day())
    if (identical(d, TRUE)) d <- utc_day()
    res <- report_md(d, dir, arg_value(args, "--baseline"))
    path <- file.path(dir, paste0("metrics-", d, ".md"))
    writeLines(res$md, path)
    cat("ok report ", path, "\n", sep = "")
    if (res$failed) {
      cat("FAIL metrics gate: a comparable cell is above its baseline (see ## Gate)\n")
      quit(status = 1L)
    }
    return(invisible(NULL))
  }

  if ("--baseline" %in% args) {
    d <- arg_value(args, "--baseline", utc_day())
    if (identical(d, TRUE)) d <- utc_day()
    chk <- check_date(d, dir)
    if (length(chk$problems)) stop(paste(chk$problems, collapse = "\n"), call. = FALSE)
    rows <- unlist(lapply(chk$files, function(f) lapply(read_rows(f), `[[`, "row")), recursive = FALSE)
    s <- summary_of(rows_as_df(rows))
    s$date <- d
    s$commit <- arg_value(args, "--commit", NA)
    writeLines(
      as.character(jsonlite::toJSON(s, auto_unbox = TRUE, na = "null", digits = NA)),
      file.path(dir, "baseline.json")
    )
    cat("ok baseline ", file.path(dir, "baseline.json"), "\n")
    return(invisible(NULL))
  }

  cat("usage: metrics.R --emit|--check|--report|--baseline [date]\n")
  quit(status = 2L)
}

if (sys.nframe() == 0L) main()
