#!/usr/bin/env Rscript
# =============================================================================
#  profile-record.R  --  always-on stage timing, counters and an Rprof sample
# =============================================================================
#  Sourced by dev/rht-system.R and dev/profile-design.R.  A run starts the
#  recorder before the first stage, wraps each stage, records the counters the
#  profile is read against, and writes one directory per run:
#
#    docs/metrics/profile/<date>-<label>/stages.csv   stage, seconds, share
#    docs/metrics/profile/<date>-<label>/top.csv      self time by function
#    docs/metrics/profile/<date>-<label>/counters.json counters, peak RSS,
#                                                    memory by stage, cache bytes
#    docs/metrics/profile/<date>-<label>/rprof.out    the raw 5 ms samples
#
#  Rprof samples the interpreter, not the algorithm: top.csv says where the
#  samples landed, stages.csv says how long the wall clock took.  Read them
#  together, and read the counters beside them (a fast function called a
#  million times and a slow one called six times look alike in `self`).
#
#  Not a package file: dev/ is outside the built package.
#
#  Run: sourced by dev/rht-system.R and dev/profile-design.R
# =============================================================================

OUT_DIR <- file.path("dev", "out")

profile_begin <- function(label, root = file.path("docs", "metrics", "profile")) {
  # the run's date is fixed at the start: a run that crosses midnight must not
  # write its directory and its `date` field under two different days
  date <- format(Sys.Date())
  dir <- file.path(root, paste0(date, "-", label))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  state <- new.env(parent = emptyenv())
  state$dir <- dir
  state$date <- date
  state$label <- label
  state$stages <- list()
  state$counters <- list()
  state$sizes <- list()
  state$mem <- list()
  state$started <- proc.time()[["elapsed"]]
  state$rprof <- file.path(dir, "rprof.out")
  Rprof(state$rprof, interval = 0.005)
  state
}

# Bytes R holds right now.  `gc()` first, so the number is what the run
# retains, not garbage waiting for a collection.  `lobstr::mem_used()` is the
# vector heap, which is where a design leak lives; the fallback is gc()'s
# total, one number coarser.
profile_mem <- function() {
  gc(FALSE)
  if (requireNamespace("lobstr", quietly = TRUE)) {
    return(as.numeric(lobstr::mem_used()))
  }
  sum(gc()[, 2L]) * 1024^2
}

# Peak resident set of this process, read from the kernel.  This is the number
# an OOM kill is measured against - the one thing a 20 GB run could not report.
profile_peak_rss <- function() {
  status <- tryCatch(readLines("/proc/self/status", warn = FALSE), error = function(e) character())
  line <- grep("^VmHWM:", status, value = TRUE)
  if (!length(line)) {
    return(NA_real_)
  }
  as.numeric(sub("^VmHWM:[[:space:]]+([0-9]+).*$", "\\1", line[[1L]])) * 1024
}

# The session caches by bytes: the design's retained state, and the first place
# a leak shows up.  Measured at write time, so every run reports them.
profile_caches <- function() {
  ns <- tryCatch(asNamespace("tidymarkers"), error = function(e) NULL)
  if (is.null(ns) || !exists(".marker_state", envir = ns, inherits = FALSE)) {
    return(NULL)
  }
  state <- get(".marker_state", envir = ns)
  names <- c("hits", "pattern_hits", "primers", "primer_hits", "blocks", "memo")
  out <- vapply(names, function(nm) {
    e <- state[[nm]]
    if (!is.environment(e)) {
      return(NA_real_)
    }
    if (requireNamespace("lobstr", quietly = TRUE)) {
      return(as.numeric(lobstr::obj_size(e)))
    }
    as.numeric(utils::object.size(e))
  }, numeric(1))
  as.list(out)
}

profile_stage <- function(state, name, expr) {
  t0 <- proc.time()[["elapsed"]]
  m0 <- profile_mem()
  value <- tryCatch(force(expr), error = function(e) {
    state$stages[[name]] <- proc.time()[["elapsed"]] - t0
    state$mem[[name]] <- c(before = m0, after = profile_mem())
    # a stage that fails still leaves the counters on disk, with the error, so
    # the gate reports the failure instead of a missing directory
    profile_write(state, error = conditionMessage(e))
    stop(e)
  })
  state$stages[[name]] <- proc.time()[["elapsed"]] - t0
  state$mem[[name]] <- c(before = m0, after = profile_mem())
  value
}

profile_counter <- function(state, name, value) {
  state$counters[[name]] <- value
  invisible(value)
}

profile_size <- function(state, name, x) {
  bytes <- if (requireNamespace("lobstr", quietly = TRUE)) {
    as.numeric(lobstr::obj_size(x))
  } else {
    as.numeric(utils::object.size(x))
  }
  state$sizes[[name]] <- bytes
  invisible(bytes)
}

# the innermost frame per sample, as dev/profile.R reads the raw file
profile_top <- function(path) {
  lines <- readLines(path, warn = FALSE)
  interval <- 0.01
  if (length(lines) && grepl("^sample.interval=[0-9.]", lines[[1L]])) {
    interval <- as.numeric(sub("^sample.interval=", "", lines[[1L]])) / 1e6
    lines <- lines[-1L]
  }
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) {
    return(data.frame(
      function_name = character(), samples = integer(),
      seconds = numeric(), share = numeric()
    ))
  }
  inner <- vapply(strsplit(trimws(lines), "[[:space:]]+"), function(s) {
    gsub('^"|"$', "", s[[1L]])
  }, character(1))
  tab <- sort(table(inner), decreasing = TRUE)
  total <- sum(tab)
  utils::head(data.frame(
    function_name = names(tab),
    samples = as.integer(tab),
    seconds = as.numeric(tab) * interval,
    share = as.numeric(tab) / total,
    stringsAsFactors = FALSE
  ), 40L)
}

# write what the run has measured so far; `error` names the stage failure
profile_write <- function(state, error = NULL) {
  Rprof(NULL)
  elapsed <- proc.time()[["elapsed"]] - state$started
  stages <- data.frame(
    stage = names(state$stages),
    seconds = unlist(state$stages, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  stages$share <- if (sum(stages$seconds) > 0) {
    stages$seconds / sum(stages$seconds)
  } else {
    rep(NA_real_, nrow(stages))
  }
  utils::write.csv(stages, file.path(state$dir, "stages.csv"), row.names = FALSE)

  top <- profile_top(state$rprof)
  utils::write.csv(top, file.path(state$dir, "top.csv"), row.names = FALSE)

  mem <- if (length(state$mem)) {
    data.frame(
      stage = names(state$mem),
      mem_before = unname(vapply(state$mem, `[[`, numeric(1), "before")),
      mem_after = unname(vapply(state$mem, `[[`, numeric(1), "after")),
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }
  record <- list(
    label = state$label,
    date = state$date,
    r_version = R.version.string,
    command = paste(commandArgs(), collapse = " "),
    elapsed_s = elapsed,
    stages = stages,
    # memory travels with time: a stage that is fast and huge is not a win
    peak_rss_bytes = profile_peak_rss(),
    mem_by_stage = mem,
    session_caches = profile_caches(),
    counters = state$counters,
    object_bytes = state$sizes
  )
  if (!is.null(error)) record$error <- error
  jsonlite::write_json(
    record, file.path(state$dir, "counters.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  writeLines(normalizePath(state$dir), file.path(OUT_DIR, "profile-latest.txt"))
  message("profile: ", state$dir)
  invisible(state$dir)
}

profile_end <- function(state) {
  profile_write(state)
}
