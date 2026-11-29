# =============================================================================
#  dev/check-examples-noengine.R  --  run every Rd example without the engine
# =============================================================================
#  The macOS CI leg installs BLAST+ only, so OligoArrayAux is absent there and
#  `pcr_efficiency()` aborts.  R CMD check on macOS therefore stops on examples,
#  one Rd file at a time; a host with the engine (this one) never sees it, and
#  `R CMD check` cannot emulate the leg.  This script does: it takes the engine
#  directory off `PATH` (hiding the resolver alone is not enough -- the dG
#  helper falls back to `Sys.which()`), hides `oligoarrayaux_paths()` from the
#  namespace and sources every `man/*.Rd` example exactly as `tools::Rd2ex()`
#  writes them.  An example that reaches the engine is a failure either way it
#  shows: an error, or the once-per-session "not found" warning while the call
#  answers NA (ZV261).  Wrap that tail in `\dontrun{}` (`\donttest{}` does not
#  help: R CMD check runs it).
#
#  Run:  Rscript dev/check-examples-noengine.R
#
#  A name in `tolerated` is a claim that the example still reaches the engine.
#  ZV270: an entry that no longer reaches it (the example was fixed, renamed, or
#  its Rd left) used to be ignored, so the list could only grow and the closing
#  line would count six when fewer were hit -- the same defect as a ledger row
#  that is no longer about anything (ADR 0191). Such an entry is a failure now.
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
setwd(root)

suppressMessages(pkgload::load_all(".", helpers = FALSE))
ns <- asNamespace("tidymarkers")
orig <- get("oligoarrayaux_paths", envir = ns)
# Hiding the resolver is only half the job: the dG helper falls back to
# `Sys.which()` when the resolver answers NULL, so an engine directory on PATH
# keeps the binary reachable -- an example that reaches the engine then passes
# here and fails on the engine-less leg. Take that directory off PATH too.
found <- orig()
if (!is.null(found)) {
  old_path <- strsplit(Sys.getenv("PATH"), .Platform$path.sep, fixed = TRUE)[[1L]]
  engine <- normalizePath(found$bin, winslash = "/", mustWork = FALSE)
  same <- normalizePath(old_path, winslash = "/", mustWork = FALSE) == engine
  Sys.setenv(PATH = paste(old_path[!same], collapse = .Platform$path.sep))
  on.exit(Sys.setenv(PATH = paste(old_path, collapse = .Platform$path.sep)), add = TRUE)
}
assignInNamespace("oligoarrayaux_paths", function() NULL, ns = "tidymarkers")
on.exit(assignInNamespace("oligoarrayaux_paths", orig, ns = "tidymarkers"), add = TRUE)

# Measured 2026-11-29: these six examples reach the engine from the one call the
# Rd documents (the design/QC function itself) and that call tolerates the
# absence -- it warns once, answers NA for the dG-based columns and returns.
# Wrapping the only call in \dontrun{} would delete the example, so they are
# named here; ZV262 owns the decision to give each an engine-free path.
tolerated <- c(
  "assemble_primer_assay", "design_lamp_marker", "design_rpa_marker",
  "design_snapshot_marker", "marker_tubes", "primer_set_compatibility"
)
# A tolerated name that no longer reaches the engine is stale, and a stale name
# is a failure: it hides that the example changed back to a runnable one, or
# that the Rd is gone, and it inflates the count in the closing line.
stale_tolerated <- function(tolerated, hit) setdiff(tolerated, hit)
stopifnot(
  identical(stale_tolerated(c("a", "b"), "a"), "b"),
  identical(stale_tolerated(character(), character()), character()),
  identical(stale_tolerated("a", character()), "a")
)

out <- file.path(tempdir(), "rd-examples")
dir.create(out, showWarnings = FALSE)
rds <- list.files("man", pattern = "\\.Rd$", full.names = TRUE)
# the missing-engine warning is once per session (session_once("oaa_*")), so
# without a reset only the first offending example would be named
hints <- get(".marker_state", envir = ns)$hints
reset_engine_hints <- function() {
  keys <- ls(hints, all.names = TRUE)
  stale <- keys[startsWith(keys, "oaa_")]
  if (length(stale)) rm(list = stale, envir = hints)
}
fails <- character()
tolerated_hits <- character()
for (rd in rds) {
  reset_engine_hints()
  ex <- file.path(out, sub("\\.Rd$", ".R", basename(rd)))
  ok <- tryCatch(
    {
      tools::Rd2ex(rd, out = ex)
      TRUE
    },
    error = function(e) FALSE
  )
  if (!ok || !file.exists(ex)) next
  reached <- character()
  err <- tryCatch(
    withCallingHandlers(
      {
        suppressMessages(sys.source(ex, envir = new.env(parent = globalenv())))
        NULL
      },
      # a dG helper that cannot find the binary warns once and answers NA; the
      # example still completes, so only the warning says it reached the engine
      warning = function(w) {
        if (startsWith(conditionMessage(w), "OligoArrayAux")) {
          reached <<- c(reached, conditionMessage(w))
        }
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) conditionMessage(e)
  )
  if (!is.null(err)) {
    fails <- c(fails, sprintf("%s: %s", tools::file_path_sans_ext(basename(rd)), gsub("\n", " ", err)))
  } else if (length(reached)) {
    nm <- tools::file_path_sans_ext(basename(rd))
    if (nm %in% tolerated) {
      tolerated_hits <- c(tolerated_hits, nm)
    } else {
      fails <- c(fails, sprintf(
        "%s: reaches the engine (%s)", nm, gsub("\n", " ", reached[[1L]])
      ))
    }
  }
}
stale <- stale_tolerated(tolerated, tolerated_hits)
if (length(stale)) {
  fails <- c(fails, vapply(
    stale,
    function(nm) sprintf("%s: tolerated but no longer reaches the engine (drop it from `tolerated`)", nm),
    character(1)
  ))
}
if (length(fails)) {
  stop(
    length(fails), " of ", length(rds), " examples need the engine and are not in \\dontrun{}:\n  ",
    paste(fails, collapse = "\n  "),
    call. = FALSE
  )
}
message(
  "  ok   all ", length(rds), " examples run without OligoArrayAux",
  if (length(tolerated_hits)) {
    paste0(" (", length(tolerated_hits), " reached it and answered NA: ", paste(tolerated_hits, collapse = ", "), ")")
  } else {
    ""
  }
)
