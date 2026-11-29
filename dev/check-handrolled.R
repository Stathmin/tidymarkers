#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-handrolled.R  --  the reuse ledger: register or replace
# =============================================================================
#  Adapted from GWASILIY (R/handrolled.{R,yml} + scripts/handrolled.R).  The
#  rule there and here: a function whose body reimplements something an already
#  installed package does must be *registered* with a decision, or the gate
#  fails.  Read docs/capabilities.md (GWASILIY) / the headers of R/marker_*.R
#  first; this package's whole design rule is "delegate to Biostrings,
#  TmCalculator and DECIPHER, never reimplement the primitive".
#
#  status:
#    replaced  - the hand-roll is gone; `replacement` is what replaced it
#    justified - the symbol stays, for the stated reason
#    todo      - the symbol must be replaced; the gate fails while it exists
#
#  Fails when:
#    - a heuristic hit has no registry entry              (unregistered hand-roll)
#    - a `todo` symbol still exists in R/                 (unfinished replacement)
#    - a `replaced` symbol still exists in R/             (stale registry claim)
#    - a `replaced` entry names no `replacement`          (claim with no content)
#    - a `justified`/`todo` symbol is not in R/           (entry names nothing)
#    - a `justified` entry no longer matches a heuristic  (stale justification)
#    - an entry has an unknown status or no reason
#    - a `package::function` in `replacement` does not exist
#
#  Both directions are checked, like the other rosters in dev/: an entry that
#  stopped describing a hand-roll is a reason nobody reads, and the graphify
#  `supersedes` edge it emits would claim a replacement that replaced nothing
#  (ADR 0191, ZV253).  A synthetic self-test runs on every call, so a scanner
#  that stopped matching fails the gate instead of answering "all registered".
#
#  Run:  Rscript dev/check-handrolled.R      (exit 1 on a problem)
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

source(file.path(root, "dev", "template-code.R"))

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ledger gate would judge nothing")
}

# The heuristic is deliberately narrow: these are the sequence primitives the
# package already gets from Biostrings / TmCalculator.  Ordinary `for` loops and
# `sum()` calls are not listed, because the resulting noise would make the gate
# useless.  A pattern that matches nothing today is a guard for the next change.
handrolled_patterns <- function() {
  c(
    manual_complement = "chartr\\(\\s*\"[ACGTacgtRYSWKMBDHVNn]+\"",
    manual_revcomp = "paste0?\\(\\s*rev\\(",
    manual_gc = "sum\\([^()]*==\\s*\"[GC]\"",
    manual_tm = "81\\.5|64\\.9"
  )
}

# Registered hand-rolls (the ledger). The decisions live in dev/handrolled.yml
# (data, not code) so dev/graphify-handrolled.R can emit the `supersedes` edges.
handrolled_registry <- function() {
  yaml::read_yaml("dev/handrolled.yml")$entries
}

# Top-level function definitions in R/.  The units come from the shared
# registry, so a definition bound with a quoted name (`"+.method" <- function`)
# is read like any other; a private `is.name()` walker skipped it and its
# hand-roll never reached the ledger (ZV264, ADR 0200).  `deparse` keeps the
# formals, because a default argument is code that runs (ADR 0194); nested
# units keep the gate's original top-level scope.
r_functions <- function(files = list.files("R", "\\.R$", full.names = TRUE)) {
  definitions <- r_definitions(files)
  definitions <- definitions[!grepl("/", names(definitions), fixed = TRUE)]
  definitions <- definitions[!startsWith(names(definitions), "<anonymous>")]
  lapply(definitions, function(definition) paste(deparse(definition), collapse = "\n"))
}

scan_handrolled <- function(bodies) {
  patterns <- handrolled_patterns()
  hits <- list()
  for (symbol in names(bodies)) {
    found <- names(patterns)[
      vapply(patterns, function(p) grepl(p, bodies[[symbol]], perl = TRUE), logical(1))
    ]
    if (length(found)) {
      hits[[symbol]] <- found
    }
  }
  hits
}

# `pkg::fn` exists in an installed package.
replacement_exists <- function(replacement) {
  parts <- strsplit(replacement, "::", fixed = TRUE)[[1L]]
  if (length(parts) != 2L) {
    return(FALSE)
  }
  requireNamespace(parts[[1L]], quietly = TRUE) &&
    exists(parts[[2L]], envir = asNamespace(parts[[1L]]), inherits = FALSE)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

check_handrolled <- function(registry, hits, bodies) {
  problems <- character()
  symbols <- vapply(registry, `[[`, character(1), "symbol")
  status <- vapply(registry, `[[`, character(1), "status")
  reason <- vapply(registry, function(e) e$reason %||% "", character(1))
  replacement <- vapply(registry, function(e) e$replacement %||% "", character(1))

  unknown <- setdiff(unique(status), c("replaced", "justified", "todo"))
  if (length(unknown)) {
    problems <- c(problems, paste0("unknown hand-roll status: ", unknown))
  }
  no_reason <- symbols[!nzchar(reason)]
  if (length(no_reason)) {
    problems <- c(problems, paste0("hand-roll entry without a reason: ", no_reason))
  }
  still_there <- intersect(symbols[status == "todo"], names(bodies))
  if (length(still_there)) {
    problems <- c(problems, paste0("hand-roll still present (todo): ", still_there))
  }
  gone <- symbols[status == "replaced"]
  stale <- intersect(gone, names(bodies))
  if (length(stale)) {
    problems <- c(problems, paste0("registry says replaced but symbol exists: ", stale))
  }
  empty_claim <- gone[!nzchar(replacement[status == "replaced"])]
  if (length(empty_claim)) {
    problems <- c(
      problems,
      paste0("replaced entry names no replacement: ", empty_claim)
    )
  }
  # A row must still be about something.  `replaced` is the one status whose
  # symbol is supposed to be absent, so only the two keeping statuses are asked.
  absent <- setdiff(symbols[status %in% c("justified", "todo")], names(bodies))
  if (length(absent)) {
    problems <- c(problems, paste0("hand-roll entry names no function: ", absent))
  }
  unmatched <- setdiff(symbols[status == "justified"], names(hits))
  if (length(unmatched)) {
    problems <- c(
      problems,
      paste0("justified entry no longer covers a hand-roll: ", unmatched)
    )
  }
  unregistered <- setdiff(names(hits), symbols)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0("unregistered hand-roll (add to dev/handrolled.yml): ", unregistered)
    )
  }
  named <- replacement[nzchar(replacement)]
  missing <- named[!vapply(named, replacement_exists, logical(1))]
  if (length(missing)) {
    problems <- c(problems, paste0("replacement does not exist: ", missing))
  }
  problems
}

# The gate's own scanner, on synthetic input, so a pattern list or a status
# comparison that stopped matching fails here rather than answering "all
# registered" over a tree nobody can plant in (ADR 0191).
local({
  probe_bodies <- list(top = "chartr(\"ACGT\", x)", other = "x + 1L")
  probe_hits <- list(top = "manual_complement")
  entry <- function(symbol, status, replacement = "") {
    list(symbol = symbol, status = status, replacement = replacement, reason = "probe")
  }
  reports <- function(...) check_handrolled(list(...), probe_hits, probe_bodies)

  clean <- reports(entry("top", "justified"))
  stopifnot(length(clean) == 0L)

  absent <- reports(entry("top", "justified"), entry("gone", "justified"))
  stopifnot(any(grepl("names no function: gone", absent)))

  unmatched <- reports(entry("top", "justified"), entry("other", "justified"))
  stopifnot(
    any(grepl("no longer covers a hand-roll: other", unmatched)),
    !any(grepl("names no function", unmatched))
  )

  replaced <- reports(entry("top", "replaced", "Biostrings::complement"))
  stopifnot(any(grepl("says replaced but symbol exists: top", replaced)))

  empty <- reports(entry("top", "replaced"))
  stopifnot(any(grepl("names no replacement: top", empty)))

  todo <- reports(entry("top", "todo"))
  stopifnot(any(grepl("still present \\(todo\\): top", todo)))

  unregistered <- check_handrolled(list(), probe_hits, probe_bodies)
  stopifnot(any(grepl("unregistered hand-roll", unregistered)))

  # A quoted binding is a binding: the reader must not depend on `is.name()`.
  probe_file <- tempfile(fileext = ".R")
  writeLines(
    c(
      "\"+.probe\" <- function(a, b) chartr(\"ACGT\", \"TGCA\", a)",
      "plain <- function(a) a"
    ),
    probe_file
  )
  read <- r_functions(probe_file)
  unlink(probe_file)
  stopifnot(all(c("+.probe", "plain") %in% names(read)))
  stopifnot("+.probe" %in% names(scan_handrolled(read)))
})

bodies <- r_functions()
hits <- scan_handrolled(bodies)
registry <- handrolled_registry()
problems <- check_handrolled(registry, hits, bodies)

if (length(problems)) {
  cat("hand-roll gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(registry), " registered hand-roll(s); ",
  length(hits), " heuristic hit(s) all registered\n",
  sep = ""
)
