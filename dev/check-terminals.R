#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-terminals.R  --  a terminal names the chain it carries
# =============================================================================
#  Wave 2026-12-12 #2 B: every rendering/exporting terminal receives the chain
#  of inputs a design carries and either represents each entry or refuses to
#  render.  A terminal that genuinely does not draw or write an entry registers
#  the pair in `dev/terminals.yml` with a reason.
#
#  The roster is judged in both directions against `TERMINAL_IGNORES` in
#  R/marker_chain.R: a row the terminal actually represents is stale, and an
#  exception the constant declares but the YAML omits is unregistered.  The
#  judge is the same function the runtime uses, so the gate and the terminals
#  cannot drift apart.
#
#  Fails when:
#    - a row names an unknown terminal or a chain entry that does not exist
#    - a row has no reason
#    - a pair is repeated
#    - a row is stale (the terminal represents that entry)
#    - a declared exception has no row
#    - the judge itself accepts a stale probe (a gate that cannot fail)
#
#  Run:  Rscript dev/check-terminals.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) {
    dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
  } else {
    normalizePath(getwd())
  }
})
setwd(root)

# the constant and the judge are dependency-free at load time; source them
# rather than loading the package, so the gate reads the same definitions.
source(file.path(root, "R", "marker_chain.R"))

registry <- file.path(root, "dev", "terminals.yml")
if (!file.exists(registry)) {
  stop("dev/terminals.yml is missing: the terminal roster cannot be judged")
}
entries <- yaml::read_yaml(registry)$entries
if (is.null(entries)) {
  stop("dev/terminals.yml declares no entries")
}

# a gate that cannot fail is not green (ADR 0217): a stale probe must fail
probe <- list(list(
  terminal = "plot.marker_system", entry = "targets", reason = "self-test"
))
if (!length(terminals_judge(probe))) {
  stop("terminals_judge() accepted a stale probe: the gate cannot fail")
}

problems <- terminals_judge(entries)
if (length(problems)) {
  stop("dev/terminals.yml: ", paste(problems, collapse = "; "))
}

message(
  "terminals: ", length(entries), " registered exception(s) across ",
  length(unique(vapply(entries, function(e) as.character(e$terminal), character(1)))),
  " terminal(s); roster is current"
)
