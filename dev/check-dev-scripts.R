#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-dev-scripts.R  --  a working script is an example, not a scratch pad
# =============================================================================
#  `dev/rht-haplotypes.R` became the reference for how a script in this tree is
#  written: a header that says what it does and how to run it, the plan grammar
#  instead of ad-hoc calls, no engine subprocesses of its own, no literals
#  copied out of a log.  This gate makes that contract checkable, so the next
#  script cannot quietly drift back.
#
#  The roster is `dev/scripts.yml`.  Its `scope` names the files under the
#  contract; every matching file must be registered and every registered file
#  must exist and still use what it declares (a stale exception fails, the same
#  rule the writer ledger uses).
#
#  Fails when:
#    - a scoped script has no roster entry                     (unregistered)
#    - a roster entry names no file                            (stale)
#    - the header is not shebang + `# ===` banner + `#  <file>  --  <purpose>`
#      + a `Run:` line                                          (no contract)
#    - `tidymarkers:::` names a symbol the entry does not list  (unregistered seam)
#    - the entry lists a symbol the file no longer uses         (stale exception)
#    - a literal oligo (`[ACGT]{18,}`) in code, unless the entry says
#      `primers: true`                                          (copied design)
#    - a subprocess engine call, unless the entry says `engine: true`
#    - a write whose path is not under `dev/out/` and not a `tempfile()`
#
#  Run:  Rscript dev/check-dev-scripts.R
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

failures <- character()
source(file.path(root, "dev", "check-reporter.R"))
`%||%` <- function(x, y) if (is.null(x)) y else x

roster_path <- file.path(root, "dev", "scripts.yml")
if (!file.exists(roster_path)) {
  note("dev/scripts.yml is missing: the roster defines the contract")
  cat(paste0("  FAIL ", failures, collapse = "\n"), "\n")
  quit(status = 1, save = "no")
}
roster <- yaml::read_yaml(roster_path)
entries <- roster$scripts %||% list()
scope <- unlist(roster$scope %||% list(), use.names = FALSE)
if (!length(scope)) {
  note("dev/scripts.yml has no `scope`: nothing is under the contract")
}

files <- unique(unlist(lapply(scope, function(pat) Sys.glob(file.path("dev", pat)))))
files <- files[file.exists(files)]
names <- basename(files)
registered <- vapply(entries, function(e) as.character(e$name %||% ""), character(1))

for (f in setdiff(names, registered)) {
  note(sprintf("unregistered script (add it to dev/scripts.yml): dev/%s", f))
}
for (r in setdiff(registered, names)) {
  note(sprintf("stale roster entry (no dev/%s): remove it or restore the file", r))
}

for (e in entries) {
  name <- as.character(e$name)
  path <- file.path("dev", name)
  if (!file.exists(path)) {
    next
  }
  lines <- readLines(path, warn = FALSE)
  code <- sub("#.*$", "", lines) # comments may quote anything; only code counts

  if (!length(lines) || !grepl("^#!.*Rscript", lines[[1L]])) {
    note(sprintf("dev/%s: line 1 must be a `#!/usr/bin/env Rscript` shebang", name))
  }
  if (!any(grepl("^# ={10,}", lines))) {
    note(sprintf("dev/%s: header banner (`# ====` block) is missing", name))
  }
  if (!any(grepl(paste0("^#  ", gsub("\\.", "\\\\.", name), "  --  "), lines))) {
    note(sprintf("dev/%s: header must carry `#  %s  --  <purpose>`", name, name))
  }
  if (!any(grepl("Run:", lines))) {
    note(sprintf("dev/%s: header must carry a `Run:` line", name))
  }

  used <- unique(unlist(regmatches(code, gregexpr("tidymarkers:::[A-Za-z_.][A-Za-z0-9_.]*", code))))
  used <- sub("^tidymarkers:::", "", used)
  declared <- vapply(e$internals %||% list(), function(i) as.character(i$symbol), character(1))
  for (s in setdiff(used, declared)) {
    note(sprintf("dev/%s: `tidymarkers:::%s` is not in the roster (or use the public entry)", name, s))
  }
  for (s in setdiff(declared, used)) {
    note(sprintf("dev/%s: roster declares `%s` but the script no longer uses it", name, s))
  }

  if (!isTRUE(e$primers)) {
    hit <- unlist(regmatches(code, gregexpr("[ACGT]{18,}", code)))
    if (length(hit)) {
      note(sprintf("dev/%s: literal oligo in code; take it from an object or declare `primers: true`", name))
    }
  }

  if (!isTRUE(e$engine) &&
    any(grepl("system2\\(\\s*\"(blastn|minimap2|samtools|makeblastdb)\"", code))) {
    note(sprintf("dev/%s: calls an engine subprocess; go through the package or declare `engine: true`", name))
  }

  # a write call spans lines, so the target is read from the constants the file
  # declares (OUT_DIR, OUT_CSV, ...) or from a tempfile(); a script that writes
  # with neither is writing where nobody will look
  if (any(grepl("(write\\.csv|write\\.delim|saveRDS|ggsave)\\(", code))) {
    consts <- grep("^\\s*[A-Z][A-Z0-9_]*\\s*<-", code, value = TRUE)
    if (!any(grepl("dev/out|tempfile\\(|file\\.path\\(\\s*\"dev\"", consts)) && !any(grepl("dev/out", code))) {
      note(sprintf("dev/%s: writes with no `dev/out/` (or tempfile()) target", name))
    }
  }

  if (!nzchar(as.character(e$usage %||% ""))) {
    note("dev/{name}: the roster entry has no `usage`", name = name)
  }
}

if (length(failures)) {
  cat("script gate failed:\n")
  cat(paste0("  - ", failures, collapse = "\n"), "\n")
  quit(status = 1, save = "no")
}
ok(sprintf("%d script(s) under the contract, %d registered", length(files), length(entries)))
