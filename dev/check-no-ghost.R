# =============================================================================
#  dev/check-no-ghost.R  --  no deleted symbol survives anywhere in the tree
# =============================================================================
#  ADR 0233: a symbol replaced by the plan grammar is deleted, not wrapped.  The
#  proof is this gate: it reads every name from dev/deleted.yml and fails on one
#  occurrence in R/, tests/, man/, vignettes/, dev/, inst/ or docs/ (and the
#  root-level prose), so a shim that survives anywhere turns the gate red.
#
#  Two exemptions, both named in dev/deleted.yml:
#    * `records` - a dated ADR, plan, metric, archive or changelog that *names*
#      the symbol it records; history is not a call site.
#    * `allow` - a file whose subject is the name: the MCP wire tool
#      `design_marker` is not the R function, and the falsifiability test for
#      the removed search caps asserts they are gone by naming them.
#
#  A name is matched as one token: `design_marker` does not match
#  `design_markers`, `design_marker_batch` or `design_marker_engine`.
#
#  Run:  Rscript dev/check-no-ghost.R
#  Exit 1 on any occurrence.
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
} else {
  getwd()
}
setwd(root)

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ghost gate would judge nothing")
}
spec <- yaml::read_yaml("dev/deleted.yml")
symbols <- vapply(spec$symbols, `[[`, character(1), "symbol")
records <- unlist(spec$records %||% character(), use.names = FALSE)

scan_dirs <- c("R", "tests", "man", "vignettes", "dev", "inst", "docs")
scan_root <- c("README.md", "NEWS.md", "ROADMAP.md", "VALIDATION.md", "AGENTS.md")
files <- c(
  unlist(lapply(scan_dirs, function(d) {
    list.files(d, recursive = TRUE, full.names = TRUE)
  }), use.names = FALSE),
  scan_root
)
files <- files[file.exists(files)]

skipped <- vapply(files, function(f) {
  rel <- sub("^\\./", "", f)
  any(startsWith(rel, records)) ||
    grepl("^(\\.git|data)/", rel) ||
    grepl("\\.(rds|rda|mo|png|jpg|jpeg|svg|pdf|gz|bz2|xz|zip|so|o|a)$", rel)
}, logical(1))
files <- files[!skipped]

if (!length(files)) {
  stop("no files to scan: the ghost gate would judge nothing")
}

# token boundary: an underscore or an alphanumeric on either side is another
# symbol (`design_markers`, `design_marker_batch`, `design_marker_engine`)
pattern <- function(sym) {
  paste0("(?<![A-Za-z0-9_])", gsub("([.])", "\\\\\\1", sym, perl = TRUE), "(?![A-Za-z0-9_])")
}

allowed <- function(sym, rel) {
  entry <- Filter(function(e) identical(e$symbol, sym), spec$symbols)
  if (!length(entry)) {
    return(FALSE)
  }
  allow <- unlist(entry[[1L]]$allow %||% character(), use.names = FALSE)
  any(rel %in% allow)
}

found <- list()
for (f in files) {
  rel <- sub("^\\./", "", f)
  txt <- tryCatch(readLines(f, warn = FALSE), error = function(e) character())
  if (!length(txt)) next
  for (sym in symbols) {
    hit <- grep(pattern(sym), txt, perl = TRUE, useBytes = TRUE)
    hit <- hit[!vapply(hit, function(i) allowed(sym, rel), logical(1))]
    if (length(hit)) {
      found[[length(found) + 1L]] <- data.frame(
        symbol = sym, file = rel, line = hit,
        text = trimws(substr(txt[hit], 1L, 120L)),
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(found)) {
  bad <- do.call(rbind, found)
  for (i in seq_len(nrow(bad))) {
    cat(sprintf(
      "ghost: %s at %s:%d\n  %s\n",
      bad$symbol[[i]], bad$file[[i]], bad$line[[i]], bad$text[[i]]
    ))
  }
  stop(
    nrow(bad), " occurrence(s) of ", length(unique(bad$symbol)),
    " deleted symbol(s) in ", length(unique(bad$file)), " file(s)"
  )
}

cat(sprintf(
  "  ok   no occurrence of %d deleted symbol(s) in %d file(s); %d record path(s) skipped\n",
  length(symbols), length(files), length(records)
))
