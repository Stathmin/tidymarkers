# =============================================================================
#  marker_declared_names.R  --  names a writer creates, and record members
# =============================================================================
#  A record creates the files it names.  It never writes through a link a
#  caller left at the name, and a member the manifest names resolves only
#  inside that record (ADR 0015, 0029, 0030-0034).
# =============================================================================

# A sidecar is named by the manifest and may be absent (`NA` in `files`); a
# missing file is an empty table, never an error -- a solve that produced no row
# still wrote a record.
artefact_safe_name <- function(file) {
  # the manifest is a file a stranger can hand us: never resolve a path out of
  # the artefact directory
  ok <- is.character(file) && length(file) == 1L && !is.na(file) && nzchar(file) &&
    !grepl("[/\\\\]", file) && !file %in% c(".", "..")
  if (!ok) {
    abort_msg("The manifest names an unsafe file path: {.val {file}}.")
  }
  file
}

# A sidecar name inside the record can still be a link that leaves it: the
# lexical check above is not enough for a record a stranger wrote.
artefact_member_path <- function(dir, file) {
  path <- fs::path(dir, file)
  if (fs::file_exists(path)) {
    target <- fs::path_real(path)
    root <- fs::path_real(dir)
    if (!identical(target, root) && !fs::path_has_parent(target, root)) {
      abort_msg(
        "The record names {.file {file}}, which resolves to {.path {target}} outside {.path {dir}}.",
        i = "A record carries files, not links out of itself."
      )
    }
  }
  path
}

#' Refuse to write a record member through an existing link
#'
#' The writer creates each member.  A link at the name would send the write to
#' its target, and a dangling link would create the target outside the record.
#' @keywords internal
#' @noRd
refuse_links <- function(dir, names) {
  linked <- names[fs::is_link(fs::path(dir, names))]
  if (length(linked)) {
    abort_msg(
      c(
        "The record writes {.file {linked[[1L]]}}, which is a link.",
        i = "A record creates its own files; remove the link first."
      )
    )
  }
  invisible(NULL)
}

# A cache file and a rendered file are declared names like any other: the call
# creates them, it does not write through a link a caller left at the name
# (ADR 0029, ADR 0033).
declared_path <- function(path) {
  refuse_links(fs::path_dir(path), fs::path_file(path))
  path
}

# An index is a multi-file write by an external engine: every name it creates is
# declared before the build, and a linked file is not a finished index (ADR 0034).
declared_index <- function(prefix, suffixes) {
  refuse_links(fs::path_dir(prefix), paste0(fs::path_file(prefix), suffixes))
  invisible(prefix)
}

# A cache hit is a file this package created: a link at the name is not one
# (ADR 0033).  An index build treats the linked name as absent and lets the
# declared-name guard refuse; a cache reader must not read through it either.
cache_present <- function(path) {
  # `fs::is_link()` is the probe that answers on every runner; `Sys.readlink()`
  # returns "" for a file symlink on Windows, which read a linked name as a
  # cache hit (ADR 0033) and let a bowtie build skip its own guard.
  fs::file_exists(path) && !fs::is_link(path)
}
