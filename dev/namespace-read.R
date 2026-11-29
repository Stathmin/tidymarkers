# =============================================================================
#  dev/namespace-read.R  --  the directives of NAMESPACE, as R reads them
# =============================================================================
#  Six dev/ scripts used to read NAMESPACE with their own line regex
#  (`^export\\(`, `^S3method\\(`), so a directive R accepts in another spelling
#  was invisible to the gate that claimed to cover it: `export (foo)`, a
#  directive wrapped over lines, and a quoted class name all parse the same to
#  R and none of them to `^export\\(`.  The file is parsed here once, and the
#  callers read names from the tree, so the gate and the language cannot
#  disagree about what a directive says (ADR 0197).
#
#  Sourced by check-user-api, check-dead, check-docs, check-formals,
#  audit-deps, graphify-faithfulness and graphify-health.  Base R only: these
#  scripts run before the package is loaded.
# =============================================================================

namespace_directives <- function(code) {
  exprs <- parse(text = paste(code, collapse = "\n"), keep.source = FALSE)
  args_of <- function(e) as.list(e)[-1L]
  # A directive argument is a symbol or a string; `vctrs::vec_cast` is a call,
  # and deparsing it is what R itself does to name the generic.
  as_name <- function(x) if (is.call(x)) paste(deparse(x), collapse = "") else as.character(x)
  is_directive <- function(e, head) {
    is.call(e) && identical(as.character(e[[1L]]), head)
  }
  collect <- function(head, f) {
    unlist(lapply(as.list(exprs), function(e) {
      if (is_directive(e, head)) f(args_of(e)) else NULL
    }), use.names = FALSE)
  }
  s3_args <- Filter(Negate(is.null), lapply(as.list(exprs), function(e) {
    if (is_directive(e, "S3method")) args_of(e) else NULL
  }))
  s3_generic <- vapply(s3_args, function(a) as_name(a[[1L]]), character(1))
  s3_class <- vapply(s3_args, function(a) as_name(a[[2L]]), character(1))
  list(
    exports = unique(collect("export", function(a) {
      vapply(a, as_name, character(1))
    })),
    s3 = unique(paste0(s3_generic, ".", s3_class)),
    s3_generic = s3_generic,
    s3_class = s3_class,
    imports = unique(collect("import", function(a) {
      vapply(a, as_name, character(1))
    })),
    import_from = unique(collect("importFrom", function(a) {
      vapply(a[-1L], as_name, character(1))
    }))
  )
}

namespace_file <- function(path = "NAMESPACE") {
  namespace_directives(readLines(path, warn = FALSE))
}
