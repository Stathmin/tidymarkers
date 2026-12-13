# =============================================================================
#  marker_decision_solver.R  --  the seam to the external layout/routing engine
# =============================================================================
#  A decision DAG is *placed* by ELK (layered) and *routed* by libavoid
#  (obstacle-avoiding orthogonal), both vendored under `.tools/elk/`.  This file
#  is the only place that knows the engine exists:
#
#      structure  (marker_decision_graph)   what is connected to what
#      solver     (this file)               where it sits, how an edge is drawn
#      renderer   (marker_decision_render)  ink: colour, text, page
#
#  The exchange is one JSON document each way over stdin/stdout, so no R code
#  ever computes a port, a lane, a gap or a bend.  Coordinates come back in
#  points with y pointing DOWN (SVG's convention, not ggplot's).
# =============================================================================

#' Directory holding the layout engine
#'
#' The engine (`elkjs` + `libavoid` + `opentype.js`) is pinned by the lockfile
#' in `.tools/elk` and installed there with `npm ci` ([marker_install_tools()]);
#' `node_modules/` is git-ignored, so a render never downloads anything.
#' `TIDYKASP_ELK_DIR` wins whenever it is set, even when it names a directory
#' that holds no engine: that is how a caller (and a test) says "none here".
#' @return a path, or `NA_character_` when no vendored engine is visible.
#' @keywords internal
#' @noRd
decision_solver_dir <- function() {
  env <- Sys.getenv("TIDYKASP_ELK_DIR", "")
  if (nzchar(env)) {
    return(if (dir.exists(env)) normalizePath(env, mustWork = TRUE) else NA_character_)
  }
  cand <- c(
    file.path(getwd(), ".tools", "elk"),
    file.path("..", "..", ".tools", "elk"),
    as.character(fs::path(cache_tools_dir(), "elk"))
  )
  hit <- cand[file.exists(file.path(cand, "render-layout.js"))]
  if (!length(hit)) NA_character_ else normalizePath(hit[[1L]], mustWork = TRUE)
}

#' The node executable the solver runs under, or `NA` when there is none
#' @keywords internal
#' @noRd
decision_solver_node <- function() {
  node <- Sys.which("node")
  if (nzchar(node)) node else NA_character_
}

#' Is the layout engine usable right now?
#' @return `TRUE` when the script, its modules and a `node` are all present.
#' @keywords internal
#' @noRd
decision_solver_available <- function() {
  dir <- decision_solver_dir()
  !nzchar(Sys.getenv("TIDYKASP_NO_ELK")) &&
    !is.na(dir) &&
    dir.exists(file.path(dir, "node_modules")) &&
    !is.na(decision_solver_node())
}

#' The versions that place a decision graph: ELK, libavoid's glue, and node
#'
#' Read from the installed packages, not from the lockfile: a lockfile names
#' what should be there, and a stamp must name what ran.  A missing module is
#' `NA`, never omitted.
#' @return a list with `elk`, `libavoid`, `opentype` and `node` (each a string
#'   or `NA_character_`).
#' @keywords internal
#' @noRd
decision_engine_versions <- function(dir = decision_solver_dir()) {
  installed <- function(path) {
    if (is.na(dir)) {
      return(NA_character_)
    }
    p <- file.path(dir, "node_modules", path, "package.json")
    if (!file.exists(p)) {
      return(NA_character_)
    }
    tryCatch(as.character(jsonlite::fromJSON(p)$version), error = function(e) NA_character_)
  }
  list(
    elk = installed("elkjs"),
    libavoid = installed("@mr_mint/elkjs-libavoid"),
    opentype = installed("opentype.js"),
    node = decision_node_version()
  )
}

#' The node runtime's version (`20.19.2`, no leading `v`)
#' @keywords internal
#' @noRd
decision_node_version <- function() {
  node <- decision_solver_node()
  if (is.na(node)) {
    return(NA_character_)
  }
  res <- tryCatch(run_external(node, "--version", timeout = 10), error = function(e) NULL)
  if (is.null(res) || res$status != 0L || !length(res$stdout)) {
    return(NA_character_)
  }
  sub("^v", "", trimws(res$stdout[[1L]]))
}

#' Run the engine once on a two-box graph; the installer's only proof
#'
#' `node_modules/` can exist and still be unusable (a partial `npm ci`, a
#' missing native module), so installation is verified by running the engine,
#' never by looking at the tree.
#' @return `list(ok, message)`: `message` is the engine's stderr when it failed.
#' @keywords internal
#' @noRd
decision_solver_probe <- function(dir = decision_solver_dir()) {
  if (is.na(dir) || !file.exists(file.path(dir, "render-layout.js"))) {
    return(list(ok = FALSE, message = "no render-layout.js"))
  }
  node <- decision_solver_node()
  if (is.na(node)) {
    return(list(ok = FALSE, message = "node is not on the PATH"))
  }
  font <- tryCatch(decision_font_file(FALSE), error = function(e) NULL)
  if (is.null(font)) {
    return(list(ok = FALSE, message = "no TrueType font for the engine"))
  }
  req <- list(
    nodes = list(
      list(id = "a", label = "start", group = "g", kind = "start"),
      list(id = "b", label = "check", group = "g", kind = "check")
    ),
    edges = list(list(from = "a", to = "b", kind = "pass")),
    style = list(
      font_file = font, bold_file = decision_font_file(TRUE),
      font_size = 8, line_height = 1.25, max_width = 96,
      pad_x = 5, pad_y = 3, margin = 14, segment_penalty = 50,
      crossing_penalty = 20, shape_buffer = 8, nudge = 3
    )
  )
  req_file <- tempfile(fileext = ".json")
  on.exit(unlink(req_file), add = TRUE)
  writeLines(jsonlite::toJSON(req, auto_unbox = TRUE, null = "null"), req_file)
  res <- tryCatch(
    run_external(
      node,
      args = c(file.path(dir, "render-layout.js"), req_file),
      stdout = "|", stderr = "|", timeout = 60
    ),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    return(list(ok = FALSE, message = conditionMessage(res)))
  }
  if (res$status != 0L) {
    return(list(ok = FALSE, message = trimws(paste(res$stderr, collapse = "\n"))))
  }
  out <- tryCatch(jsonlite::fromJSON(res$stdout), error = function(e) NULL)
  if (is.null(out) || is.null(out$nodes) || nrow(out$nodes) < 2L) {
    return(list(ok = FALSE, message = "the engine returned no placement"))
  }
  list(ok = TRUE, message = NA_character_)
}

#' Refuse a render that has no working engine
#'
#' Raised instead of drawing a degraded placement: the fallback drawing is
#' legal SVG and cannot be told from a solved one by looking at it, so it is
#' only available on an explicit `fallback = TRUE`.
#' @keywords internal
#' @noRd
layout_missing_abort <- function(reason) {
  abort_msg(
    "The decision layout engine is not available.",
    x = reason,
    i = "Install it with `marker_install_tools()` (runs `npm ci` in `.tools/elk`).",
    i = "Or point `TIDYKASP_ELK_DIR` at an installed engine.",
    class = "marker_layout_missing"
  )
}

#' The font file the solver measures text with
#'
#' Text is measured from the *real* face: the solver parses the TTF with
#' opentype.js, so a box is exactly as wide as the label it holds.  A missing
#' file falls back to Liberation Sans, then DejaVu, then Helvetica.
#' @param bold measure with the bold face (hard-gate boxes are drawn bold).
#' @return a path to a TTF.
#' @keywords internal
#' @noRd
decision_font_file <- function(bold = FALSE) {
  face <- if (bold) "LiberationSans-Bold.ttf" else "LiberationSans-Regular.ttf"
  fallback <- if (bold) "DejaVuSans-Bold.ttf" else "DejaVuSans.ttf"
  cand <- c(
    Sys.getenv("TIDYKASP_ELK_FONT", ""),
    file.path("/usr/share/fonts/truetype/liberation", face),
    file.path("/usr/share/fonts/truetype/dejavu", fallback),
    "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"
  )
  hit <- cand[nzchar(cand) & file.exists(cand)]
  if (!length(hit)) stop("no TrueType font found for the decision layout", call. = FALSE)
  hit[[1L]]
}

#' Solve one decision graph: boxes measured, placed and edges routed
#'
#' @param graph the structure (`marker_decision_graph()`, or any graph whose
#'   nodes carry `name`, `label`, `stage`, `kind`, `hard`).
#' @param style a [decision_style()].
#' @return a list with `width`, `height`, `nodes` (id, x, y, w, h, lines),
#'   `edges` (from, to, kind, points) and `groups` (id, x, y, w, h), in points
#'   with y down.  A missing or failing engine raises `marker_layout_missing`:
#'   [decision_render()] offers the degraded placement only on `fallback = TRUE`.
#' @keywords internal
#' @noRd
decision_solve <- function(graph, style = decision_style()) {
  if (!decision_solver_available()) {
    layout_missing_abort(
      if (nzchar(Sys.getenv("TIDYKASP_NO_ELK"))) {
        "`TIDYKASP_NO_ELK` is set."
      } else if (is.na(decision_solver_dir())) {
        "no vendored engine is visible from here."
      } else if (is.na(decision_solver_node())) {
        "`node` is not on the PATH."
      } else {
        "the engine has no installed modules (`node_modules/`)."
      }
    )
  }
  n <- decision_graph_nodes(graph)
  e <- decision_edges(graph)
  req <- list(
    nodes = lapply(seq_len(nrow(n)), function(i) {
      list(
        id = n$name[i], label = n$label[i],
        group = n$group[i], kind = n$kind[i],
        status = n$status[i],
        bold = if (!is.na(n$class[i])) identical(n$class[i], "H") else isTRUE(n$hard[i])
      )
    }),
    edges = lapply(seq_len(nrow(e)), function(i) {
      list(from = e$from[i], to = e$to[i], kind = e$kind[i])
    }),
    style = list(
      font_file = decision_font_file(FALSE),
      bold_file = decision_font_file(TRUE),
      font_size = style$font_size,
      line_height = style$line_height,
      max_width = style$wrap,
      pad_x = style$pad_x,
      pad_y = style$pad_y,
      margin = style$margin,
      segment_penalty = style$segment_penalty,
      crossing_penalty = style$crossing_penalty,
      shape_buffer = style$shape_buffer,
      nudge = style$nudge
    )
  )
  dir <- decision_solver_dir()
  # `stdin` in processx is a *file path* (a JSON string is parsed as a filename
  # and overruns ENAMETOOLONG), so the request goes through a temp file and the
  # reply comes back on a pipe
  req_file <- tempfile(fileext = ".json")
  on.exit(unlink(req_file), add = TRUE)
  writeLines(jsonlite::toJSON(req, auto_unbox = TRUE, null = "null", digits = NA), req_file)
  res <- tryCatch(
    run_external(
      decision_solver_node(),
      args = c(file.path(dir, "render-layout.js"), req_file),
      stdout = "|", stderr = "|", timeout = 60
    ),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    layout_missing_abort(paste("the engine failed to run:", conditionMessage(res)))
  }
  if (res$status != 0L) {
    layout_missing_abort(paste("the engine failed (status", res$status, "):", trimws(res$stderr)))
  }
  out <- tryCatch(jsonlite::fromJSON(res$stdout, simplifyDataFrame = TRUE), error = function(e) NULL)
  if (is.null(out) || is.null(out$nodes) || !nrow(out$nodes)) {
    layout_missing_abort("the engine returned no placement.")
  }
  out
}

#' The structure a solver consumes: ids, labels, groups, kinds - no positions
#'
#' The schema carries `x`/`y`/`order` because the text export walks it in
#' pipeline order; none of that reaches the solver.  `stage` becomes the group
#' (the band a node is drawn inside) and `hard` becomes `bold`.
#' @param graph a `tbl_graph` from [marker_decision_graph()].
#' @return a tibble: `name`, `label`, `group`, `kind`, `hard`, `status`.
#' @keywords internal
#' @noRd
decision_graph_nodes <- function(graph) {
  n <- tidygraph::as_tibble(graph)
  tibble::tibble(
    name = n$name,
    label = n$label,
    group = as.character(n$stage),
    kind = as.character(n$kind),
    hard = if ("hard" %in% names(n)) true_or_false(n$hard) else FALSE,
    class = if ("class" %in% names(n)) as.character(n$class) else NA_character_,
    status = if ("status" %in% names(n)) as.character(n$status) else "neutral"
  )
}

# logical vector, never NA (an NA would break `isTRUE` in the solver request)
true_or_false <- function(x) {
  !is.na(x) & x
}
