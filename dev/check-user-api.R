# =============================================================================
#  dev/check-user-api.R  --  the user API surface gate
# =============================================================================
#  Checks that docs/user-api-surface.csv and docs/user-api-graph.dot still
#  describe the exported surface:
#
#    1. every NAMESPACE export has a kind = "export" row, and no row is stale
#    2. every S3method(generic, class) has a kind = "s3method" row
#    3. every row has a known role, a boolean user_facing and a class
#    4. every export is named in docs/user-api-surface.md
#    5. every confirmed edge in the MD exists, fits by class, and is in the graph
#    6. docs/user-api-graph.dot is exactly what this script generates
#
#  The graph is derived, never hand-edited.  `--write` regenerates the DOT file:
#
#      Rscript dev/check-user-api.R --write
#      Rscript dev/check-user-api.R
#
#  Exit 1 on any failure.  Base R only: the gate runs before any package load.
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
} else {
  getwd()
}
setwd(root)

failures <- character()
source(file.path(root, "dev", "check-reporter.R"))
source(file.path(root, "dev", "namespace-read.R"))

csv_path <- file.path(root, "docs", "user-api-surface.csv")
md_path <- file.path(root, "docs", "user-api-surface.md")
dot_path <- file.path(root, "docs", "user-api-graph.dot")

ROLES <- c(
  "ingest", "design", "specificity", "assembly", "criteria",
  "decision", "artefact", "export", "service"
)
UNTYPED <- c("none", "any", "character", "numeric", "integer", "logical", "tibble", "path")
TERMINAL <- c(
  "files", "artefact", "decision", "plot", "svg", "report", "recipe",
  "explain", "readout", "risk", "replay", "pareto", "informativeness",
  "verdict", "tube_pairs", "registry", "capacity"
)

read_exports <- function(path) {
  namespace_file(path)$exports
}

read_s3 <- function(path) {
  namespace_file(path)$s3
}

# Top-level `name <- function(...)` definitions, so the CSV can be compared
# with the code without loading the package (this gate runs before `load_all`).
read_formals <- function(dir) {
  call_name <- function(cl) {
    if (!is.call(cl)) {
      return(NA_character_)
    }
    h <- cl[[1L]]
    if (is.name(h)) as.character(h) else NA_character_
  }
  out <- list()
  for (path in list.files(dir, "\\.R$", full.names = TRUE)) {
    exprs <- tryCatch(parse(path, keep.source = FALSE), error = function(e) NULL)
    if (is.null(exprs)) next
    for (e in as.list(exprs)) {
      if (!is.call(e) || length(e) != 3L) next
      # the binding may be named by a string: `"+.marker_plan" <- function`
      # is a top-level definition like any other (ZV264, ADR 0197)
      lhs <- if (is.name(e[[2L]])) {
        as.character(e[[2L]])
      } else if (is.character(e[[2L]]) && length(e[[2L]]) == 1L) {
        e[[2L]]
      } else {
        NULL
      }
      if (is.null(lhs)) next
      if (!call_name(e) %in% c("<-", "=") || !identical(call_name(e[[3L]]), "function")) next
      fs <- e[[3L]][[2L]]
      is_req <- vapply(as.list(fs), function(d) identical(d, quote(expr = )), logical(1))
      nm <- names(fs)
      out[[lhs]] <- list(
        required = as.character(setdiff(nm[is_req], "...")),
        optional = as.character(setdiff(nm[!is_req], "...")),
        only_dots = identical(as.character(nm), "...")
      )
    }
  }
  out
}

# The reader is the gate's whole claim, so it is probed on every run: every
# spelling R accepts must name the same directive (ADR 0197).
local({
  probe <- namespace_directives(c(
    "export(foo)", "export (bar)", "export(", "  baz", ")", "export(\"quoted\")",
    "S3method(print, foo)", "S3method (print, \"baz\")",
    "importFrom(stats, median)"
  ))
  if (setequal(probe$exports, c("foo", "bar", "baz", "quoted")) &&
    setequal(probe$s3, c("print.foo", "print.baz")) &&
    identical(probe$import_from, "median")) {
    ok("NAMESPACE reader sees every spelling of a directive")
  } else {
    note("NAMESPACE reader missed a spelling: ", paste(probe$exports, collapse = ", "))
  }
})

# The formals reader has the same claim, so it is probed on a quoted binding:
# `"+.marker_plan" <- function` is a definition, not an anonymous unit (ZV264).
local({
  dir <- tempfile("user-api-probe")
  dir.create(dir)
  writeLines('"quoted_name" <- function(a, b = 1) a', file.path(dir, "probe.R"))
  probe <- read_formals(dir)
  unlink(dir, recursive = TRUE)
  seen <- probe[["quoted_name"]]
  if (identical(seen$required, "a") && identical(seen$optional, "b")) {
    ok("formals reader sees a quoted definition")
  } else {
    note("formals reader missed a quoted definition")
  }
})

if (!file.exists(csv_path)) {
  note("missing ", csv_path)
  quit(status = 1L)
}
if (!file.exists(md_path)) note("missing ", md_path)

api <- read.csv(csv_path, colClasses = "character", check.names = FALSE)
required_cols <- c(
  "function", "kind", "role", "user_facing", "required_args",
  "optional_args", "inputs", "output", "output_class", "entry_point",
  "leaf", "notes"
)
missing_cols <- setdiff(required_cols, names(api))
if (length(missing_cols)) {
  note("CSV is missing columns: ", paste(missing_cols, collapse = ", "))
  quit(status = 1L)
}

exports <- read_exports(file.path(root, "NAMESPACE"))
s3 <- read_s3(file.path(root, "NAMESPACE"))

# 1. coverage both ways -------------------------------------------------------
csv_export <- api[['function']][api$kind == "export"]
csv_s3 <- api[['function']][api$kind == "s3method"]

miss_exp <- setdiff(exports, csv_export)
stale_exp <- setdiff(csv_export, exports)
miss_s3 <- setdiff(s3, csv_s3)
stale_s3 <- setdiff(csv_s3, s3)

if (length(miss_exp)) note("export without a CSV row: ", paste(miss_exp, collapse = ", "))
if (length(stale_exp)) note("CSV export row is stale: ", paste(stale_exp, collapse = ", "))
if (length(miss_s3)) note("S3 method without a CSV row: ", paste(miss_s3, collapse = ", "))
if (length(stale_s3)) note("CSV S3 row is stale: ", paste(stale_s3, collapse = ", "))
if (anyDuplicated(api[['function']])) {
  note("duplicate function rows: ", paste(unique(api[['function']][duplicated(api[['function']])]), collapse = ", "))
}
if (!length(miss_exp) && !length(stale_exp) && !length(miss_s3) && !length(stale_s3)) {
  ok("CSV covers ", length(exports), " exports and ", length(s3), " S3 methods")
}

# 1b. every row's args are the function's formals ----------------------------
split_args <- function(x) {
  if (is.na(x) || !nzchar(x)) {
    return(character())
  }
  setdiff(strsplit(x, ";", fixed = TRUE)[[1L]], "...")
}
s3_generics <- unique(vapply(strsplit(s3, ".", fixed = TRUE), `[[`, character(1), 1L))
api_formals <- read_formals(file.path(root, "R"))
arg_bad <- character()
for (i in seq_len(nrow(api))) {
  if (api$kind[[i]] != "export") next
  fn <- api[['function']][[i]]
  f <- api_formals[[fn]]
  if (is.null(f)) {
    arg_bad <- c(arg_bad, paste0(fn, ": no top-level definition in R/"))
    next
  }
  # an S3 generic names its first argument `x`, the CSV names the domain object;
  # a forwarding alias (`function(...)`) documents the arguments it passes on.
  if (fn %in% s3_generics || f$only_dots) next
  want_req <- sort(split_args(api$required_args[[i]]))
  want_opt <- sort(split_args(api$optional_args[[i]]))
  if (!identical(want_req, sort(f$required))) {
    arg_bad <- c(arg_bad, paste0(
      fn, ": required_args (", paste(want_req, collapse = ","), ") != formals (",
      paste(f$required, collapse = ","), ")"
    ))
  }
  if (!identical(want_opt, sort(f$optional))) {
    arg_bad <- c(arg_bad, paste0(
      fn, ": optional_args (", paste(want_opt, collapse = ","), ") != formals (",
      paste(f$optional, collapse = ","), ")"
    ))
  }
}
if (length(arg_bad)) {
  note("CSV args disagree with the code: ", paste(arg_bad, collapse = "; "))
} else {
  ok("every CSV row's args are the function's formals")
}

# 2. field contracts ---------------------------------------------------------
bad_role <- setdiff(unique(api$role), ROLES)
if (length(bad_role)) note("unknown role: ", paste(bad_role, collapse = ", "))
bad_kind <- setdiff(unique(api$kind), c("export", "s3method"))
if (length(bad_kind)) note("unknown kind: ", paste(bad_kind, collapse = ", "))
bad_bool <- unique(api$user_facing[!api$user_facing %in% c("TRUE", "FALSE")])
if (length(bad_bool)) note("user_facing is not TRUE/FALSE: ", paste(bad_bool, collapse = ", "))
bad_entry <- unique(api$entry_point[!api$entry_point %in% c("TRUE", "FALSE")])
if (length(bad_entry)) note("entry_point is not TRUE/FALSE: ", paste(bad_entry, collapse = ", "))
bad_leaf <- unique(api$leaf[!api$leaf %in% c("TRUE", "FALSE")])
if (length(bad_leaf)) note("leaf is not TRUE/FALSE: ", paste(bad_leaf, collapse = ", "))
empty_class <- api[['function']][!nzchar(api$output_class)]
if (length(empty_class)) note("empty output_class: ", paste(empty_class, collapse = ", "))
empty_inputs <- api[['function']][!nzchar(api$inputs)]
if (length(empty_inputs)) note("empty inputs (use `none`): ", paste(empty_inputs, collapse = ", "))
if (!length(bad_role) && !length(bad_kind) && !length(bad_bool) &&
  !length(bad_entry) && !length(bad_leaf) && !length(empty_class) &&
  !length(empty_inputs)) {
  ok("all rows have role, kind, booleans, inputs and an output class")
}

# 3. the MD names every export ----------------------------------------------
md <- if (file.exists(md_path)) paste(readLines(md_path, warn = FALSE), collapse = "\n") else ""
unmentioned <- exports[!vapply(
  exports, function(fn) grepl(paste0("`", fn, "()`"), md, fixed = TRUE), logical(1)
)]
if (length(unmentioned)) {
  note("export not named in the MD inventory: ", paste(unmentioned, collapse = ", "))
} else {
  ok("MD names all ", length(exports), " exports")
}

# 4. class fit and graph -----------------------------------------------------
split_inputs <- function(x) {
  if (!nzchar(x) || x == "none") character() else strsplit(x, ";", fixed = TRUE)[[1L]]
}
fits <- function(out, input) {
  any(out %in% input) || ("assay" %in% out && "marker" %in% input)
}

api_exp <- api[api$kind == "export", , drop = FALSE]
special <- data.frame(
  a = "+.marker_plan", b = "decision", c = "plan;targets;context;tech",
  d = "plan", e = "TRUE", f = "FALSE", g = "FALSE",
  stringsAsFactors = FALSE
)
names(special) <- c("function", "role", "inputs", "output_class", "user_facing", "entry_point", "leaf")
nodes <- rbind(
  api_exp[, c("function", "role", "inputs", "output_class", "user_facing", "entry_point", "leaf")],
  special
)

edge <- do.call(rbind, lapply(seq_len(nrow(nodes)), function(i) {
  out <- nodes$output_class[[i]]
  if (out %in% UNTYPED) {
    return(NULL)
  }
  to <- vapply(seq_len(nrow(nodes)), function(j) {
    if (i == j) {
      return(FALSE)
    }
    any(fits(out, split_inputs(nodes$inputs[[j]])))
  }, logical(1))
  if (!any(to)) {
    return(NULL)
  }
  data.frame(from = nodes[['function']][[i]], to = nodes[['function']][to], class = out)
}))
if (is.null(edge)) edge <- data.frame(from = character(), to = character(), class = character())
edge <- unique(edge)
indeg <- table(factor(edge$to, levels = nodes[['function']]))
outdeg <- table(factor(edge$from, levels = nodes[['function']]))

# confirmed edges ------------------------------------------------------------
md_lines <- strsplit(md, "\n", fixed = TRUE)[[1L]]
start <- match("<!-- confirmed-edges:start -->", md_lines)
end <- match("<!-- confirmed-edges:end -->", md_lines)
if (is.na(start) || is.na(end) || end <= start) {
  note("MD has no confirmed-edges block")
  conf <- data.frame(from = character(), to = character(), source = character())
} else {
  block <- md_lines[(start + 1L):(end - 1L)]
  block <- block[nzchar(trimws(block))]
  m <- regexec("^- `([^`]+)` -> `([^`]+)` — (.*)$", block)
  hits <- regmatches(block, m)
  ok_lines <- vapply(hits, length, integer(1)) == 4L
  if (!all(ok_lines)) note("malformed confirmed edge line(s): ", paste(block[!ok_lines], collapse = " | "))
  conf <- do.call(rbind, lapply(hits[ok_lines], function(h) {
    data.frame(from = h[[2L]], to = h[[3L]], source = h[[4L]], stringsAsFactors = FALSE)
  }))
  if (is.null(conf)) conf <- data.frame(from = character(), to = character(), source = character())
}

if (nrow(conf)) {
  known <- c(nodes[['function']], "report", "panel")
  bad_end <- conf[!conf$from %in% known | !conf$to %in% known, , drop = FALSE]
  if (nrow(bad_end)) {
    note("confirmed edge names an unknown function: ",
      paste(unique(c(bad_end$from, bad_end$to)), collapse = ", "))
  }
  fit_ok <- vapply(seq_len(nrow(conf)), function(i) {
    a <- conf$from[[i]]
    b <- conf$to[[i]]
    if (a %in% c("report", "panel") || b %in% c("report", "panel")) {
      return(TRUE)
    }
    out <- nodes$output_class[match(a, nodes[['function']])]
    any(fits(out, split_inputs(nodes$inputs[match(b, nodes[['function']])])))
  }, logical(1))
  if (!all(fit_ok)) {
    note("confirmed edge does not fit by class: ",
      paste(paste0(conf$from[!fit_ok], " -> ", conf$to[!fit_ok]), collapse = ", "))
  }
  in_graph <- paste(conf$from, conf$to) %in% paste(edge$from, edge$to)
  if (!all(in_graph)) {
    note("confirmed edge missing from the generated graph: ",
      paste(paste0(conf$from[!in_graph], " -> ", conf$to[!in_graph]), collapse = ", "))
  }
  if (all(fit_ok) && all(in_graph)) ok("all ", nrow(conf), " confirmed edges fit and are in the graph")
}

# 5. DOT ---------------------------------------------------------------------
palette <- c(
  ingest = "#cfe8ff", design = "#d9f2d9", specificity = "#ffe6cc",
  assembly = "#e6d9f2", criteria = "#fff2b3", decision = "#f2d9e6",
  artefact = "#d9ecec", export = "#e8e8e8", service = "#f5f5f5"
)
shape_of <- function(i) {
  if (nodes$entry_point[[i]] == "TRUE") {
    "invhouse"
  } else if (nodes$leaf[[i]] == "TRUE") {
    "box"
  } else {
    "ellipse"
  }
}
dot_escape <- function(x) gsub('"', '\\\\"', x, fixed = TRUE)

dot <- c(
  "// Generated by dev/check-user-api.R --write. Do not edit by hand.",
  "digraph user_api {",
  '  graph [rankdir=LR, overlap=false, splines=true, fontname="Helvetica", bgcolor="white"];',
  '  node [fontname="Helvetica", fontsize=9, style="filled", color="#555555"];',
  '  edge [color="#b0b0b0", arrowsize=0.6];'
)
for (role in ROLES) {
  idx <- which(nodes$role == role)
  if (!length(idx)) next
  dot <- c(dot, sprintf('  subgraph cluster_%s {', role))
  dot <- c(dot, sprintf('    label="%s"; style="rounded,dashed"; color="#cccccc";', role))
  for (i in idx) {
    style <- if (nodes$user_facing[[i]] == "TRUE") "filled" else "filled,dashed"
    dot <- c(dot, sprintf(
      '    "%s" [label="%s", shape=%s, style="%s", fillcolor="%s"];',
      dot_escape(nodes[['function']][[i]]), dot_escape(nodes[['function']][[i]]),
      shape_of(i), style, palette[[role]]
    ))
  }
  dot <- c(dot, "  }")
}
conf_key <- paste(conf$from, conf$to)
for (i in seq_len(nrow(edge))) {
  is_conf <- paste(edge$from[[i]], edge$to[[i]]) %in% conf_key
  attrs <- if (is_conf) {
    ' [color="#222222", penwidth=2.2]'
  } else {
    sprintf(' [color="#c8c8c8", penwidth=0.6]')
  }
  dot <- c(dot, sprintf(
    '  "%s" -> "%s"%s;', dot_escape(edge$from[[i]]),
    dot_escape(edge$to[[i]]), attrs
  ))
}
dot <- c(dot, "}")

write_dot <- "--write" %in% commandArgs(trailingOnly = TRUE)
if (write_dot) {
  writeLines(dot, dot_path)
  ok("wrote ", basename(dot_path), " (", nrow(nodes), " nodes, ", nrow(edge), " edges)")
} else if (!file.exists(dot_path)) {
  note("missing ", dot_path, "; run with --write")
} else {
  committed <- readLines(dot_path, warn = FALSE)
  if (!identical(committed, dot)) {
    note("DOT is stale; run `Rscript dev/check-user-api.R --write`")
  } else {
    ok("DOT matches the generated graph (", nrow(nodes), " nodes, ", nrow(edge), " edges)")
  }
}

# 6. executable scenarios ----------------------------------------------------
# ADR 0008: a scenario is a typed path, not a script.  Every named function is
# on the surface, every declared class is the one the CSV promises, and a day-1
# step after the first consumes an earlier step's output (a DAG, because J1
# branches assay -> results and assay -> primers).
paths_path <- file.path(root, "tests", "testthat", "fixtures", "scenarios", "paths.csv")
if (file.exists(paths_path)) {
  paths <- read.csv(paths_path, colClasses = "character", check.names = FALSE)
  need <- c("scenario", "day", "step", "function", "input_class", "output_class")
  miss <- setdiff(need, names(paths))
  if (length(miss)) {
    note("scenario paths.csv is missing columns: ", paste(miss, collapse = ", "))
  } else {
    allowed_service <- c("mcp_dispatch")
    api_out <- setNames(api$output_class, api[['function']])
    api_in <- setNames(api$inputs, api[['function']])
    bad_fn <- paths[['function']][
      !paths[['function']] %in% c(exports, s3, allowed_service)
    ]
    if (length(bad_fn)) {
      note("scenario names a function outside the export/S3 surface: ",
        paste(unique(bad_fn), collapse = ", "))
    }
    bad_out <- paths[['function']][
      paths[['function']] %in% names(api_out) &
        paths$output_class != api_out[paths[['function']]]
    ]
    if (length(bad_out)) {
      note("scenario output_class disagrees with the CSV: ",
        paste(unique(bad_out), collapse = ", "))
    }
    bad_in <- paths[['function']][
      paths[['function']] %in% names(api_in) &
        !vapply(seq_len(nrow(paths)), function(i) {
          fn <- paths[['function']][[i]]
          if (!fn %in% names(api_in)) {
            return(TRUE)
          }
          want <- paths$input_class[[i]]
          want %in% c(UNTYPED, split_inputs(api_in[[fn]])) || fits(want, split_inputs(api_in[[fn]]))
        }, logical(1))
    ]
    if (length(bad_in)) {
      note("scenario input_class is not an input of the function: ",
        paste(unique(bad_in), collapse = ", "))
    }
    day1 <- paths[paths$day == "1", , drop = FALSE]
    bad_edge <- character()
    for (sc in unique(day1$scenario)) {
      s <- day1[day1$scenario == sc, , drop = FALSE]
      seen <- character()
      for (i in seq_len(nrow(s))) {
        if (i > 1L && !s$input_class[[i]] %in% seen) {
          bad_edge <- c(bad_edge, paste0(sc, ":", s$step[[i]], " ", s[['function']][[i]]))
        }
        seen <- c(seen, s$output_class[[i]])
      }
    }
    if (length(bad_edge)) {
      note("scenario step does not consume an earlier output: ",
        paste(bad_edge, collapse = ", "))
    }
    missing_test <- character()
    no_metrics <- character()
    for (sc in unique(paths$scenario)) {
      f <- file.path(root, "tests", "testthat", paste0("test-scenario-", tolower(sc), ".R"))
      if (!file.exists(f)) {
        missing_test <- c(missing_test, basename(f))
        next
      }
      # ADR 0008 §2: the run writes a per-scenario duration row, so the daily
      # report can compute p95 and cost per route
      if (!any(grepl(paste0("scenario_timer\\(\"", sc, "\"\\)"), readLines(f, warn = FALSE)))) {
        no_metrics <- c(no_metrics, basename(f))
      }
    }
    if (length(missing_test)) {
      note("scenario has no test: ", paste(missing_test, collapse = ", "))
    }
    if (length(no_metrics)) {
      note("scenario has no stage=scenario timer: ", paste(no_metrics, collapse = ", "))
    }
    if (!length(bad_fn) && !length(bad_out) && !length(bad_in) &&
      !length(bad_edge) && !length(missing_test) && !length(no_metrics)) {
      ok(
        "scenario paths: ", length(unique(paths$scenario)), " scenarios, ",
        nrow(day1), " day-1 step(s), all typed, each with a run timer"
      )
    }
  }
} else {
  note("missing ", paths_path)
}

# 6c. the MD counts the same table ------------------------------------------
md_rows <- regmatches(md, gregexpr("\\| [^|]+ \\| \\*\\*[0-9]+\\*\\* \\|", md))[[1L]]
md_key <- trimws(sub("^\\| ([^|]+) \\|.*$", "\\1", md_rows))
md_val <- as.integer(sub(".*\\*\\*([0-9]+)\\*\\*.*", "\\1", md_rows))
get_count <- function(prefix) {
  i <- which(startsWith(md_key, prefix))
  if (length(i) != 1L) NA_integer_ else md_val[[i]]
}
expected_counts <- c(
  "Экспортов в `NAMESPACE`" = sum(api$kind == "export"),
  "S3-методов" = sum(api$kind == "s3method"),
  "Всего записей в CSV" = nrow(api),
  "Пользовательских" = sum(api$user_facing == "TRUE"),
  "Служебных" = sum(api$user_facing == "FALSE"),
  "Типизированных рёбер в графе" = nrow(edge),
  "Точек входа" = sum(nodes$entry_point == "TRUE"),
  "Листьев" = sum(nodes$leaf == "TRUE"),
  "Изолятов" = sum(indeg == 0 & outdeg == 0)
)
bad_counts <- names(expected_counts)[vapply(
  names(expected_counts),
  function(k) {
    actual <- get_count(k)
    is.na(actual) || actual != expected_counts[[k]]
  },
  logical(1)
)]
if (length(bad_counts)) {
  for (k in bad_counts) {
    note("MD count is stale for ", k, ": ", get_count(k), " vs ", expected_counts[[k]])
  }
} else {
  ok("MD counts match the computed table")
}
graph_line <- regmatches(md, regexpr("Отрисовка графа \\([0-9]+ узлов, [0-9]+ ребр", md))
graph_ok <- length(graph_line) == 1L &&
  grepl(paste0("\\(", nrow(nodes), " узлов, ", nrow(edge), " ребр"), graph_line)
if (!graph_ok) {
  note("MD graph line is stale: expected ", nrow(nodes), " nodes, ", nrow(edge), " edges")
}

# 6d. prose snapshots carry a machine-checked marker --------------------------
# The queue header and the plan quoted the surface counts by hand and drifted
# (207/48/934/29 against the 213/52/941/63/120/27 this script computes).
# A file that states the counts must carry `<!-- api-counts: ... -->` with the
# numbers in the order below; the gate compares the marker, not the prose.
count_order <- c(
  "exports" = sum(api$kind == "export"),
  "s3methods" = sum(api$kind == "s3method"),
  "csv_rows" = nrow(api),
  "user_facing" = sum(api$user_facing == "TRUE"),
  "edges" = nrow(edge),
  "entries" = sum(nodes$entry_point == "TRUE"),
  "leaves" = sum(nodes$leaf == "TRUE"),
  "isolates" = sum(indeg == 0 & outdeg == 0)
)
want_marker <- paste0(
  "<!-- api-counts: ",
  paste(as.integer(count_order), collapse = "/"), " -->"
)
marker_files <- c("ROADMAP.md", "docs/plans/2026-11-27-integration-3day.md")
bad_marker <- character()
for (f in marker_files) {
  p <- file.path(root, f)
  if (!file.exists(p)) next
  got <- regmatches(
    readLines(p, warn = FALSE),
    regexpr("<!-- api-counts: [0-9/]+ -->", readLines(p, warn = FALSE))
  )
  got <- unique(got[nzchar(got)])
  if (length(got) != 1L) {
    bad_marker <- c(bad_marker, paste0(f, ": expected one api-counts marker"))
  } else if (!identical(got, want_marker)) {
    bad_marker <- c(bad_marker, paste0(f, ": ", got, " is stale, want ", want_marker))
  }
}
if (length(bad_marker)) {
  for (b in bad_marker) note(b)
} else {
  ok("prose api-counts markers match the computed table")
}

# 7. summary -----------------------------------------------------------------
counts <- table(factor(nodes$role, levels = ROLES))
message(
  "  api  ", nrow(nodes), " nodes, ", nrow(edge), " typed edges; roles: ",
  paste(names(counts), as.integer(counts), sep = "=", collapse = " ")
)
message(
  "  api  ", sum(nodes$entry_point == "TRUE"), " entries, ",
  sum(nodes$leaf == "TRUE"), " leaves, ",
  sum(indeg == 0 & outdeg == 0), " isolates"
)

if (length(failures)) {
  message("\nFAIL user-api: ", length(failures), " problem(s)")
  for (f in failures) message("  - ", f)
  quit(status = 1L)
}
message("ok user-api")
