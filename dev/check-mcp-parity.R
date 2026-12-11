# =============================================================================
#  dev/check-mcp-parity.R  --  the MCP contract gate (ADR 0011 section 3)
# =============================================================================
#  One static gate over the machine interface.  It reads files; it does not
#  start a server.  Runtime behaviour stays in test-mcp.R and
#  test-mcp-validation.R.
#
#    1. mcp_tool_specs() names == schema.json $defs.inputSchemas, each published
#       inputSchema equals the runtime one as JSON, and every spec has a handler
#    2. every schema `required` argument is read by the handler (through
#       mcp_arg/mcp_int/mcp_chr/mcp_named_chr/mcp_num, following mcp_* helpers)
#       and every argument the handler reads is declared in `properties`
#    3. every schema keyword is one the validator enforces; a top-level
#       `properties` object is closed; enum/minimum/maximum/pattern are
#       well-formed and match their declared type
#    4. annotations agree with MCP_MUTATING_TOOLS (only marker_technology is
#       non-read-only)
#    5. every package function a handler calls is an export (or an S3 method)
#       with a row in docs/user-api-surface.csv
#    6. every J1-J7 scenario has a tool path in docs/mcp-parity.csv, or is
#       listed there as human_only with a reason
#
#      Rscript dev/check-mcp-parity.R
#
#  Exit 1 on any failure.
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
source(file.path(root, "dev", "template-code.R"))

tools_path <- file.path(root, "inst", "mcp", "tools.R")
schema_path <- file.path(root, "inst", "mcp", "schema.json")
api_path <- file.path(root, "docs", "user-api-surface.csv")
parity_path <- file.path(root, "docs", "mcp-parity.csv")

if (!file.exists(tools_path)) {
  note("missing ", tools_path)
  stop("cannot read the MCP registry")
}

pkgload::load_all(root, quiet = TRUE, export_all = FALSE)
mcp_env <- new.env(parent = asNamespace("tidymarkers"))
sys.source(tools_path, envir = mcp_env)
specs <- mcp_env$mcp_tool_specs()
tool_names <- names(specs)
ok("registry: ", length(tool_names), " tool(s)")

# -- 1. registry vs published schema ----------------------------------------

schema <- jsonlite::fromJSON(schema_path, simplifyVector = FALSE)
published <- names(schema$`$defs`$inputSchemas)
if (!setequal(tool_names, published)) {
  for (nm in setdiff(tool_names, published)) note("tool not in schema.json: ", nm)
  for (nm in setdiff(published, tool_names)) note("schema.json tool not in registry: ", nm)
} else {
  ok("schema.json: ", length(published), " inputSchema(s) match the registry")
}

# The file is a contract artefact, not a runtime source (ADR 0007 section 4),
# so the two definitions have to agree byte for byte.  Compare as JSON: integer
# vs numeric and vector vs list must not blur.
published_schemas <- schema$`$defs`$inputSchemas
schema_drift <- 0L
for (nm in intersect(tool_names, published)) {
  render <- function(x) {
    as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null"))
  }
  if (identical(render(specs[[nm]]$inputSchema), render(published_schemas[[nm]]))) {
    next
  }
  schema_drift <- schema_drift + 1L
  keys <- union(names(specs[[nm]]$inputSchema), names(published_schemas[[nm]]))
  bad <- keys[!vapply(keys, function(k) {
    identical(render(specs[[nm]]$inputSchema[[k]]), render(published_schemas[[nm]][[k]]))
  }, logical(1))]
  note(paste0(
    nm, ": inputSchema in schema.json differs from the runtime registry at ",
    if (length(bad)) paste(bad, collapse = ", ") else "a nested value"
  ))
}
if (!schema_drift) {
  ok("schema.json: every published inputSchema equals the runtime one")
}
missing_handler <- tool_names[!vapply(specs, function(s) is.function(s$handler), logical(1))]
for (nm in missing_handler) note("tool has no handler: ", nm)

# -- handler argument extraction --------------------------------------------
# The handlers read `args` only through the mcp_* accessors, sometimes inside
# an mcp_* helper (mcp_genome, mcp_oligo, mcp_snp).  Collect the literal names
# from the handler body and follow the helpers transitively.

ACCESSORS <- c("mcp_arg", "mcp_int", "mcp_chr", "mcp_named_chr", "mcp_num")

# A helper may pass its key as a formal and hand the *symbol* to an accessor
# (`mcp_primers(args, name = "primers")` -> `mcp_named_chr(args, name)`).  Only
# such a default names an argument; a constant default used for anything else
# (`kind = "primer"`) does not, and counting every character default reported a
# literal as an undeclared argument.
accessor_key_symbols <- function(node) {
  out <- character()
  if (is.call(node)) {
    if (is.symbol(node[[1L]]) && as.character(node[[1L]]) %in% ACCESSORS &&
      length(node) >= 3L && is.symbol(node[[3L]])) {
      out <- c(out, as.character(node[[3L]]))
    }
    for (i in seq_along(node)) out <- c(out, accessor_key_symbols(node[[i]]))
  } else if (is.list(node) || is.pairlist(node)) {
    for (i in seq_along(node)) out <- c(out, accessor_key_symbols(node[[i]]))
  }
  unique(out)
}

helper_key_defaults <- function(definition) {
  keys <- accessor_key_symbols(unit_code(definition))
  formals <- as.list(definition[[2L]])
  defaults <- lapply(seq_along(formals), function(i) {
    # a formal with no default reads as the empty symbol; binding it to a name
    # would make that name missing, so test in place and short-circuit
    if (is.symbol(formals[[i]]) || !is.character(formals[[i]]) ||
      !names(formals)[i] %in% keys) {
      return(character())
    }
    formals[[i]]
  })
  unlist(defaults, use.names = FALSE)
}

# The shared unit registry names a definition however it is bound, quoted names
# included, and `unit_code()` reads a default before the body.  A private
# `<-`/`function` walker here named a unit only by a bare symbol and read only
# `[[3L]]`, so a quoted helper was invisible and a default accessor unread
# (adr 0194, adr 0200).
# A handler is a closure; the registry speaks in definition calls.
handler_definition <- function(handler) {
  if (!is.function(handler)) {
    return(handler)
  }
  as.call(list(as.name("function"), formals(handler), body(handler)))
}

handler_helpers <- function(exprs) {
  out <- list()
  for (e in exprs) out <- collect_units(e, "", out)
  out
}

helpers <- handler_helpers(parse(tools_path))

collect_calls <- function(node, args, funcs, seen, helpers) {
  if (is.call(node)) {
    fn <- node[[1L]]
    if (is.symbol(fn)) {
      nm <- as.character(fn)
      if (nm %in% ACCESSORS && length(node) >= 3L && is.character(node[[3L]])) {
        args <- c(args, node[[3L]])
      } else if (nm %in% names(helpers) && !nm %in% seen) {
        got <- collect_calls(unit_code(helpers[[nm]]), character(), character(), c(seen, nm), helpers)
        args <- c(args, helper_key_defaults(helpers[[nm]]), got$args)
        funcs <- c(funcs, got$funcs)
      } else {
        funcs <- c(funcs, nm)
      }
    }
    for (i in seq_along(node)[-1L]) {
      got <- collect_calls(node[[i]], character(), character(), seen, helpers)
      args <- c(args, got$args)
      funcs <- c(funcs, got$funcs)
    }
  } else if (is.symbol(node)) {
    funcs <- c(funcs, as.character(node))
  } else if (is.pairlist(node) || is.list(node)) {
    for (i in seq_along(node)) {
      got <- collect_calls(node[[i]], character(), character(), seen, helpers)
      args <- c(args, got$args)
      funcs <- c(funcs, got$funcs)
    }
  }
  list(args = unique(args), funcs = unique(funcs))
}

# One probe per reading this gate does: a default argument is code (so its
# accessor is read), a string constant default is not an argument name, and a
# helper bound with a quoted name is still a helper.
local({
  fake <- handler_helpers(parse(text = paste(
    'kinded <- function(args, key = mcp_chr(args, "from_default"), kind = "primer") list()',
    '"quoted_helper" <- function(args, key = mcp_chr(args, "quoted_arg")) list()',
    'named <- function(args, key = "primers") mcp_chr(args, key)',
    "handler <- function(args) list(kinded(args), quoted_helper(args), mcp_arg(args, \"body_arg\"), named(args))",
    sep = "\n"
  )))
  read <- collect_calls(unit_code(fake$handler), character(), character(), character(), fake)$args
  stopifnot(
    all(c("from_default", "quoted_arg", "body_arg", "primers") %in% read),
    !"primer" %in% read
  )
})

# -- 2. declared vs read arguments -----------------------------------------

supported_keywords <- c(
  "type", "description", "title", "properties", "required",
  "additionalProperties", "items", "enum", "minimum", "maximum", "pattern"
)

check_schema <- function(node, where, tool) {
  if (!is.list(node)) {
    note(tool, ": ", where, " is not a schema object")
    return(invisible())
  }
  unknown <- setdiff(names(node), supported_keywords)
  if (length(unknown)) {
    note(tool, ": ", where, " uses keyword(s) the validator ignores: ", paste(unknown, collapse = ", "))
  }
  type <- node$type
  if (is.null(type)) {
    note(tool, ": ", where, " has no type")
  } else if (!type %in% c("string", "number", "integer", "boolean", "array", "object")) {
    note(tool, ": ", where, " has unsupported type ", type)
  }
  props <- node$properties
  req <- unlist(node$required, use.names = FALSE)
  if (length(req) && is.null(props)) {
    note(tool, ": ", where, " declares required without properties")
  } else if (length(req) && !all(req %in% names(props))) {
    for (nm in setdiff(req, names(props))) note(tool, ": ", where, " requires undeclared ", nm)
  }
  if (identical(type, "array") && is.null(node$items)) {
    note(tool, ": ", where, " is an array with no items")
  }
  if (!is.null(node$enum)) {
    vals <- unlist(node$enum, use.names = FALSE)
    if (!length(vals)) note(tool, ": ", where, " has an empty enum")
    if (identical(type, "string") && !is.character(vals)) {
      note(tool, ": ", where, " enum members do not match type string")
    }
    if (type %in% c("number", "integer") && !is.numeric(vals)) {
      note(tool, ": ", where, " enum members do not match type ", type)
    }
  }
  if (!is.null(node$minimum) && !is.numeric(node$minimum)) {
    note(tool, ": ", where, " minimum is not numeric")
  }
  if (!is.null(node$maximum) && !is.numeric(node$maximum)) {
    note(tool, ": ", where, " maximum is not numeric")
  }
  if (!is.null(node$minimum) && !is.null(node$maximum) && node$minimum > node$maximum) {
    note(tool, ": ", where, " minimum exceeds maximum")
  }
  if (!is.null(node$pattern)) {
    bad <- tryCatch(
      {
        grepl(node$pattern, "")
        FALSE
      },
      error = function(e) TRUE
    )
    if (bad) note(tool, ": ", where, " has an invalid pattern")
  }
  if (length(props)) {
    for (nm in names(props)) check_schema(props[[nm]], paste0(where, ".", nm), tool)
  }
  if (!is.null(node$items)) check_schema(node$items, paste0(where, "[]"), tool)
  invisible()
}

for (nm in tool_names) {
  spec <- specs[[nm]]
  schema_in <- spec$inputSchema
  declared <- names(schema_in$properties)
  required <- unlist(schema_in$required, use.names = FALSE)
  got <- collect_calls(unit_code(handler_definition(spec$handler)), character(), character(), character(), helpers)
  read <- got$args
  for (a in setdiff(required, read)) {
    note(nm, ": required argument never read by the handler: ", a)
  }
  for (a in setdiff(read, declared)) {
    note(nm, ": handler reads undeclared argument: ", a)
  }
  for (a in setdiff(declared, read)) {
    note(nm, ": schema declares an argument the handler never reads: ", a)
  }
  if (!identical(schema_in$additionalProperties, FALSE)) {
    note(nm, ": inputSchema is not closed (additionalProperties must be FALSE)")
  }
  check_schema(schema_in, "inputSchema", nm)
  if (length(read)) ok(nm, ": ", length(read), " typed argument(s)")
}

# -- 4. annotations ---------------------------------------------------------

read_only <- mcp_env$MCP_ANNOTATIONS
mutating <- mcp_env$MCP_MUTATING_TOOLS
for (nm in tool_names) {
  want <- if (nm %in% mutating) mcp_env$MCP_MUTATING_ANNOTATIONS else read_only
  got <- specs[[nm]]$annotations
  if (!identical(got, want)) {
    note(nm, ": annotations disagree with MCP_MUTATING_TOOLS")
  }
}
ok(
  "annotations: ", length(tool_names) - length(mutating), " read-only, ",
  length(mutating), " mutating"
)

# -- 5. every handler call is a documented export --------------------------

api <- utils::read.csv(api_path, stringsAsFactors = FALSE, check.names = FALSE)
ns <- asNamespace("tidymarkers")
exports <- getNamespaceExports(ns)
documented <- api[["function"]]
internals <- setdiff(ls(ns, all.names = TRUE), exports)

for (nm in tool_names) {
  funcs <- collect_calls(unit_code(handler_definition(specs[[nm]]$handler)), character(), character(), character(), helpers)$funcs
  funcs <- intersect(funcs, c(documented, internals))
  if (!length(funcs)) {
    note(nm, ": handler calls no documented package function")
    next
  }
  for (f in funcs) {
    row <- api[api[["function"]] == f, , drop = FALSE]
    if (!nrow(row)) {
      note(nm, ": handler calls `", f, "` with no row in user-api-surface.csv")
    } else if (!row$kind[[1L]] %in% c("export", "s3method")) {
      note(nm, ": handler calls `", f, "` which is not an export")
    } else if (!f %in% exports && !row$kind[[1L]] == "s3method") {
      note(nm, ": handler calls `", f, "` which is absent from NAMESPACE")
    }
  }
}
ok("handlers: every called package function is a documented export")

# -- 6. scenario coverage ---------------------------------------------------

parity <- utils::read.csv(parity_path, stringsAsFactors = FALSE)
scenarios <- paste0("J", 1:7)
if (!setequal(parity$scenario, scenarios)) {
  for (s in setdiff(scenarios, parity$scenario)) note("no MCP parity row for scenario ", s)
  for (s in setdiff(parity$scenario, scenarios)) note("unknown scenario in mcp-parity.csv: ", s)
}
for (i in seq_len(nrow(parity))) {
  s <- parity$scenario[[i]]
  human <- isTRUE(as.logical(parity$human_only[[i]]))
  reason <- parity$reason[[i]]
  tools <- if (is.na(parity$tools[[i]]) || !nzchar(parity$tools[[i]])) {
    character()
  } else {
    strsplit(parity$tools[[i]], ";", fixed = TRUE)[[1L]]
  }
  if (human) {
    if (is.na(reason) || !nzchar(reason)) note(s, ": human_only without a reason")
    if (length(tools)) note(s, ": human_only but lists tools")
  } else {
    if (!length(tools)) note(s, ": no tool path and not human_only")
    for (t in setdiff(tools, tool_names)) note(s, ": unknown tool ", t)
    if (!is.na(reason) && nzchar(reason)) note(s, ": has a tool path but a human_only reason")
  }
}
ok(
  "scenarios: ", sum(!as.logical(parity$human_only)), " with a tool path, ",
  sum(as.logical(parity$human_only)), " human_only"
)

# -- summary ----------------------------------------------------------------

if (length(failures)) {
  message("\nFAIL mcp-parity: ", length(failures), " problem(s)")
  for (f in failures) message("  - ", f)
  quit(status = 1L)
}
ok("mcp-parity")
