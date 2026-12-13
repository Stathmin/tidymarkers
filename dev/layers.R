# =============================================================================
#  dev/layers.R  --  the layer map, generated from the code (ADR 0236)
# =============================================================================
#  The eleven layers of the design are declared here once (the architecture),
#  and every *field* plus its readers is generated from the tree:
#
#    * the plan's fields come from the `marker_plan()` seed list and from every
#      `plan$<field> <-` a layer closure writes;
#    * the target-table fields (`informativeness`, `freq`) come from their
#      readers in R/;
#    * a reader is a file that names the field outside the writer file, and the
#      file's layer comes from LAYER_FILES below.
#
#  A field with no reader in a decision layer (candidates, gates, adverse,
#  selection, checks) is a dead input, unless the map marks it `report_only`
#  with a reason - the two honest outcomes the ADR allows.
#
#  Run:  Rscript dev/layers.R --write | --check
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
} else {
  getwd()
}
setwd(root)

LAYER_MANIFEST <- file.path("dev", "layers.yml")

# the eleven layers and the files that implement them (the declared part)
LAYER_FILES <- list(
  ingest = c("R/marker_genome.R", "R/marker_evidence.R", "R/marker_reads.R"),
  targets = c("R/marker_plan.R", "R/marker_targets.R", "R/marker_region.R"),
  tech = c("R/marker_plan.R", "R/marker_schemes.R", "R/marker_scheme_registry.R"),
  candidates = c(
    "R/marker_design.R", "R/marker_assemble.R", "R/marker_assemble_kasp.R",
    "R/marker_assemble_fixed.R", "R/marker_kasp.R", "R/marker_caps.R",
    "R/marker_primer_record.R", "R/marker_solve.R", "R/marker_lax.R",
    "R/marker_dpcr.R", "R/marker_taqman.R", "R/marker_snapshot.R",
    "R/marker_crispr.R", "R/marker_asq.R", "R/marker_hrm.R"
  ),
  gates = c("R/marker_gate.R", "R/marker_checks.R", "R/marker_checks_generic.R"),
  screens = c(
    "R/marker_screen.R", "R/marker_screen_system.R", "R/marker_specificity.R",
    "R/marker_specificity_pcr.R", "R/marker_specificity_bowtie.R"
  ),
  adverse = c("R/marker_traps.R", "R/marker_avoid.R", "R/marker_select.R"),
  selection = c("R/marker_select.R", "R/marker_suite.R"),
  checks = c("R/marker_checks.R", "R/marker_evaluation.R", "R/marker_verdict.R"),
  product = c(
    "R/marker_system.R", "R/marker_system_matrix.R", "R/marker_plots.R",
    "R/marker_crate.R", "R/marker_report.R"
  ),
  wire = c("R/marker_mcp.R")
)
# every remaining file is a product/report implementation: the map must cover
# the whole tree, or an unmapped reader would silently count as no reader
LAYER_FILES$product <- sort(unique(c(
  LAYER_FILES$product,
  setdiff(
    file.path("R", list.files("R", pattern = "[.]R$")),
    unlist(LAYER_FILES, use.names = FALSE)
  )
)))

# marker_plan.R holds three layers (targets, tech, and the seed); a field the
# tech layer reads *in that file* is declared here so the file-level reader
# scan does not hide it
TECH_FIELDS <- c(
  "schemes", "costs", "exclude", "task", "preset", "kind", "priors"
)

# crate policy, not a design layer: marker_crate_policy() bounds the crate's
# linkage claims, and marker_chain()/marker_crate_plan() record them.  They are
# inputs to the crate product, so they stay out of the design map's claim (ADR
# 0236 section 6: removed from the architecture claim, API unchanged).
CRATE_FIELDS <- c("allow_linked_targets", "ld_min", "maf_min")

DECISION_LAYERS <- c(
  "targets", "tech", "candidates", "gates", "screens", "adverse", "selection",
  "checks"
)

# the plan's seed fields: the `list(...)` literal in marker_plan()
plan_seed_fields <- function() {
  txt <- readLines(file.path("R", "marker_plan.R"), warn = FALSE)
  start <- grep("^marker_plan <- function", txt)[[1L]]
  stop_at <- start + which(grepl('class = "marker_plan"', txt[start:length(txt)]))[[1L]]
  body <- paste(txt[start:stop_at], collapse = " ")
  body <- sub("^.*?list\\(", "", body)
  body <- sub("\\)\\s*,\\s*class = .*$", "", body)
  hits <- regmatches(body, gregexpr("(^|, )([A-Za-z_.]+) =", body))[[1L]]
  unique(sub("^(, )?", "", sub(" =$", "", hits)))
}

plan_written_fields <- function() {
  txt <- unlist(lapply(list.files("R", pattern = "[.]R$", full.names = TRUE), readLines,
    warn = FALSE
  ))
  hits <- regmatches(txt, gregexpr("plan[$][A-Za-z_.]+ *<-", txt))
  unique(sub(" *<-$", "", sub("^plan[$]", "", unlist(hits))))
}

# a target-table field is named on a data frame, never on the plan
target_fields <- function() {
  candidates <- c("informativeness", "freq")
  txt <- unlist(lapply(list.files("R", pattern = "[.]R$", full.names = TRUE), readLines,
    warn = FALSE
  ))
  candidates[vapply(candidates, function(f) {
    any(grepl(paste0("[$]", f, "\\b"), txt))
  }, logical(1))]
}

field_roster <- function() {
  fields <- unique(c(plan_seed_fields(), plan_written_fields(), target_fields()))
  # `informativeness` is the panel report's PIC axis (marker_informativeness(),
  # marker_pareto()), not a plan field: it is not in the roster, so it cannot
  # claim a design-layer read it does not have.
  sort(setdiff(fields, CRATE_FIELDS))
}

# self-test: the decisions of ADR 0236 section 6 are visible in the map
stopifnot(
  # priors is a tech input: it reorders the ladder (plan_schemes())
  "priors" %in% TECH_FIELDS,
  # the crate policy fields are not part of the design map
  !any(CRATE_FIELDS %in% field_roster())
)

writer_files <- function(field) {
  files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
  keep <- vapply(files, function(f) {
    any(grepl(paste0("plan[$]", field, " *<-"), readLines(f, warn = FALSE)))
  }, logical(1))
  basename(files[keep])
}

reader_files <- function(field, writer = character()) {
  files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
  files <- files[!basename(files) %in% writer]
  keep <- vapply(files, function(f) {
    any(grepl(paste0("[$]", field, "\\b"), readLines(f, warn = FALSE)))
  }, logical(1))
  sort(basename(files[keep]))
}

layer_of <- function(file) {
  hit <- names(LAYER_FILES)[vapply(
    LAYER_FILES, function(fs) file %in% basename(fs), logical(1)
  )]
  if (length(hit)) hit[[1L]] else NA_character_
}

#' Build the map from the tree
#' @keywords internal
#' @noRd
layers_map <- function(report_only = list()) {
  fields <- field_roster()
  rows <- lapply(fields, function(f) {
    readers <- reader_files(f, writer_files(f))
    layers <- unique(stats::na.omit(vapply(readers, layer_of, character(1))))
    if (f %in% TECH_FIELDS) {
      layers <- unique(c(layers, "tech"))
    }
    writer_file <- writer_files(f)
    list(
      field = f,
      writer_layer = if (length(writer_file)) layer_of(writer_file[[1L]]) else NA_character_,
      readers = readers,
      layers = unname(layers),
      report_only = !is.null(report_only[[f]]),
      reason = report_only[[f]] %||% NA_character_
    )
  })
  by_layer <- lapply(names(LAYER_FILES), function(id) {
    list(
      files = LAYER_FILES[[id]],
      reads = sort(vapply(rows[vapply(rows, function(r) {
        id %in% r$layers
      }, logical(1))], `[[`, character(1), "field")),
      writes = sort(vapply(rows[vapply(rows, function(r) {
        identical(r$writer_layer, id)
      }, logical(1))], `[[`, character(1), "field"))
    )
  })
  names(by_layer) <- names(LAYER_FILES)
  list(layers = by_layer, fields = rows)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# report-only fields: the ADR's "stays in the report, removed from the
# architecture claim" branch.  Kept explicit and narrow.
REPORT_ONLY <- list(
  created = "a provenance stamp written by the crate plan, read by the artefact; it records when the run happened, it never selects",
  ld = "the panel layer's linkage result is recorded for the artefact; the design's linkage policy is allow_linked_targets/ld_min/maf_min, not this field",
  panel = "the panel plan is carried into the artefact for provenance; selection never reads it",
  provenance = "the crate collects the chain's provenance for the artefact; it is a record, not an input",
  freq = paste(
    "population frequency stays a report field: the design does not weight a",
    "candidate by how common the allele is (ADR 0236 section 6)"
  )
)

cmd_write <- function(map = layers_map(REPORT_ONLY)) {
  yaml::write_yaml(map, LAYER_MANIFEST)
  message("wrote ", LAYER_MANIFEST, " (", length(map$fields), " fields)")
  invisible(map)
}

#' Problems in a committed map against a generated one
#' @keywords internal
#' @noRd
map_problems <- function(committed, now) {
  problems <- character()
  note <- function(...) problems <<- c(problems, paste0(...))
  if (!identical(names(committed$layers), names(now$layers))) {
    note("a layer has no row in dev/layers.yml")
  }
  if (!identical(yaml::as.yaml(committed), yaml::as.yaml(now))) {
    note("dev/layers.yml is stale; run Rscript dev/layers.R --write")
  }
  for (f in now$fields) {
    if (isTRUE(f$report_only)) next
    read_by <- setdiff(f$layers, f$writer_layer)
    if (!any(read_by %in% DECISION_LAYERS)) {
      note(
        "dead input: ", f$field, " has no decision-layer reader (",
        paste(read_by, collapse = ", "), ")"
      )
    }
  }
  problems
}

# self-test: a stale map and a missing layer row both fail; a report-only field
# does not, and a decision read does not
clean <- list(
  layers = list(a = list()),
  fields = list(list(
    field = "x", writer_layer = "a", layers = "a", readers = character(),
    report_only = TRUE, reason = "report only"
  ))
)
stopifnot(
  length(map_problems(clean, clean)) == 0L,
  length(map_problems(
    list(layers = list(a = list()), fields = list()),
    list(layers = list(a = list(), b = list()), fields = list())
  )) > 0L,
  length(map_problems(
    list(
      layers = list(a = list()),
      fields = list(list(
        field = "y", writer_layer = "a", layers = "a", readers = character(),
        report_only = TRUE, reason = "report only"
      ))
    ),
    clean
  )) > 0L,
  length(map_problems(
    list(layers = list(a = list()), fields = list()),
    list(
      layers = list(a = list()),
      fields = list(list(
        field = "x", writer_layer = "targets", layers = "selection",
        readers = "marker_suite.R", report_only = FALSE, reason = NA_character_
      ))
    )
  )) > 0L
)

cmd_check <- function() {
  if (!file.exists(LAYER_MANIFEST)) {
    stop("missing ", LAYER_MANIFEST, "; run Rscript dev/layers.R --write")
  }
  committed <- yaml::read_yaml(LAYER_MANIFEST)
  now <- layers_map(REPORT_ONLY)
  problems <- map_problems(committed, now)
  if (length(problems)) {
    stop(paste(problems, collapse = "\n"), call. = FALSE)
  }
  ok_line <- paste0(
    length(now$layers), " layers, ", length(now$fields),
    " fields, every field read by a decision layer or declared report-only"
  )
  cat("ok   ", ok_line, "\n", sep = "")
  invisible(TRUE)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--write" %in% args) {
    cmd_write()
  } else if ("--check" %in% args) {
    cmd_check()
  } else {
    message("usage: Rscript dev/layers.R --write | --check")
    quit(status = 2L)
  }
}

if (sys.nframe() == 0L) main()
