# =============================================================================
#  marker_chain.R  --  the chain of inputs a design carries
# =============================================================================
#  A plan records what entered every layer, the designed object carries that
#  snapshot plus the design-time inputs, and a terminal that renders or exports
#  names what it carries.  A terminal that cannot represent an entry refuses to
#  render instead of dropping it (wave 2026-12-12 #2 B; ADR 0225, ADR 0229).
#
#  The exception roster is `TERMINAL_IGNORES`; `dev/terminals.yml` mirrors it and
#  `dev/check-terminals.R` fails when the two disagree in either direction, so a
#  registered exception cannot go stale.
# =============================================================================

# One key per plan layer that carries an input into the design.
CHAIN_ENTRIES <- c(
  "region", "targets", "linked", "variants", "haplotypes", "depth",
  "avoid", "traps", "tech", "priors", "policies", "screens"
)

# One key per design-time input the builder reads.
DESIGN_CHAIN_ENTRIES <- c(
  "flank", "strands", "as_seed_screen", "com_tm_range", "options", "limits",
  # a per-locus budget that cut the search is a design-time input of the
  # answer, the same visible flag a BLAST hit cap sets (ADR 0236 section 7)
  "bounded"
)

# Every chain key a terminal can be handed.
CHAIN_ALL <- c(CHAIN_ENTRIES, DESIGN_CHAIN_ENTRIES)

# The entries a wired terminal genuinely represents.  A terminal absent from this
# map represents every entry; one that does not draw or write an entry names the
# subset it does represent here and registers the complement in
# `TERMINAL_IGNORES` / `dev/terminals.yml`.
TERMINAL_REPRESENTS <- list(
  # the matrix plot names the inputs in its caption except the two that only
  # reorder or grade, which have no tile
  "plot.marker_system" = setdiff(CHAIN_ALL, c("priors", "policies")),
  # the marker map draws the template, primers and checks; no chain entry has a
  # panel in that figure
  "plot.marker" = "screens",
  # the marker printout is the assay summary; it names no input line either
  "print.marker" = character(),
  # these carry the whole chain in what they return or write: the solved object,
  # the artefact, the caption, the explain attribute and the graph attribute
  "marker_export" = CHAIN_ALL,
  "marker_plot" = CHAIN_ALL,
  "marker_explain" = CHAIN_ALL,
  "system_graph" = CHAIN_ALL,
  "marker_crate" = CHAIN_ALL
)

# Terminals that genuinely do not draw or write an entry, with the reason in
# dev/terminals.yml.  A terminal not listed here represents every entry.
TERMINAL_IGNORES <- list(
  "plot.marker_system" = c("priors", "policies"),
  "plot.marker" = setdiff(CHAIN_ALL, "screens"),
  "print.marker" = CHAIN_ALL
)

#' The chain entries a terminal represents
#' @keywords internal
#' @noRd
terminal_represents <- function(terminal) {
  represented <- TERMINAL_REPRESENTS[[terminal]]
  if (is.null(represented)) CHAIN_ALL else as.character(represented)
}

#' The chain entries a terminal may not represent
#' @keywords internal
#' @noRd
terminal_ignored <- function(terminal) {
  ignored <- TERMINAL_IGNORES[[terminal]]
  if (is.null(ignored)) character() else as.character(ignored)
}

#' The chain the plan has recorded from its layers
#'
#' Derived from the plan's own fields, so a reader can print the whole chain
#' from the plan alone: every entry names the input that entered that layer.
#' @param plan a `marker_plan`.
#' @return a named list, one record per input present.
#' @keywords internal
#' @noRd
plan_chain <- function(plan) {
  out <- list()
  region <- plan$region
  if (!is.null(region) && nrow(region)) {
    out$region <- list(
      n = nrow(region),
      chrom = as.character(region$chrom),
      start = region$start,
      end = region$end
    )
  }
  targets <- plan$targets
  if (is.data.frame(targets) && nrow(targets)) {
    labels <- if ("label" %in% names(targets)) {
      as.character(utils::head(targets$label, 5L))
    } else {
      character(0)
    }
    out$targets <- list(n = nrow(targets), labels = labels)
  }
  candidates <- plan$crate$variants
  linked <- isTRUE(plan$allow_linked_targets) ||
    !is.null(plan$ld_min) || !is.null(plan$maf_min) ||
    (is.data.frame(candidates) && nrow(candidates))
  if (linked) {
    out$linked <- list(
      allow = isTRUE(plan$allow_linked_targets),
      candidates = if (is.data.frame(candidates)) nrow(candidates) else 0L,
      ld_min = plan$ld_min,
      maf_min = plan$maf_min
    )
  }
  if (!is.null(plan$variants)) {
    out$variants <- list(n = if (is.data.frame(plan$variants)) nrow(plan$variants) else length(plan$variants))
  }
  if (!is.null(plan$haplotypes)) {
    hap <- plan$haplotypes
    out$haplotypes <- list(
      n = if (is.data.frame(hap)) nrow(hap) else length(hap),
      haplotypes = if (is.data.frame(hap) && "haplotype" %in% names(hap)) {
        length(unique(as.character(hap$haplotype)))
      } else {
        NA_integer_
      }
    )
  }
  if (!is.null(plan$depth)) {
    depth <- plan$depth
    out$depth <- list(
      n = if (is.data.frame(depth)) nrow(depth) else length(depth),
      min_depth = attr(depth, "min_depth"),
      min_weight = attr(depth, "min_weight")
    )
  }
  if (!is.null(plan$avoid)) {
    out$avoid <- list(
      n = if (is.data.frame(plan$avoid)) nrow(plan$avoid) else length(plan$avoid)
    )
  }
  if (!is.null(plan$traps) && length(plan$traps)) {
    out$traps <- list(
      sets = length(plan$traps),
      copies = sum(vapply(plan$traps, function(x) {
        if (is.data.frame(x)) nrow(x) else 0L
      }, integer(1))),
      engine = "homolog_trap_hits",
      method = "vmatchPattern",
      max_mismatch = plan$trap_max_mismatch
    )
  }
  task_set <- !is.null(plan$task) && !identical(plan$task, "any")
  if (!is.null(plan$schemes) || !is.null(plan$costs) || !is.null(plan$exclude) || task_set) {
    out$tech <- list(
      schemes = plan$schemes,
      task = plan$task,
      costs = names(plan$costs),
      exclude = plan$exclude
    )
  }
  if (!is.null(plan$priors)) {
    out$priors <- list(n = if (is.data.frame(plan$priors)) nrow(plan$priors) else length(plan$priors))
  }
  policy <- plan$trap_policy
  policy_set <- !is.null(policy) && !identical(policy, "reject")
  traps_declared <- !is.null(plan$traps) && length(plan$traps) > 0L
  if (policy_set || linked || traps_declared) {
    out$policies <- list(
      trap_policy = policy,
      linked = isTRUE(plan$allow_linked_targets),
      ld_min = plan$ld_min,
      maf_min = plan$maf_min
    )
  }
  out
}

#' The records a plan was seeded with
#'
#' `marker_plan()` itself supplies the region and the target table, so they are
#' the first layer records even though no `+` was written.
#' @param plan a `marker_plan`.
#' @return a named list of layer records.
#' @keywords internal
#' @noRd
plan_seed_layers <- function(plan) {
  out <- list()
  region <- plan$region
  if (!is.null(region) && nrow(region)) {
    out$region <- list(
      layer = "marker_plan", entry = "region",
      received = list(
        n = nrow(region),
        chrom = as.character(region$chrom),
        start = region$start,
        end = region$end
      )
    )
  }
  targets <- plan$targets
  if (is.data.frame(targets) && nrow(targets)) {
    out$targets <- list(
      layer = "marker_plan", entry = "targets",
      received = list(
        n = nrow(targets),
        labels = if ("label" %in% names(targets)) {
          as.character(utils::head(targets$label, 5L))
        } else {
          character(0)
        }
      )
    )
  }
  out
}

#' Append a layer's records to the plan's chain
#' @param plan a `marker_plan`.
#' @param layer the constructor that supplied the records.
#' @param records a named list of `entry` -> `received`.
#' @return the plan with one record per entry appended.
#' @keywords internal
#' @noRd
append_plan_layers <- function(plan, layer, records) {
  if (!length(records)) {
    return(plan)
  }
  entries <- names(records) %||% rep("", length(records))
  added <- lapply(seq_along(records), function(i) {
    list(layer = layer, entry = entries[[i]], received = records[[i]])
  })
  names(added) <- entries
  plan$layers <- c(plan$layers, added)
  plan
}

#' The input names a plan's layer records carry
#' @param plan a `marker_plan` (or a manifest's `plan` block).
#' @return a character vector, one per layer record.
#' @keywords internal
#' @noRd
plan_layer_names <- function(plan) {
  layers <- plan$layers
  if (!is.list(layers) || !length(layers)) {
    return(character(0))
  }
  if (all(vapply(layers, is.list, logical(1)))) {
    entries <- vapply(layers, function(record) {
      as.character(record$entry %||% "")
    }, character(1))
    if (all(nzchar(entries))) {
      return(unname(entries))
    }
  }
  # a plan written before the records carried an entry field
  unname(as.character(unlist(layers, use.names = FALSE)))
}

#' The chain the plan carries, read from its layer records
#' @param plan a `marker_plan`.
#' @return a named list, one `received` record per input.
#' @keywords internal
#' @noRd
plan_chain_of <- function(plan) {
  layers <- plan$layers
  if (
    is.list(layers) && length(layers) &&
      all(vapply(layers, function(record) {
        is.list(record) && !is.null(record$received)
      }, logical(1)))
  ) {
    entries <- vapply(layers, function(record) {
      as.character(record$entry %||% "")
    }, character(1))
    out <- lapply(layers, `[[`, "received")
    names(out) <- entries
    return(out)
  }
  plan_chain(plan)
}

#' The design-time inputs a builder read
#' @param options a `kasp_options()` list.
#' @param screens optional screen bookkeeping: how many candidates were
#'   considered/screened and whether a searched limit was reached.  `NULL` keeps
#'   the chain readable for a caller that has no run to report.
#' @return a named list; one record per design-time input.
#' @keywords internal
#' @noRd
design_chain <- function(options, screens = NULL) {
  limits <- options$limits
  screens <- screens %||% list()
  list(
    flank = list(bp = options$flank),
    strands = list(values = options$strands),
    as_seed_screen = list(
      screened = screens$as_seed_screened %||% NA_integer_
    ),
    com_tm_range = list(window = options$com_tm_range),
    options = list(
      scheme = options$scheme, min_disc = options$min_disc,
      min_gc = options$min_gc, max_gc = options$max_gc,
      saturated = unique(screens$saturated %||% character())
    ),
    limits = list(names = names(limits))
  )
}

#' Refuse a chain entry a terminal cannot represent
#'
#' A terminal calls this before it renders or exports.  An entry it neither
#' represents nor has a registered exception for aborts with the class
#' `marker_unrepresented_input` and names every such entry.
#' @param terminal the terminal's name (the registry key).
#' @param chain the chain the terminal was handed.
#' @return `TRUE`, invisibly, when every entry is accounted for.
#' @keywords internal
#' @noRd
chain_require <- function(terminal, chain) {
  if (is.null(chain) || !length(chain)) {
    return(invisible(TRUE))
  }
  represented <- terminal_represents(terminal)
  registered <- terminal_ignored(terminal)
  missing <- setdiff(names(chain), union(represented, registered))
  if (length(missing)) {
    abort_msg(
      "Terminal {terminal} cannot represent chain entr(ies): {paste(missing, collapse = ', ')}.",
      class = "marker_unrepresented_input"
    )
  }
  invisible(TRUE)
}

#' Validate a terminal exception roster
#'
#' The same judge serves the gate and its self-test: an entry naming an unknown
#' terminal or chain key, a repeated pair, or a pair the terminal actually
#' represents is stale and fails.
#' @param entries a list of `terminal`/`entry`/`reason` records.
#' @return a character vector of problems (empty when the roster is current).
#' @keywords internal
#' @noRd
terminals_judge <- function(entries) {
  scalar <- function(x) if (is.null(x) || !length(x)) "" else as.character(x[[1L]])
  terminals <- union(names(TERMINAL_REPRESENTS), names(TERMINAL_IGNORES))
  known <- CHAIN_ALL
  declared <- unlist(lapply(terminals, function(t) {
    ign <- terminal_ignored(t)
    # paste0() turns a zero-length argument into empty text, so a terminal with
    # no exception would otherwise declare a bogus "<terminal>::" row
    if (!length(ign)) character(0) else paste0(t, "::", ign)
  }), use.names = FALSE)
  problems <- character()
  # the two declarations must partition the chain: an entry both represented and
  # registered, or neither, is a drift the roster cannot describe
  for (t in terminals) {
    rep <- terminal_represents(t)
    ign <- terminal_ignored(t)
    both <- intersect(rep, ign)
    if (length(both)) {
      problems <- c(problems, paste0(t, ": both represented and registered: ", both))
    }
    uncovered <- setdiff(CHAIN_ALL, union(rep, ign))
    if (length(uncovered)) {
      problems <- c(problems, paste0(t, ": chain entry neither represented nor registered: ", uncovered))
    }
  }
  pairs <- character()
  for (i in seq_along(entries)) {
    e <- entries[[i]]
    terminal <- scalar(e$terminal)
    entry <- scalar(e$entry)
    reason <- scalar(e$reason)
    pair <- paste0(terminal, "::", entry)
    pairs <- c(pairs, pair)
    if (!nzchar(terminal)) problems <- c(problems, paste0("row ", i, ": no terminal"))
    if (!nzchar(entry)) problems <- c(problems, paste0("row ", i, ": no entry"))
    if (!nzchar(reason)) problems <- c(problems, paste0("row ", i, ": no reason"))
    if (!terminal %in% terminals) {
      problems <- c(problems, paste0("unknown terminal: ", terminal))
    } else if (nzchar(entry) && !entry %in% terminal_ignored(terminal)) {
      problems <- c(problems, paste0("stale pair: ", pair))
    }
    if (nzchar(entry) && !entry %in% known) {
      problems <- c(problems, paste0("unknown chain entry: ", entry))
    }
  }
  repeated <- unique(pairs[duplicated(pairs)])
  if (length(repeated)) problems <- c(problems, paste0("repeated pair: ", repeated))
  unregistered <- setdiff(declared, pairs)
  if (length(unregistered)) {
    problems <- c(problems, paste0("unregistered exception: ", unregistered))
  }
  problems
}

#' One printable line per chain entry
#' @param chain a chain list.
#' @return a character vector.
#' @keywords internal
#' @noRd
chain_lines <- function(chain) {
  if (is.null(chain) || !length(chain)) {
    return("  (no input recorded)")
  }
  vapply(names(chain), function(key) {
    v <- chain[[key]]
    value <- switch(key,
      region = paste0(v$chrom, ":", v$start, "-", v$end),
      targets = paste0(v$n, " target(s)"),
      linked = paste0(
        "allow=", v$allow, "; candidates=", v$candidates,
        "; ld_min=", if (is.null(v$ld_min)) "none" else v$ld_min
      ),
      variants = paste0(v$n, " row(s)"),
      haplotypes = paste0(v$n, " row(s) / ", v$haplotypes, " haplotype(s)"),
      depth = paste0(
        v$n, " row(s); min_depth=", v$min_depth, "; min_weight=", v$min_weight
      ),
      avoid = paste0(v$n, " row(s)"),
      traps = paste0(
        v$sets, " set(s), ", v$copies, " copy/copies; engine=", v$engine,
        "; max_mismatch=", v$max_mismatch
      ),
      tech = paste0(
        "schemes=", paste(v$schemes %||% "all", collapse = ","),
        "; task=", v$task %||% "any",
        "; exclude=", paste(v$exclude %||% "none", collapse = ",")
      ),
      priors = paste0(v$n, " row(s)"),
      screens = paste0(
        "defer_specificity=", v$defer_specificity,
        "; defer_seed_screen=", v$defer_seed_screen %||% FALSE
      ),
      policies = paste0(
        "trap_policy=", v$trap_policy, "; linked=", v$linked
      ),
      flank = paste0(v$bp, " bp"),
      strands = paste(v$values, collapse = ","),
      as_seed_screen = paste0(
        if (!is.null(v$screened) && !is.na(v$screened)) paste0("screened=", v$screened) else "unscreened"
      ),
      com_tm_range = paste(v$window, collapse = "-"),
      options = paste0(
        "scheme=", v$scheme, "; min_disc=", v$min_disc,
        if (length(v$saturated)) paste0("; saturated=", paste(v$saturated, collapse = " | ")) else ""
      ),
      limits = paste(v$names, collapse = ","),
      paste(unlist(v), collapse = ", ")
    )
    paste0("  ", format(key, width = 22), value)
  }, character(1))
}
