# =============================================================================
#  marker_scheme_registry.R  --  discovery layer for per-scheme modules
# =============================================================================
#  A marker chemistry lives in one file (R/marker_<scheme>.R): its designer, its
#  class, and a `scheme_def_<scheme>()` spec (the scheme row, its selection
#  stage's gates / tiers / relaxation, and the labels for those gates).  This
#  file *discovers* those specs, so adding a chemistry is adding one file - the
#  scheme registry, the criterion registry and the decision tree all pick it up
#  automatically, with no central edit and no drift.  The existing built-in
#  schemes keep their constants; the discovered ones are appended.
# =============================================================================

#' Signature of the scheme registry's mutable part
#'
#' The discovered schemes are memoised, but the answer includes the technologies
#' composed at run time (`.marker_tech_store`).  `marker_technology()` clears the
#' memo when it composes one; a *removal* (tests call `rm()` on the store) cannot,
#' so the memo keys carry this token and a stale snapshot can never outlive the
#' registry it was built from.
#' @return a single string; `""` when no technology is composed.
#' @keywords internal
#' @noRd
scheme_registry_token <- function() {
  paste(sort(ls(.marker_tech_store, all.names = TRUE)), collapse = ",")
}

#' Every discovered per-scheme spec (one per `scheme_def_*()` function)
#'
#' Memoised: the answer is fixed once the package is loaded, and the design path
#' asks for it per candidate (a 6-target KASP design called it ~500 times).
#' The key carries `scheme_registry_token()`, so composing or removing a scheme
#' changes the key rather than only clearing the cache.
#' @return a named list of scheme specs (name = scheme id).
#' @keywords internal
#' @noRd
extra_scheme_defs <- function() {
  session_memo(paste0("scheme_defs|", scheme_registry_token()), {
    ns <- asNamespace("tidymarkers")
    nms <- sort(grep("^scheme_def_", ls(ns, all.names = TRUE), value = TRUE))
    file_defs <- stats::setNames(lapply(nms, function(nm) get(nm, envir = ns)()), sub("^scheme_def_", "", nms))
    # technologies composed at runtime (marker_technology()) are schemes too
    dyn <- as.list(.marker_tech_store)
    c(file_defs, dyn)
  })
}

#' A gate-label lookup merged over the built-in vectors and every scheme spec
#' @param field one of `short`, `limit`, `floor`, `hard`, `label`.
#' @param ids gate ids.
#' @return a character vector, one per id.
#' @keywords internal
#' @noRd
scheme_label <- function(field, ids) {
  base <- switch(field,
    short = KASP_GATE_SHORT,
    limit = KASP_GATE_LIMIT,
    floor = KASP_GATE_FLOOR_LABEL,
    hard = KASP_GATE_HARD_LABEL,
    label = KASP_GATE_LABEL
  )
  key <- switch(field,
    short = "gate_short",
    limit = "gate_limit",
    floor = "gate_floor_label",
    hard = "gate_hard_label",
    label = "gate_label"
  )
  out <- unname(base[ids])
  for (d in extra_scheme_defs()) {
    m <- d[[key]]
    if (is.null(m)) next
    miss <- is.na(out) & ids %in% names(m)
    out[miss] <- unname(m[ids[miss]])
  }
  out
}

#' Discovered schemes as `marker_schemes()` rows
#'
#' Memoised alongside `extra_scheme_defs()`: one `tibble` per scheme is not free
#' and `marker_schemes()` is called from the design path.
#' @keywords internal
#' @noRd
extra_scheme_rows <- function() {
  session_memo(paste0("scheme_rows|", scheme_registry_token()), {
    defs <- extra_scheme_defs()
    if (!length(defs)) {
      NULL
    } else {
      purrr::map(defs, function(d) {
        tibble::tibble(
          scheme = d$scheme, family = d$family, label = d$label,
          discrimination = d$discrimination, readout = d$readout, zygosity = d$zygosity,
          amplicon = d$amplicon, loci = as.integer(d$loci %||% 1L), verdict = d$verdict
        )
      }) |>
        purrr::list_rbind()
    }
  })
}

#' Discovered schemes' selection stages as `marker_criteria()` rows
#' @keywords internal
#' @noRd
extra_stage_rows <- function() {
  defs <- extra_scheme_defs()
  # a composed technology may carry no own gate/tier (it just re-parameterises a
  # base) - it adds no stage rows; the base's stages already cover it
  defs <- defs[vapply(defs, function(d) length(d$gates) || length(d$tiers), logical(1))]
  if (!length(defs)) {
    return(NULL)
  }
  purrr::map(defs, function(d) {
    gates <- d$gates
    tiers <- d$tiers
    # a discovered scheme's stage rows carry the same defaults as the built-in
    # ones (see criterion_spec()): its gates/tiers are package assumptions, never
    # sourced, so they sit on the weakest rung of the evidence ladder
    dplyr::bind_rows(
      tibble::tibble(
        stage = d$scheme, role = "gate", id = paste0(d$scheme, ":gate:", gates),
        scope = d$scheme,
        label = unname(d$gate_short[gates]), level = "alignment",
        hard = !(gates %in% d$relax), limit = unname(d$gate_limit[gates]),
        order = seq_along(gates), schemes = rep(list(d$scheme), length(gates))
      ),
      tibble::tibble(
        stage = d$scheme, role = "tier", id = paste0(d$scheme, ":tier:", names(tiers)),
        scope = d$scheme,
        label = unname(tiers), level = "alignment", hard = FALSE,
        limit = "maximise (per-tier bottleneck min)", order = seq_along(tiers),
        schemes = rep(list(d$scheme), length(tiers))
      )
    )
  }) |>
    purrr::list_rbind()
}

#' Discovered schemes as `marker_decision_stages()` entries (one for `scheme`)
#' @keywords internal
#' @noRd
extra_decision_stages <- function(scheme = NULL) {
  defs <- extra_scheme_defs()
  defs <- defs[vapply(defs, function(d) length(d$gates) || length(d$tiers), logical(1))]
  if (!is.null(scheme)) {
    defs <- defs[names(defs) == scheme]
  }
  purrr::map(defs, function(d) {
    list(id = d$scheme, label = d$stage_label, gates = d$gates, relax = d$relax, tiers = d$tiers)
  })
}

#' The designer for a discovered scheme (a `design_<scheme>_marker()` function)
#' @keywords internal
#' @noRd
extra_scheme_designer <- function(scheme) {
  ns <- asNamespace("tidymarkers")
  # the deprecated `design_<scheme>_marker()` is a shim over this engine; the
  # internal dispatch must reach the engine, so a plan solve never warns
  nm <- paste0("design_", scheme, "_marker_engine")
  if (!exists(nm, envir = ns, inherits = FALSE)) {
    nm <- paste0("design_", scheme, "_marker")
  }
  if (exists(nm, envir = ns, inherits = FALSE)) {
    return(get(nm, envir = ns))
  }
  # a composed technology has no designer of its own: dispatch to its base's
  # designer, passing the technology's parameters (and, for the KASP core, its
  # scheme id, so the assay is assembled as this technology)
  d <- marker_technology_def(scheme)
  if (is.null(d)) {
    return(NULL)
  }
  params <- d$params %||% list()
  if (d$base %in% c("kasp", "snp", "indel", "multi")) {
    function(genome, snp, variants = NULL, BPPARAM = NULL, ..., engines = NULL) {
      rlang::exec(assemble_kasp_assay, genome, snp,
        variants = variants, scheme = scheme, BPPARAM = BPPARAM, engines = engines,
        !!!params, ...
      )
    }
  } else {
    # the base's designer may be a built-in engine (`design_caps_marker_engine()`), which takes
    # no `engines` at all: forwarding it blind is an "unused argument" error, so
    # pass it only when the resolved designer declares it
    inner <- extra_scheme_designer(d$base)
    if (is.null(inner)) {
      return(NULL)
    }
    takes_engines <- "engines" %in% names(formals(inner))
    function(genome, snp, ..., engines = NULL) {
      if (takes_engines) {
        rlang::exec(inner, genome, snp, engines = engines, !!!params, ...)
      } else {
        rlang::exec(inner, genome, snp, !!!params, ...)
      }
    }
  }
}

#' The designer for a scheme, built-in or discovered
#'
#' One place resolves a scheme id to the function that designs it.  Both the
#' design seam (`marker_design_at()`) and the artefact manifest need that
#' answer, and they used to carry the built-in `switch` twice; a scheme added
#' to one could silently miss the other.  Returning the function itself (not a
#' call) also lets a caller read its formals, which is how both decide what an
#' argument means to a scheme.
#' @param scheme a scheme id (see [marker_schemes()]).
#' @return a function `(genome, snp, ...)`, or `NULL` for `primer`, which has no
#'   locus-level designer (C13).  `duplex` has one, but it takes two loci, so
#'   `per_locus_schemes()` keeps it out of the single-locus ladder.
#' @keywords internal
#' @noRd
scheme_designer <- function(scheme) {
  switch(scheme,
    kasp = assemble_kasp_assay,
    caps = design_caps_marker_engine,
    arms = design_arms_marker_engine,
    hrm = design_hrm_marker_engine,
    duplex = design_duplex_marker_engine,
    taqman = design_taqman_marker_engine,
    dpcr = design_dpcr_marker_engine,
    rpa = design_rpa_marker_engine,
    extra_scheme_designer(scheme)
  )
}

#' The behaviour view of one scheme: design / evaluate / tracks / decision /
#' readout
#'
#' The registry ([marker_schemes()]) describes schemes as data; the pipeline
#' runs them as behaviour.  This adapter pairs the two, so a test or an agent
#' can drive any scheme through the same five steps without knowing which file
#' its designer lives in:
#'
#'     scheme <- marker_scheme_adapter("kasp")
#'     m <- scheme$design(genome, snp)
#'     scheme$evaluate(m); scheme$tracks(m)
#'     scheme$decision(m); scheme$readout(m)
#'     scheme$schema()
#'
#'     m <- scheme$design(genome, loci, readout = "co-dominant") # duplex
#'
#'
#' It is a list of closures with class `marker_scheme_adapter`, an S3 behaviour
#' object rather than a data frame (ZA5).  Each step delegates to the
#' implementation the pipeline already uses, so the adapter cannot drift from
#' the design path: `design` is `marker_design_at()`, `evaluate` is
#' `marker_evaluate()` (`marker_design_checks()`, plus the duplex compatibility
#' stage), `tracks` is the `marker_map_spec()` generic (the
#' track spec, ZA6 step 6), `decision` is [marker_decision_graph()], `schema` is
#' `marker_decision_schema()` (the graph's node/edge data, ZA6 step 5) and
#' `readout` is [marker_readout()].  The adapter adds no data model of its own:
#' `schema()` and `tracks()` return exactly what the pipeline returns.
#' @param scheme a scheme id (see [marker_schemes()]).
#' @return a `marker_scheme_adapter`; an unknown id is an error, and a scheme
#'   without a designer (e.g. `primer`) gets a `design()` that returns `NULL`.
#' @keywords internal
#' @noRd
marker_scheme_adapter <- function(scheme) {
  scheme <- resolve_scheme(as.character(scheme)[1L])$scheme
  marker_scheme(scheme) # an unknown id aborts here
  structure(
    list(
      scheme = scheme,
      design = function(genome, snp, ..., context = NULL) {
        marker_design_at(genome, snp, scheme, ..., context = context)
      },
      evaluate = function(marker, limits = KASP_LIMITS) {
        marker_evaluate(marker, limits = limits, scheme = scheme)
      },
      tracks = function(marker) marker_map_spec(marker, scheme = scheme),
      decision = function(marker = NULL) marker_decision_graph(marker, scheme = scheme),
      schema = function() marker_decision_schema(scheme),
      readout = function(marker) {
        # the marker class names a coarse scheme (`marker_assay` for every KASP),
        # so the adapter's own id is the truthful answer here
        out <- marker_readout(marker)
        out$scheme <- scheme
        out
      }
    ),
    class = "marker_scheme_adapter"
  )
}

#' The schemes that run a built-in stage
#'
#' `marker_builtin_stages()` names, per stage, the *families* that run it; a
#' criterion row names *schemes*.  Resolving the second from the first keeps a
#' composed technology (which only re-parameterises a base, so it has no gate or
#' tier of its own) beside its base: its family runs the stage, and the stage's
#' gate/tier rows must reach it too.
#' @param families the stage's `schemes` member (a character vector of families).
#' @return the scheme ids whose `family` is in `families`.
#' @keywords internal
#' @noRd
stage_schemes <- function(families) {
  s <- marker_schemes()
  s$scheme[s$family %in% families]
}
