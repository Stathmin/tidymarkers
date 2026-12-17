# =============================================================================
#  marker_solve.R  --  the solver: run a plan, cache, report
# =============================================================================
#  `marker_solve()` is the compute verb of the plan grammar (like
#  `ggplot2::ggplot_build()`).  It walks each target's allowed chemistries
#  cheapest-first (the tech layer's cost schema), stops at the first that designs,
#  keeps a memo cache so re-solving is free, and returns a `marker_solved` - a tidy
#  report plus the per-scheme attempt matrix - ready to plot, check for tube
#  compatibility, and export.
# =============================================================================

#' The variants table a target needs (a one-row tibble)
#' @keywords internal
#' @noRd
target_snp <- function(row) {
  out <- tibble::tibble(
    chrom = as.character(row$chrom[[1L]]), pos = as.integer(row$pos[[1L]]),
    ref = as.character(row$ref[[1L]]), alt = as.character(row$alt[[1L]])
  )
  if (!is.null(row$alt2) && !is.na(row$alt2[[1L]])) {
    out$alt2 <- as.character(row$alt2[[1L]])
  }
  if ("strand" %in% names(row)) {
    out$strand <- as.character(row$strand[[1L]])
  }
  # the target kind is what the chemistry must read, not the chemistry itself
  out$kind <- if ("kind" %in% names(row) && !is.na(row$kind[[1L]])) {
    as.character(row$kind[[1L]])
  } else {
    target_kind(out$ref, out$alt)
  }
  out
}

#' A design-cache key for one target
#' @keywords internal
#' @noRd
target_key <- function(tg) {
  alt2 <- if ("alt2" %in% names(tg)) tg$alt2 else rep(NA_character_, nrow(tg))
  alt2[is.na(alt2)] <- ""
  strand <- if ("strand" %in% names(tg)) tg$strand else rep("+", nrow(tg))
  kind <- if ("kind" %in% names(tg)) tg$kind else rep("", nrow(tg))
  paste(tg$chrom, tg$pos, tg$ref, tg$alt, alt2, kind, strand, sep = "|")
}

#' A cache key that also varies with the design knobs
#' @keywords internal
#' @noRd
knobs_key <- function(dots) {
  if (!length(dots)) {
    return("")
  }
  paste(names(dots), vapply(dots, function(x) paste(x, collapse = ","), character(1)), sep = "=", collapse = ";")
}

#' Is a designer's return a usable marker?
#'
#' Class-based (`is_target_designable()`) plus a scheme's own `verdict`: a
#' `marker_lax`/`marker_duplex` object can carry a `"fail"` verdict (its inner assay
#' was doomed), so the class alone is not enough.
#' @keywords internal
#' @noRd
marker_ok <- function(m) {
  if (!is_target_designable(m)) {
    return(FALSE)
  }
  if (!is.null(m$verdict)) {
    return(!identical(m$verdict, "fail"))
  }
  TRUE
}

#' Resolve one target's trap layer without screening it
#'
#' Four honest states, so an empty declared layer cannot pass for a screen that
#' ran: `unchecked` (no layer), `empty` (a layer was declared but holds no
#' copies), `target` (the target's own set) and `plan` (the shared `"*"` set).
#' @keywords internal
#' @noRd
trap_layer_state <- function(sets, target_id = NULL) {
  if (!length(sets)) {
    return(list(traps = NULL, scope = "unchecked", n = 0L))
  }
  own <- !is.null(target_id) && length(target_id) == 1L
  own <- own && !is.na(target_id) && nzchar(target_id)
  if (own && !is.null(sets[[target_id]])) {
    traps <- sets[[target_id]]
    scope <- "target"
  } else if (!is.null(sets[["*"]])) {
    traps <- sets[["*"]]
    scope <- "plan"
  } else {
    return(list(traps = NULL, scope = "unchecked", n = 0L))
  }
  if (is.null(traps) || !nrow(traps)) {
    return(list(traps = traps, scope = "empty", n = 0L))
  }
  list(traps = traps, scope = scope, n = as.integer(nrow(traps)))
}

#' Apply a plan's trap layers to one designed marker
#'
#' The plan-native counterpart of the `traps=` wrapper on
#' A plan's `marker_traps()` layer: every amplification oligo the marker carries is
#' screened with `homolog_trap_hits()` and the policy moves the marker's own
#' `verdict`, which `marker_ok()` and `attempt_cause()` then read.  A plan
#' without traps returns the marker untouched.  A declared but empty set is
#' `trap_scope = "empty"` and moves a non-failing verdict to `"unknown"`: no
#' copy was screened.  A marker with no amplification oligo (a duplex pairing,
#' not a locus design) still records the layer as unrepresented.
#' @keywords internal
#' @noRd
marker_apply_traps <- function(m, plan, target_id = NULL) {
  if (is.null(m) || !is_target_designable(m)) {
    return(m)
  }
  id <- target_id %||% m$target_id %||% m$label
  st <- trap_layer_state(plan$traps, id)
  if (is.null(trap_screen_primers(m))) {
    # no amplification oligo to screen: the declared layer is still an input the
    # design carries, so it is recorded as unrepresented rather than dropped
    if (is.null(plan$traps) || !length(plan$traps)) {
      return(m)
    }
    m$trap_scope <- st$scope
    m$trap_n <- st$n
    if (!is.null(st$traps)) m$traps <- st$traps
    m$trap_note <- paste0(
      gettextf("homolog trap: class %s has no trap screen", class(m)[[1L]]),
      gettextf("; %d copy/copies recorded, not screened", st$n),
      "; trap_scope = ", st$scope
    )
    m$trap_unrepresented <- structure(
      list(
        represented = FALSE, class = class(m)[[1L]],
        scope = st$scope, n = st$n
      ),
      class = "marker_unrepresented_input"
    )
    return(m)
  }
  m$trap_scope <- st$scope
  m$trap_n <- st$n
  if (identical(st$scope, "empty")) {
    if (!identical(m$verdict, "fail")) {
      m$verdict <- "unknown"
    }
    m$trap_note <- paste0(
      gettext("homolog trap: declared set is empty (0 copies); not screened"),
      "; trap_scope = empty"
    )
    return(m)
  }
  if (is.null(st$traps)) {
    return(m)
  }
  # the plot draws the same set the verdict screened; it is a FIELD, like
  # `$haplotypes`, so a saved design describes itself without attributes that a
  # `dplyr` verb or `saveRDS` round trip can drop
  m$traps <- st$traps
  # how the layers were produced is a field too, not an attribute of the table:
  # `dplyr::filter()` on a trap table drops its attributes, and a provenance that
  # disappears when somebody subsets a table is not provenance (the stamp API has
  # `marker_with_stamp()` for exactly that, a side field needs no restoring)
  m$layer_provenance <- tibble::tibble(
    layer = c("traps", "avoid"),
    source = c(
      attr(st$traps, "method") %||% NA_character_,
      if (is.null(plan$avoid)) NA_character_ else "marker_context(avoid = )"
    ),
    target = c(
      paste0(
        attr(st$traps, "target")$chrom %||% "", ":",
        attr(st$traps, "target")$start %||% NA_integer_, "-",
        attr(st$traps, "target")$end %||% NA_integer_
      ),
      if (is.null(plan$avoid)) NA_character_ else paste0(unique(plan$avoid$chrom), collapse = ",")
    ),
    n = c(nrow(st$traps), if (is.null(plan$avoid)) 0L else nrow(plan$avoid)),
    policy = c(plan$trap_policy %||% NA_character_, NA_character_),
    max_mismatch = c(plan$trap_max_mismatch %||% NA_integer_, NA_integer_)
  )
  all_hits <- homolog_trap_hits(m, st$traps, plan$trap_max_mismatch %||% 1L)
  # T17b: a gapped footprint does not bind; it is recorded as a cause, not a hit
  indels <- all_hits[all_hits$bind %in% FALSE, , drop = FALSE]
  if (nrow(indels)) {
    m$trap_indel_hits <- indels
  }
  hits <- all_hits[all_hits$bind %in% TRUE, , drop = FALSE]
  if (!nrow(hits)) {
    return(m)
  }
  policy <- plan$trap_policy %||% "reject"
  m$trap_hits <- hits
  m$trap_note <- paste0(homolog_trap_note(hits), "; trap_scope = ", st$scope)
  m$trap_policy <- policy
  # KASP keeps its frozen marker shape; every other screened chemistry records
  # the shared trap adverse classes on the marker.
  if (inherits(m, "marker_caps") || !identical(marker_scheme_of(m), "kasp")) {
    mb <- tryCatch(adverse_trap_bands(m, plan$genome), error = function(e) NULL)
    if (!is.null(mb)) {
      m$trap_bands <- mb
      if (!is.null(m$evaluation)) {
        m$evaluation <- tryCatch(marker_design_checks(m), error = function(e) m$evaluation)
        m$mismatch_evidence <- mismatch_evidence_from_eval(m$evaluation)
      }
    }
  }
  if (identical(policy, "reject")) {
    m$verdict <- "fail"
  } else if (identical(policy, "penalise") && !identical(m$verdict, "fail")) {
    m$verdict <- "warn"
  }
  m
}

#' Why a scheme attempt did not design its target
#'
#' `solve_one()` keeps only the message, not the condition: the attempt table is
#' written to disk, and a condition object carries an environment that must not
#' travel with the report.
#' @keywords internal
#' @noRd
attempt_cause <- function(m, ok, fallback = NULL) {
  if (ok) {
    return(NA_character_)
  }
  if (is.null(m)) {
    # a designer that returns NULL instead of a doomed object says why on its
    # message stream; that reason is the one the ledger must carry, because the
    # generic wrapper cannot tell a gate refusal from a missing prerequisite
    if (!is.null(fallback) && nzchar(fallback)) {
      return(fallback)
    }
    return(gettext("the designer returned no marker object and gave no reason"))
  }
  if (inherits(m, "marker_doomed")) {
    return(paste(m$stage, m$reason, sep = ": "))
  }
  if (!is.null(m$layer_note)) {
    return(m$layer_note)
  }
  if (!is.null(m$trap_note)) {
    return(m$trap_note)
  }
  if (!is.null(m$verdict) && identical(m$verdict, "fail")) {
    return(gettext("the designed marker carries a fail verdict"))
  }
  gettext("no designable marker was returned")
}

#' The cost of a (possibly unchosen) scheme
#' @keywords internal
#' @noRd
scheme_cost <- function(scheme, costs) {
  if (length(scheme) != 1L || is.na(scheme)) {
    return(NA_real_)
  }
  v <- unname(costs[scheme])
  if (is.na(v)) Inf else v
}

#' The plan's avoid set as one target can read it
#'
#' A system hands one union avoid table to every candidate on every chromosome.
#' The objective applies a variant as an offset on the target's own template,
#' so rows on another chromosome are not readable there; the target's own
#' allele is not an off-target of itself.  The removed rows are still the
#' plan's input (the chain records the full table); this only shapes what one
#' designer call can use.
#' @keywords internal
#' @noRd
plan_target_avoid <- function(plan, row) {
  av <- plan$avoid_union %||% plan$avoid
  if (is.null(av) || !nrow(av)) {
    return(plan)
  }
  av <- tibble::as_tibble(av)
  if ("chrom" %in% names(av)) {
    av <- av[as.character(av$chrom) == as.character(row$chrom[[1L]]), , drop = FALSE]
  }
  if (nrow(av)) {
    self <- as.integer(av$pos) == as.integer(row$pos[[1L]]) &
      toupper(as.character(av$alt)) == toupper(as.character(row$alt[[1L]]))
    av <- av[!self, , drop = FALSE]
  }
  plan$avoid <- av
  plan
}

#' Solve one target cheapest-first, recording every attempt
#' @keywords internal
#' @noRd
solve_one <- function(plan, row, schemes, dots, cache, all = FALSE) {
  snp <- target_snp(row)
  # a plan may carry a haplotype table as a CSV path; resolve it once here so
  # the designer, the layer screen and the attached population track all read
  # the same table
  hap_path <- all(c(
    is.character(plan$haplotypes), length(plan$haplotypes) == 1L,
    !is.na(plan$haplotypes)
  ))
  if (hap_path) {
    plan$haplotypes <- panel_haplotypes(plan$haplotypes)
  }
  # a plan-level kind (a deprecated id named one) wins over the target's own
  if (!is.null(plan$kind)) snp$kind <- plan$kind
  # the chain records the full avoid input; the designer sees only the rows
  # this target's own chromosome and allele can read (ADR 0230)
  plan_full <- plan
  plan <- plan_target_avoid(plan, row)
  kk <- paste(target_key(row), sep = "")
  costs <- plan$costs %||% KASP_TECH_COSTS
  attempts <- list()
  chosen <- NA_character_
  marker <- NULL
  tid <- if ("target_id" %in% names(row)) row$target_id[[1L]] else NULL
  if (is.null(tid) || is.na(tid) || !nzchar(tid)) tid <- row$label[[1L]]
  state <- trap_layer_state(plan$traps, tid)
  scope <- state$scope
  trap_n <- state$n
  trap_hits_n <- 0L
  # plan-level gates are asked cheapest first, before any designer runs; a
  # failure or an unknown answer ends this target's walk (unknown is not pass)
  if (length(plan$gates)) {
    gated <- marker_gates_run(plan$gates, row)
    if (gated$status != "pass") {
      attempts[[1L]] <- tibble::tibble(
        scheme = NA_character_, cost = Inf, ok = FALSE,
        cause = gettextf(
          "gate `%s` answered `%s`",
          gated$gates$name[[nrow(gated$gates)]], gated$status
        ),
        unsupported = NA_character_
      )
      at <- purrr::list_rbind(attempts)
      return(list(
        scheme = chosen, cost = Inf, ok = FALSE, marker = NULL,
        trap_scope = scope, trap_n = as.integer(trap_n),
        trap_hits_n = 0L, tried = NA_character_, attempts = at
      ))
    }
  }
  for (sc in schemes) {
    sc <- resolve_scheme(sc)$scheme
    # `lax` is a preset of `kasp`, so the knob split and the dispatch must both
    # use the relaxed engine, not the plain assembly
    designer <- if (identical(plan$preset, "lax") && identical(sc, "kasp")) {
      design_lax_marker_engine
    } else {
      scheme_designer(sc)
    }
    knobs <- design_knobs_for(sc, dots, designer = designer)
    ck <- paste(kk, sc, knobs_key(dots), sep = "||")
    # ZY2: a design that errored is cached as NULL, so its message is kept beside
    # it - otherwise a re-solve of the same target loses the one thing that says
    # which threshold rejected the scheme
    killed <- paste0(ck, "||cause")
    known <- exists(ck, envir = cache, inherits = FALSE)
    # a measurement only: the attribute counts designs the cache answered, so
    # a profile can report cache_hits without touching the design path
    if (known) attr(cache, "hits") <- (attr(cache, "hits") %||% 0L) + 1L
    cause <- if (exists(killed, envir = cache, inherits = FALSE)) {
      get(killed, envir = cache, inherits = FALSE)
    } else {
      NULL
    }
    m <- if (known) get(ck, envir = cache, inherits = FALSE) else NULL
    # a cached error carries its message; a cached NULL may have none, so this
    # starts empty and is filled only by the call below
    designer_msgs <- character()
    if (!known) {
      args <- c(list(plan$genome, snp, sc), knobs$used)
      # The system batches the final genome screen across its markers: a design
      # inside a system never scans the genome itself, whatever its chemistry.
      # This is a property of the layer (`plan$defer_specificity`), not of the
      # scheme name.  Keying it to "kasp" left CAPS confirming every candidate
      # pair with its own whole-genome in-silico PCR - 45% of a wheat run in
      # `Rsamtools::scanFa` - while the screen then scanned the same genome
      # again.  A designer that cannot defer declares no `defer_specificity`
      # formal and keeps its own pass, visibly.
      defer <- isTRUE(plan$defer_specificity) &&
        !"defer_specificity" %in% names(knobs$used) &&
        !is.null(designer) && "defer_specificity" %in% names(formals(designer))
      if (defer) {
        args$defer_specificity <- TRUE
      }
      defer_seed <- isTRUE(plan$defer_seed_screen) &&
        !"defer_seed_screen" %in% names(knobs$used) &&
        !is.null(designer) && "defer_seed_screen" %in% names(formals(designer))
      if (defer_seed) {
        args$defer_seed_screen <- TRUE
      }
      if (!is.null(plan$variants)) args$variants <- plan$variants
      # a designer that declares `haplotypes` uses the table in selection; one
      # that does not still carries it, and the layer screen reads it
      takes_haplotypes <- !is.null(designer) && !is.null(plan$haplotypes) &&
        "haplotypes" %in% names(formals(designer))
      if (takes_haplotypes) {
        args$haplotypes <- plan$haplotypes
      }
      # the avoid set is an objective term for the efficiency readout; every
      # other chemistry gets it in the layer screen after the design
      avoid_here <- !is.null(plan$avoid) && nrow(plan$avoid) > 0L
      if (avoid_here && identical(scheme_avoid_mode(sc), "efficiency")) {
        args$avoid <- plan$avoid
      }
      # the error becomes a value, so `attempts` records it and the walk still
      # reaches the next scheme; a warning is muffled, not caught, so it cannot
      # change control flow.  A designer that refuses by returning NULL says why
      # on its message stream, so keep the last message as that attempt's cause.
      m <- withCallingHandlers(
        tryCatch(
          rlang::exec(
            marker_design_at, !!!args,
            designer = designer, preset = plan$preset
          ),
          error = function(e) {
            # a crossed per-locus budget is not a verdict on this scheme: it
            # ends the walk, so the panel can tell it from an exhausted ladder
            if (inherits(e, "marker_locus_timeout")) stop(e)
            e
          }
        ),
        warning = function(w) invokeRestart("muffleWarning"),
        message = function(msg) {
          designer_msgs <<- c(designer_msgs, conditionMessage(msg))
        }
      )
      if (inherits(m, "error")) {
        cause <- conditionMessage(m)
        m <- NULL
      }
      assign(ck, m, envir = cache)
      if (!is.null(cause)) assign(killed, cause, envir = cache)
    }
    # apply the plan's trap layers to a copy: the cache keeps the raw design, so
    # a later solve with a different policy screens it again
    m <- marker_apply_traps(m, plan, target_id = tid)
    m <- attach_plan_haplotypes(m, plan_full, snp)
    # the avoid set and the haplotypes are graded in the chemistry's own readout
    m <- apply_layer_screen(m, plan_full, snp)
    ok <- marker_ok(m)
    if (is.null(cause)) {
      fallback <- if (length(designer_msgs)) designer_msgs[[length(designer_msgs)]] else NULL
      cause <- attempt_cause(m, ok, fallback = fallback)
    }
    attempts[[length(attempts) + 1L]] <- tibble::tibble(
      scheme = sc, cost = scheme_cost(sc, costs), ok = ok, cause = cause,
      unsupported = if (length(knobs$unsupported)) {
        paste(knobs$unsupported, collapse = ", ")
      } else {
        NA_character_
      }
    )
    if (ok && is.na(chosen)) {
      chosen <- sc
      marker <- m
      if (!all) break
    }
  }
  at <- purrr::list_rbind(attempts)
  trap_hits_n <- if (!is.null(marker) && !is.null(marker[["trap_hits"]])) {
    as.integer(nrow(marker[["trap_hits"]]))
  } else {
    as.integer(trap_hits_n)
  }
  if (!is.null(marker)) {
    # the plan's entries first, then the design-time inputs the builder recorded
    marker$chain <- c(plan_chain_of(plan_full), marker$chain %||% list())
  }
  list(
    scheme = chosen, cost = scheme_cost(chosen, costs), ok = !is.na(chosen),
    marker = marker, trap_scope = scope, trap_n = as.integer(trap_n),
    trap_hits_n = as.integer(trap_hits_n),
    tried = paste(at$scheme, collapse = ", "), attempts = at
  )
}

#' Solve a marker-design plan
#'
#' Runs the plan's targets against the plan's allowed chemistries, cheapest-first
#' (the tech cost schema), stopping at the first that designs each target.  The
#' expensive per-(target, chemistry) design is memoised in `cache`, so a repeated
#' target - or a re-solve with the same cache - costs nothing.  The result is a
#' tidy report (`report`), the per-scheme attempt matrix (`attempts`), and the
#' designed marker objects (`report$marker`), which [marker_tubes()], [marker_plot()]
#' and [marker_export()] consume.
#' @param plan a `marker_plan` (see [marker_plan()]).
#' @param ... passed to the per-scheme designer (e.g. `flank`, `cores`,
#'   `run_blast`).
#' @param cache an environment to memoise designs in; pass the same one across
#'   solves to reuse work.  `NULL` uses a fresh cache.
#' @param all evaluate every allowed scheme rather than stopping at the first
#'   that designs (a full attempt matrix; slower).
#' @param progress show a progress bar (default: when interactive).
#' @return a `marker_solved`: `report` (one row per target: `target_id`, `scheme`,
#'   `cost`, `ok`, `tried`, `trap_scope` (`unchecked`/`empty`/`target`/`plan`),
#'   `trap_n` (copies screened), `trap_hits_n`, `marker`), `attempts` (one row
#'   per target x tried scheme, with `cause` - why that scheme did not design
#'   the target, `NA` when it did), the `plan`/`schemes`/`cache`, `knobs` - the
#'   `...` the design ran with, kept
#'   so [marker_artefact()] can record them and [marker_replay()] can re-run the
#'   same design instead of a similar one - and, for a plan with a `region`, a
#'   `signals` table naming each haplotype's readout (`within_phased_block`).
#'
#' A plan carrying [marker_traps()] screens every designed KASP assay against
#' those competitive homologs; [marker_trap_policy()] decides whether a hit
#' rejects the scheme, downgrades it to `warn`, or is only recorded (ADR 0224).
#' A declared set with zero copies is `trap_scope = "empty"` and moves a
#' non-failing verdict to `"unknown"`: the screen did not run, so the target is
#' not clean.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' # `+` binds tighter than `|>`, so solve the whole plan in one call
#' solved <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci) + marker_tech(preset = "lab")
#' )
#' solved
#' @family plan
#' @export
marker_solve <- function(plan, ..., cache = NULL, all = FALSE, progress = interactive()) {
  if (!inherits(plan, "marker_plan")) {
    abort_msg("`plan` must be a marker_plan (see marker_plan()).")
  }
  tg <- plan$targets
  if (!is.null(plan$region)) {
    tg <- dplyr::bind_rows(tg, region_targets(plan))
  }
  tg <- filter_targets_by_depth(tg, plan$depth)
  if (!nrow(tg)) {
    abort_msg(
      "The plan has no targets; add them with marker_targets() or name a `region`."
    )
  }
  schemes <- plan_schemes(plan)
  if (is.null(cache)) cache <- new.env(parent = emptyenv())
  dots <- rlang::list2(...)

  key <- target_key(tg)
  idx <- which(!duplicated(key))
  nb <- if (isTRUE(progress)) cli::cli_progress_bar("Designing", total = length(idx))
  sols <- purrr::map(idx, function(i) {
    if (isTRUE(progress)) cli::cli_progress_update(id = nb)
    solve_one(plan, tg[i, , drop = FALSE], schemes, dots, cache, all = all)
  })
  if (isTRUE(progress)) cli::cli_progress_done(id = nb)
  names(sols) <- key[idx]
  recs <- sols[key]

  report <- tibble::tibble(
    label = tg$label,
    target_id = if ("target_id" %in% names(tg)) {
      as.character(tg$target_id)
    } else {
      as.character(tg$label)
    },
    chrom = tg$chrom, pos = tg$pos, ref = tg$ref, alt = tg$alt, type = tg$type,
    # recs is named by target key, and map_* carries those names; a report
    # column is data, not a named vector, so drop them here once.
    scheme = unname(purrr::map_chr(recs, "scheme")),
    cost = unname(purrr::map_dbl(recs, "cost")),
    ok = unname(purrr::map_lgl(recs, "ok")),
    tried = unname(purrr::map_chr(recs, "tried")),
    trap_scope = unname(purrr::map_chr(recs, function(r) {
      r$trap_scope %||% NA_character_
    })),
    trap_n = unname(purrr::map_int(recs, function(r) {
      r$trap_n %||% 0L
    })),
    trap_hits_n = unname(purrr::map_int(recs, function(r) {
      r$trap_hits_n %||% 0L
    })),
    marker = purrr::map(recs, "marker")
  )
  # a region's answer is only a statement about haplotypes inside its phased
  # block; the table says so on every row (roadmap Y2.1)
  signals <- if (is.null(plan$region)) NULL else region_signals(plan, report)
  attempts <- purrr::map2(
    tg$label, recs,
    function(lb, r) {
      a <- r$attempts
      a$label <- lb
      a[, c("label", "scheme", "cost", "ok", "cause", "unsupported")]
    }
  ) |>
    purrr::list_rbind()

  structure(
    list(
      report = report, attempts = attempts, plan = plan, schemes = schemes,
      cache = cache, knobs = dots, signals = signals,
      chain = plan_chain_of(plan)
    ),
    class = "marker_solved"
  )
}

#' @export
print.marker_solved <- function(x, ...) {
  r <- x$report
  cat(glue::glue("<marker_solved> {nrow(r)} target(s), {sum(r$ok)} solved\n"))
  print(r[setdiff(names(r), "marker")])
  invisible(x)
}

#' Plot a solved plan: which chemistry takes each target
#'
#' The attempt matrix as tiles: a row per target, a column per tried scheme,
#' shaded by cost, labelled with the outcome - the cheapest chemistry that
#' designs each target is the leftmost "solved" tile.
#' @param solved a `marker_solved` (see [marker_solve()]).
#' @return a `ggplot`.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' solved <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci) + marker_tech(preset = "lab")
#' )
#' marker_plot(solved)
#' @family plan
#' @export
marker_plot <- function(solved) {
  if (!inherits(solved, "marker_solved")) {
    abort_msg("`solved` must be a marker_solved (see marker_solve()).")
  }
  chain_require("marker_plot", solved$chain)
  rlang::check_installed("ggplot2", reason = gettext("to plot a solved plan"))
  a <- solved$attempts
  a$outcome <- dplyr::if_else(a$ok, "solved", "tried")
  caption <- if (length(solved$chain)) {
    paste("inputs:", paste(names(solved$chain), collapse = ", "))
  } else {
    NULL
  }
  ggplot2::ggplot(a, ggplot2::aes(x = .data$scheme, y = .data$label)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$cost), colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = .data$outcome), size = 2.6, colour = "grey20") +
    ggplot2::scale_fill_viridis_c(option = "C", na.value = "grey93") +
    ggplot2::labs(
      x = "chemistry (cheapest first)", y = NULL, fill = "cost",
      title = "Which chemistry takes each target", caption = caption
    ) +
    ggplot2::theme_minimal()
}

#' Write a solved plan to disk
#'
#' Writes the target report, the attempt matrix, every solved marker's primers,
#' the whole object, and - through [marker_artefact()] - the manifest
#' (`artefact.json`), the per-candidate decision log (`decisions.csv`), the gate
#' table of the chosen markers (`checks.csv`) and the target table.
#'
#' The artefact is the part a later reader can disagree with: it names the
#' hashed inputs, the engine versions and the overridden knobs, and
#' [marker_replay()] re-runs the design from `solved.rds` and compares.  Pass
#' `artefact = FALSE` for the bare tables.
#' @param solved a `marker_solved` (see [marker_solve()]).
#' @param dir output directory (default: a temp dir).
#' @param artefact also write the self-documenting manifest and decision log
#'   (default `TRUE`).
#' @return `dir`, invisibly.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' solved <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci) + marker_tech(preset = "lab")
#' )
#' marker_export(solved)
#' @family plan
#' @export
marker_export <- function(solved, dir = tempdir(), artefact = TRUE) {
  if (!inherits(solved, "marker_solved")) {
    abort_msg("`solved` must be a marker_solved (see marker_solve()).")
  }
  chain_require("marker_export", solved$chain)
  fs::dir_create(dir)
  # the same rule as marker_artefact() (ADR 0025 p.5): create the files, never
  # write through a link that would put them outside the directory
  refuse_links(dir, c("markers.csv", "attempts.csv", "primers.csv", "solved.rds"))
  readr::write_csv(
    solved$report[setdiff(names(solved$report), "marker")], fs::path(dir, "markers.csv")
  )
  readr::write_csv(solved$attempts, fs::path(dir, "attempts.csv"))
  readr::write_csv(marker_primers_table(solved), fs::path(dir, "primers.csv"))
  saveRDS(solved, fs::path(dir, "solved.rds"))
  if (isTRUE(artefact)) {
    marker_artefact(solved, dir = dir)
  }
  cli::cli_alert_success(gettext(
    "Wrote {.path {dir}} ({paste(sort(list.files(dir)), collapse = ', ')})."
  ))
  invisible(dir)
}

#' The primers of every solved marker, as a tidy table
#' @keywords internal
#' @noRd
marker_primers_table <- function(solved) {
  r <- solved$report
  purrr::map(which(r$ok), function(i) {
    pm <- marker_primers(r$marker[[i]])
    if (!length(pm)) {
      return(NULL)
    }
    tibble::tibble(
      target = r$label[i], scheme = r$scheme[i],
      role = names(pm), sequence = unname(pm)
    )
  }) |>
    purrr::list_rbind()
}
