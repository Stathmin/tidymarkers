# =============================================================================
#  optimize_panel.R  --  cheapest one-pot panel over candidate assays
# =============================================================================
#  The grouper in marker_one_pot.R answers "which assays fit together"; this
#  layer answers "which assays should be in the panel at all".  Both read the
#  same one_pot_matrix(), so a selected pot is re-checkable by the public
#  grouper: the rules do not fork here.
#
#  The search is an exact branch and bound over (locus -> candidate, pot
#  placement), not the greedy first fit.  It minimises, in order: pots, total
#  assay cost.  `max_nodes` is a deterministic work cap, never wall time, so the
#  same input gives the same answer; a capped run says `proven = FALSE`.
# =============================================================================

#' Optimise a panel into the cheapest one-pot set
#'
#' Chooses one candidate assay per locus, packs the chosen assays into
#' one-pot groups under [one_pot_matrix()] (and, when `primers` is supplied,
#' the cross-dimer screen), and minimises the number of reactions first and the
#' total assay cost second.  The search is exact within `max_nodes`; a capped
#' run returns its best set with `proven = FALSE` rather than pretending the
#' bound was closed.
#'
#' @param assays A data frame or tibble, one row per candidate assay.  Required
#'   columns: `label` (unique assay id), `scheme`, `tm` and `amplicon`, plus
#'   `locus`; a list-column `covers` may replace `locus` when one assay covers
#'   several loci.  Optional: `channel` (a missing value is treated as
#'   unassigned and shares), `cost` (overrides the scheme cost) and `primers`
#'   (a list-column of named oligo vectors, which turns on the cross-dimer
#'   screen).
#' @param loci Loci the panel must cover; default is every locus named by
#'   `assays`.  A locus no candidate can serve is returned in `uncovered`, never
#'   silently dropped.
#' @param max_markers Maximum assays per pot (a positive whole number, 4 by
#'   default, the same cap [marker_one_pot()] uses).
#' @param costs Named chemistry cost vector (see [marker_costs()]); the default
#'   is the shipped `KASP_TECH_COSTS` table.  A `cost` column, when present,
#'   wins per assay.
#' @param min_cross_run The cross-dimer base-pair rule for a `primers` list-column
#'   (see [primer_set_compatibility()]).
#' @param max_nodes Deterministic cap on branch-and-bound nodes.  When the cap
#'   is reached the best set found is returned with `proven = FALSE`.
#' @param reaction_cost Cost of one reaction (one pot), in the same relative
#'   units as `costs`; the default `1` is one cheap SNP assay
#'   (`KASP_TECH_COSTS[["kasp"]]`).  It is charged once per reaction, beside the
#'   per-assay synthesis cost, so a plan that splits the same assays into more
#'   reactions costs more.  `0` drops the per-reaction component and makes the
#'   split invisible again.
#' @return An S3 `marker_panel_optim` list:
#' * `selected` - one row per chosen assay: `pot`, `label`, `covers`, `scheme`,
#'   `tm`, `amplicon`, `channel`, `cost`;
#' * `pots` - one row per reaction: `pot`, `n`, `labels`, `cost`, `tm_span`,
#'   `amplicon_gap`;
#' * `alternatives` - per covered locus, every unused feasible candidate with
#'   its `delta_cost`, `same_pot` verdict and `delta_pots`;
#' * `uncovered` - loci no feasible candidate serves;
#' * `infeasible` - candidate assays that fail the matrix alone, with the
#'   failing rule(s);
#' * `cost` - total cost: the per-assay synthesis component plus the
#'   per-reaction component, `sum(selected$cost) + n_reactions * reaction_cost`;
#' * `cost_components` - the two named components (`assays`, `reactions`) and
#'   their `total`, so a reader can see which part the split moved;
#' * `n_reactions` - number of reactions (pots) the plan needs; equal to
#'   `n_pots`, named for the cost accounting;
#' * `n_pots`, `coverage`, `proven` and `nodes`;
#' * `screen` - `"cross_dimer"` when every selected assay contributed a usable
#'   primer set and the cross-dimer screen ran, `"structural"` otherwise;
#' * `n_primers` - number of primers (oligos) the selected assays contributed to
#'   the screen;
#' * `one_pot_ready` - `TRUE` only when `proven` and `screen == "cross_dimer"`;
#'   a structural run is never a one-pot claim;
#' * `experimental` - `TRUE`: reagent compatibility and channel overlap beyond
#'   the declared `channel` are not modelled.
#'
#' @details Coverage comes before cost: every locus with at least one feasible
#'   candidate is covered, then the pot count and cost are minimised.  A
#'   candidate that cannot stand alone under the matrix is listed in
#'   `infeasible` and cannot be selected.
#'
#'   `alternatives` is a one-locus swap view: `same_pot = TRUE` means the
#'   alternative fits the chosen assay's pot without it, so swapping keeps the
#'   pot count.  `delta_pots` counts the extra reactions the swap needs and
#'   ignores any loci the chosen assay covered beyond this one; `covers` shows
#'   them.
#' @examples
#' assays <- data.frame(
#'   label = c("a1", "a2", "b1", "b2"),
#'   locus = c("a", "a", "b", "b"),
#'   scheme = "kasp",
#'   tm = c(60, 62, 57, 59),
#'   amplicon = c(100, 140, 90, 120)
#' )
#' panel <- optimize_panel(assays)
#' panel$selected
#' panel$n_pots
#' @family multiplex
#' @export
optimize_panel <- function(assays, loci = NULL, max_markers = 4L, costs = NULL,
                           min_cross_run = 6L, max_nodes = 200000L,
                           reaction_cost = 1) {
  if (!is.data.frame(assays)) {
    abort_msg("`assays` must be a data frame or tibble, not {.cls {class(assays)}}.")
  }
  if (!nrow(assays)) {
    abort_msg("`assays` has no rows, so there is no panel to optimise.")
  }
  need_cols(
    assays, c("label", "scheme", "tm", "amplicon"),
    arg = "assays",
    i = gettext("An assay needs {.field label}, {.field scheme}, {.field tm} and {.field amplicon}.")
  )
  if (!"locus" %in% names(assays) && !"covers" %in% names(assays)) {
    abort_msg("`assays` needs a {.field locus} column or a list-column {.field covers}.")
  }
  if (!is_whole_number(max_markers)) {
    abort_msg("`max_markers` must be one positive whole number, not {.val {max_markers}}.")
  }
  if (!is_whole_number(max_nodes)) {
    abort_msg("`max_nodes` must be one positive whole number, not {.val {max_nodes}}.")
  }
  reaction_cost_ok <- is.numeric(reaction_cost) && length(reaction_cost) == 1L &&
    !is.na(reaction_cost) && reaction_cost >= 0 && is.finite(reaction_cost)
  if (!reaction_cost_ok) {
    abort_msg("`reaction_cost` must be one finite non-negative number, not {.val {reaction_cost}}.")
  }
  max_markers <- as.integer(max_markers)
  max_nodes <- as.integer(max_nodes)

  labels <- as.character(assays$label)
  if (anyNA(labels) || any(!nzchar(labels))) {
    abort_msg("Every `assays$label` must be a non-empty string.")
  }
  if (anyDuplicated(labels)) {
    abort_msg("`assays$label` must be unique; duplicated: {.val {unique(labels[duplicated(labels)])}}.")
  }
  if (!is.numeric(assays$tm) || !is.numeric(assays$amplicon)) {
    abort_msg("{.field tm} and {.field amplicon} must be numeric.")
  }
  covers <- optimize_covers(assays, labels)
  loci <- optimize_loci(loci, covers)
  cover_idx <- lapply(covers, function(x) match(x, loci))

  costs <- if (is.null(costs)) KASP_TECH_COSTS else do.call(marker_costs, as.list(costs))
  cost <- optimize_cost(assays, costs, labels)
  channel <- if ("channel" %in% names(assays)) as.character(assays$channel) else rep(NA_character_, nrow(assays))
  std <- tibble::tibble(
    label = labels, scheme = as.character(assays$scheme),
    tm = as.numeric(assays$tm), amplicon = as.numeric(assays$amplicon),
    channel = channel
  )
  matrix <- one_pot_matrix()
  self_ok <- vapply(seq_len(nrow(std)), function(i) {
    isTRUE(one_pot_compatible(std[i, , drop = FALSE], matrix))
  }, logical(1))
  primers <- if ("primers" %in% names(assays)) assays$primers else NULL
  ok <- optimize_pairs(std, matrix, primers, min_cross_run)
  ok <- ok & outer(self_ok, self_ok, "&")
  diag(ok) <- self_ok

  by_locus <- lapply(loci, function(l) which(vapply(covers, function(x) l %in% x, logical(1))))
  by_locus <- lapply(by_locus, function(ix) ix[self_ok[ix]])
  active <- which(lengths(by_locus) > 0L)
  uncovered <- loci[setdiff(seq_along(loci), active)]

  fit <- optimize_search(
    covers = cover_idx, by_locus = by_locus, active = active, cost = cost,
    ok = ok, labels = labels, max_markers = max_markers, max_nodes = max_nodes
  )

  selected_idx <- unlist(fit$pots, use.names = FALSE)
  pot_of <- rep(NA_integer_, nrow(std))
  for (p in seq_along(fit$pots)) pot_of[fit$pots[[p]]] <- p
  selected <- tibble::tibble(
    pot = pot_of[selected_idx],
    label = labels[selected_idx],
    covers = covers[selected_idx],
    scheme = std$scheme[selected_idx],
    tm = std$tm[selected_idx],
    amplicon = std$amplicon[selected_idx],
    channel = std$channel[selected_idx],
    cost = cost[selected_idx]
  )
  pots <- optimize_pot_rows(fit$pots, labels, cost, std)
  alternatives <- optimize_alternatives(
    loci, covers, by_locus, self_ok, ok, fit$pots, pot_of, cost, labels,
    max_markers
  )
  reasons <- vapply(which(!self_ok), function(i) {
    v <- one_pot_compatible(std[i, , drop = FALSE], matrix, require = "any")
    paste(names(v)[!v], collapse = ", ")
  }, character(1))
  infeasible <- tibble::tibble(label = labels[!self_ok], reason = reasons)

  # `screen` describes the panel actually returned: a cross-dimer claim needs a
  # usable primer set on every selected assay.  A missing or unusable set keeps
  # the run structural and `one_pot_ready` FALSE, so `proven` alone is never a
  # "panel is ready" claim.
  screened <- if (is.null(primers)) {
    rep(FALSE, nrow(std))
  } else {
    primer_set_usable(primers)
  }
  selected_screened <- screened[selected_idx]
  screen <- if (length(selected_idx) && all(selected_screened)) "cross_dimer" else "structural"
  n_primers <- if (is.null(primers)) {
    0L
  } else {
    sum(lengths(primers[selected_idx][selected_screened]))
  }
  one_pot_ready <- isTRUE(fit$proven) && identical(screen, "cross_dimer")
  n_reactions <- length(fit$pots)
  # Per assay the oligo set is synthesised once; per reaction the master mix,
  # the well and the pipetting are paid again.  Plate and shipping are fixed per
  # order below one 96-well plate, so they do not price a 6 vs 19 split.
  assay_component <- sum(cost[selected_idx])
  reaction_component <- n_reactions * reaction_cost

  structure(
    list(
      selected = selected,
      pots = pots,
      alternatives = alternatives,
      uncovered = uncovered,
      infeasible = infeasible,
      cost = assay_component + reaction_component,
      cost_components = c(
        assays = assay_component,
        reactions = reaction_component,
        total = assay_component + reaction_component
      ),
      n_reactions = n_reactions,
      n_pots = length(fit$pots),
      coverage = c(covered = length(active), total = length(loci)),
      proven = fit$proven,
      nodes = fit$nodes,
      screen = screen,
      n_primers = n_primers,
      one_pot_ready = one_pot_ready,
      experimental = TRUE
    ),
    class = "marker_panel_optim"
  )
}

#' @export
print.marker_panel_optim <- function(x, ...) {
  parts <- x$cost_components %||% c(assays = x$cost, reactions = 0, total = x$cost)
  cat(glue::glue(
    "<marker_panel_optim> {x$n_pots} pot(s); {nrow(x$selected)} assay(s); ",
    "cost {format(x$cost, digits = 4)} ",
    "(assays {format(parts[['assays']], digits = 4)} + ",
    "reactions {format(parts[['reactions']], digits = 4)}); coverage ",
    "{x$coverage[['covered']]}/{x$coverage[['total']]}\n"
  ))
  if (nrow(x$selected)) {
    print(utils::head(x$selected, 12L))
  }
  if (length(x$uncovered)) {
    cat(glue::glue("  uncovered: {paste(x$uncovered, collapse = ', ')}\n"))
  }
  cat(glue::glue(
    "  screen: {x$screen}; n_primers: {x$n_primers}; ",
    "one_pot_ready: {x$one_pot_ready}\n"
  ))
  if (!isTRUE(x$one_pot_ready) && identical(x$screen, "structural")) {
    cat("  cross-dimer screen: not run (no usable primers on every selected assay)\n")
  }
  if (isTRUE(x$experimental)) {
    cat("  experimental: reagent compatibility and channel overlap are not modelled\n")
  }
  invisible(x)
}

# ---- internals ---------------------------------------------------------------

# `covers` is either the one-locus `locus` column or a multi-locus list-column.
optimize_covers <- function(assays, labels) {
  if ("covers" %in% names(assays)) {
    covers <- assays$covers
    if (!is.list(covers)) covers <- as.list(covers)
  } else {
    covers <- as.list(as.character(assays$locus))
  }
  covers <- lapply(covers, function(x) unique(as.character(x)))
  bad <- vapply(covers, function(x) {
    !length(x) || anyNA(x) || any(!nzchar(x))
  }, logical(1))
  if (any(bad)) {
    abort_msg(
      "`covers` has no locus for assay {.val {labels[which(bad)[1L]]}}; ",
      "every row must name at least one non-empty locus."
    )
  }
  covers
}

optimize_loci <- function(loci, covers) {
  if (is.null(loci)) {
    return(unique(unlist(covers, use.names = FALSE)))
  }
  if (!is.character(loci) || !length(loci) || anyNA(loci) || any(!nzchar(loci))) {
    abort_msg("`loci` must be a non-empty character vector of locus names.")
  }
  loci <- unique(loci)
  outside <- setdiff(unique(unlist(covers, use.names = FALSE)), loci)
  if (length(outside)) {
    abort_msg(
      "`assays` covers loci outside `loci`: {.val {outside}}.",
      i = "Pass every locus the panel should consider, or drop those assay rows."
    )
  }
  loci
}

optimize_cost <- function(assays, costs, labels) {
  if ("cost" %in% names(assays)) {
    cost <- as.numeric(assays$cost)
  } else {
    # a stored fixture may still name a deprecated id; the cost schema is keyed
    # by the chemistry, so resolve it the same way marker_tech() does
    ids <- as.character(assays$scheme)
    known <- !is.na(ids)
    ids[known] <- vapply(ids[known], function(s) resolve_scheme(s)$scheme, character(1))
    cost <- unname(costs[ids])
  }
  bad <- which(!is.finite(cost) | cost < 0)
  if (length(bad)) {
    abort_msg(
      "No finite non-negative cost for assay {.val {labels[bad[1L]]}} ",
      "(scheme {.val {assays$scheme[bad[1L]]}}).",
      i = "Name a known `scheme`, supply a `cost` column, or override `costs`."
    )
  }
  cost
}

# A primer set is screened only when it is a named, non-empty, non-NA oligo
# vector: a half-filled row must not read as "screened".
primer_set_usable <- function(primers) {
  vapply(primers, function(p) {
    is.character(p) && length(p) && !anyNA(p) && all(nzchar(p)) &&
      !is.null(names(p)) && all(nzchar(names(p)))
  }, logical(1))
}

# Every rule in one_pot_matrix() is pairwise, so a set passes iff every pair and
# every singleton passes.  Precomputing the pair matrix keeps the search cheap.
optimize_pairs <- function(std, matrix, primers, min_cross_run) {
  n <- nrow(std)
  ok <- matrix(TRUE, n, n)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i == j) next
      pair <- std[c(i, j), , drop = FALSE]
      ok[i, j] <- isTRUE(one_pot_compatible(pair, matrix))
    }
  }
  if (is.null(primers)) {
    return(ok)
  }
  if (!is.list(primers)) {
    abort_msg("`assays$primers` must be a list-column of named oligo vectors.")
  }
  usable <- primer_set_usable(primers)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i >= j) next
      if (!usable[i] || !usable[j]) {
        ok[i, j] <- ok[j, i] <- FALSE
        next
      }
      pooled <- c(
        stats::setNames(primers[[i]], paste0(std$label[i], ":", names(primers[[i]]))),
        stats::setNames(primers[[j]], paste0(std$label[j], ":", names(primers[[j]])))
      )
      cc <- primer_set_compatibility(pooled, min_cross_run = min_cross_run)
      cross <- cc[cc$kind == "cross", , drop = FALSE]
      # a clean cross screen cannot rescue a structural mismatch found above
      ok[i, j] <- ok[j, i] <- ok[i, j] && all(cross$pass)
    }
  }
  ok
}

optimize_greedy <- function(covers, by_locus, active, cost, ok, labels, max_markers) {
  # `covers` indexes loci, so the logbook must span the loci, not the assays
  n_loci <- length(by_locus)
  selected <- integer(0)
  covered <- logical(n_loci)
  for (l in active) {
    if (covered[l]) next
    cand <- by_locus[[l]]
    cand <- cand[order(cost[cand], labels[cand])]
    i <- cand[[1L]]
    selected <- c(selected, i)
    covered[covers[[i]]] <- TRUE
  }
  degree <- vapply(selected, function(i) sum(!ok[i, selected]), integer(1))
  ord <- selected[order(-degree, cost[selected], labels[selected])]
  pots <- list()
  for (i in ord) {
    placed <- FALSE
    for (p in seq_along(pots)) {
      if (length(pots[[p]]) < max_markers && all(ok[i, pots[[p]]])) {
        pots[[p]] <- c(pots[[p]], i)
        placed <- TRUE
        break
      }
    }
    if (!placed) pots[[length(pots) + 1L]] <- i
  }
  list(pots = pots, cost = sum(cost[selected]))
}

optimize_search <- function(covers, by_locus, active, cost, ok, labels, max_markers, max_nodes) {
  # `covers` indexes loci, so the logbook must span the loci, not the assays
  n_loci <- length(by_locus)
  greedy <- optimize_greedy(covers, by_locus, active, cost, ok, labels, max_markers)
  st <- new.env(parent = emptyenv())
  st$best <- list(pots = greedy$pots, cost = greedy$cost)
  st$best_n <- length(st$best$pots)
  st$best_cost <- st$best$cost
  st$best_assays <- sum(lengths(st$best$pots))
  st$cover_count <- integer(n_loci)
  st$pots <- list()
  st$total <- 0
  st$nodes <- 0L
  st$exhausted <- FALSE
  max_cover <- max(lengths(covers))
  # one assay can cover several loci, so summing per-locus minima would
  # overstate the remaining cost and prune a cheaper shared assay; the cheapest
  # single assay times the fewest assays still needed is a true lower bound
  min_assay <- if (length(active)) {
    min(cost[unlist(by_locus[active], use.names = FALSE)])
  } else {
    Inf
  }

  rec <- function() {
    if (st$exhausted) {
      return(invisible(NULL))
    }
    st$nodes <- st$nodes + 1L
    if (st$nodes > max_nodes) {
      st$exhausted <- TRUE
      return(invisible(NULL))
    }
    open <- intersect(which(st$cover_count == 0L), active)
    if (!length(open)) {
      n_assays <- sum(lengths(st$pots))
      better <- length(st$pots) < st$best_n ||
        (length(st$pots) == st$best_n && st$total < st$best_cost) ||
        (length(st$pots) == st$best_n && st$total == st$best_cost && n_assays < st$best_assays)
      if (better) {
        st$best <- list(pots = st$pots, cost = st$total)
        st$best_n <- length(st$pots)
        st$best_cost <- st$total
        st$best_assays <- n_assays
      }
      return(invisible(NULL))
    }
    # one pot holds at most `max_markers` assays and one assay covers at most
    # `max_cover` loci: at least this many assays remain, in at least this many
    # pots (which existing pots may already provide)
    needed <- sum(lengths(st$pots)) + ceiling(length(open) / max_cover)
    lb <- max(length(st$pots), ceiling(needed / max_markers))
    if (lb > st$best_n) {
      return(invisible(NULL))
    }
    if (lb == st$best_n) {
      remaining <- ceiling(length(open) / max_cover) * min_assay
      if (!is.finite(remaining) || st$total + remaining > st$best_cost) {
        return(invisible(NULL))
      }
    }
    counts <- vapply(open, function(l) {
      length(setdiff(by_locus[[l]], unlist(st$pots, use.names = FALSE)))
    }, integer(1))
    pivot <- open[[which.min(counts)]]
    cand <- setdiff(by_locus[[pivot]], unlist(st$pots, use.names = FALSE))
    cand <- cand[order(cost[cand], cand)]
    for (i in cand) {
      for (p in seq_along(st$pots)) {
        if (length(st$pots[[p]]) >= max_markers || !all(ok[i, st$pots[[p]]])) next
        st$pots[[p]] <- c(st$pots[[p]], i)
        st$cover_count[covers[[i]]] <- st$cover_count[covers[[i]]] + 1L
        st$total <- st$total + cost[i]
        rec()
        st$total <- st$total - cost[i]
        st$cover_count[covers[[i]]] <- st$cover_count[covers[[i]]] - 1L
        st$pots[[p]] <- st$pots[[p]][-length(st$pots[[p]])]
        if (st$exhausted) {
          return(invisible(NULL))
        }
      }
      if (length(st$pots) + 1L <= st$best_n) {
        st$pots[[length(st$pots) + 1L]] <- i
        st$cover_count[covers[[i]]] <- st$cover_count[covers[[i]]] + 1L
        st$total <- st$total + cost[i]
        rec()
        st$total <- st$total - cost[i]
        st$cover_count[covers[[i]]] <- st$cover_count[covers[[i]]] - 1L
        st$pots[[length(st$pots)]] <- NULL
        if (st$exhausted) {
          return(invisible(NULL))
        }
      }
    }
    invisible(NULL)
  }
  rec()
  list(
    pots = st$best$pots, cost = st$best$cost,
    proven = !st$exhausted, nodes = st$nodes
  )
}

# The greedy takes labels only for a stable tie-break.
optimize_pot_rows <- function(pots, labels, cost, std) {
  if (!length(pots)) {
    return(tibble::tibble(
      pot = integer(), n = integer(), labels = character(), cost = numeric(),
      tm_span = numeric(), amplicon_gap = numeric()
    ))
  }
  rows <- lapply(seq_along(pots), function(p) {
    idx <- pots[[p]]
    gaps <- if (length(idx) > 1L) min(diff(sort(std$amplicon[idx]))) else NA_real_
    tibble::tibble(
      pot = p, n = length(idx), labels = paste(labels[idx], collapse = ", "),
      cost = sum(cost[idx]),
      tm_span = max(std$tm[idx]) - min(std$tm[idx]),
      amplicon_gap = gaps
    )
  })
  purrr::list_rbind(rows)
}

optimize_alternatives <- function(loci, covers, by_locus, self_ok, ok, pots,
                                  pot_of, cost, labels, max_markers) {
  selected <- unlist(pots, use.names = FALSE)
  if (!length(selected)) {
    return(tibble::tibble(
      locus = character(), chosen = character(), alternative = character(),
      covers = character(), delta_cost = numeric(), same_pot = logical(),
      delta_pots = integer()
    ))
  }
  rows <- list()
  for (k in seq_along(loci)) {
    l <- loci[[k]]
    hit <- selected[vapply(selected, function(i) l %in% covers[[i]], logical(1))]
    if (!length(hit)) next
    i <- hit[[1L]]
    others <- setdiff(pots[[pot_of[i]]], i)
    alt <- setdiff(by_locus[[k]], selected)
    alt <- alt[alt != i & self_ok[alt]]
    for (j in alt) {
      same_pot <- length(others) < max_markers && all(ok[j, others])
      delta_pots <- if (same_pot || !length(others)) 0L else 1L
      rows[[length(rows) + 1L]] <- tibble::tibble(
        locus = l, chosen = labels[i], alternative = labels[j],
        covers = paste(covers[[j]], collapse = ";"),
        delta_cost = cost[j] - cost[i],
        same_pot = same_pot, delta_pots = delta_pots
      )
    }
  }
  if (!length(rows)) {
    return(tibble::tibble(
      locus = character(), chosen = character(), alternative = character(),
      covers = character(), delta_cost = numeric(), same_pot = logical(),
      delta_pots = integer()
    ))
  }
  purrr::list_rbind(rows)
}
