# =============================================================================
#  marker_gate.R  --  one gate record, one cost order, three outcomes
# =============================================================================
#  A gate is a plan-level value: a name, the cost of asking it, and a predicate
#  over one candidate.  The cheapest gate is asked first, a failure or an
#  unknown answer stops the walk, and `unknown` is never a pass (ADR 0232).
#  A chemistry owns only its own predicates; the shared presence/size/melt
#  gates are added to every scheme so no chemistry can skip them.
# =============================================================================

#' A gate: a name, a cost and a predicate
#' @param name a single non-empty label.
#' @param cost a single finite non-negative number; lower is asked first.
#' @param predicate a function of one candidate returning `TRUE`/`FALSE`, one of
#'   `"pass"`/`"fail"`/`"unknown"`, or `NA`.
#' @return a `marker_gate` list with `name`, `cost` and `predicate`.
#' @keywords internal
#' @noRd
marker_gate <- function(name, cost, predicate) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
    abort_msg("`name` must be one non-empty string.")
  }
  if (!is.numeric(cost) || length(cost) != 1L || !is.finite(cost) || cost < 0) {
    abort_msg("`cost` must be one finite non-negative number.")
  }
  if (!is.function(predicate)) {
    abort_msg("`predicate` must be a function of one candidate.")
  }
  structure(
    list(name = name, cost = as.numeric(cost), predicate = predicate),
    class = "marker_gate"
  )
}

#' The three-valued outcome of one predicate
#' @param answer the predicate's value.
#' @return `"pass"`, `"fail"` or `"unknown"`.
#' @keywords internal
#' @noRd
marker_gate_answer <- function(answer) {
  if (is.character(answer) && length(answer) == 1L && !is.na(answer)) {
    answer <- tolower(answer)
    if (answer %in% c("pass", "fail", "unknown")) {
      return(answer)
    }
    return("unknown")
  }
  if (isTRUE(answer)) {
    return("pass")
  }
  if (identical(answer, FALSE)) {
    return("fail")
  }
  "unknown"
}

#' Ask one gate
#' @param gate a `marker_gate`.
#' @param candidate the value its predicate reads.
#' @param ... passed to the predicate.
#' @return `"pass"`, `"fail"` or `"unknown"`; an error or `NA` is `"unknown"`.
#' @keywords internal
#' @noRd
marker_gate_status <- function(gate, candidate, ...) {
  answer <- tryCatch(
    gate$predicate(candidate, ...),
    error = function(e) NA
  )
  marker_gate_answer(answer)
}

#' Ask every gate, cheapest first, and stop at the first non-pass
#'
#' The sort is stable on `cost`, then on `name`, so two gates of the same price
#' have one declared order.  A gate that fails or answers `unknown` ends the
#' walk: a later, more expensive gate cannot turn it into a pass.
#' @param gates a list of `marker_gate` records.
#' @param candidate the value their predicates read.
#' @return `list(status, gates)`: the overall outcome and the rows asked.
#' @keywords internal
#' @noRd
marker_gates_run <- function(gates, candidate) {
  if (!length(gates)) {
    return(list(
      status = "pass",
      gates = tibble::tibble(name = character(), cost = numeric(), status = character())
    ))
  }
  ord <- order(
    vapply(gates, `[[`, numeric(1), "cost"),
    vapply(gates, `[[`, character(1), "name")
  )
  gates <- gates[ord]
  rows <- list()
  status <- "pass"
  for (g in gates) {
    answer <- marker_gate_status(g, candidate)
    rows[[length(rows) + 1L]] <- tibble::tibble(
      name = g$name, cost = g$cost, status = answer
    )
    if (answer != "pass") {
      status <- answer
      break
    }
  }
  list(status = status, gates = purrr::list_rbind(rows))
}

#' The gates a scheme registers, cheapest-first by cost
#'
#' Every scheme gets the shared presence/size/melt gates.  A chemistry adds
#' only the predicates its own design can judge: CAPS its site and fragment
#' lengths, HRM the amplicon dTm, ARMS the inner-primer sizes, KASP the terminal
#' base and stabiliser.  The remaining chemistries add none.
#' @param scheme a scheme id.
#' @return a list of `marker_gate` records.
#' @keywords internal
#' @noRd
marker_scheme_gates <- function(scheme) {
  primers <- function(candidate) candidate$primers
  shared <- list(
    marker_gate("presence", 0, function(candidate) {
      p <- primers(candidate)
      length(p) > 0L && all(!is.na(p) & nzchar(p))
    }),
    marker_gate("size", 1, function(candidate) {
      p <- primers(candidate)
      all(nchar(p) >= 8L & nchar(p) <= 80L)
    }),
    marker_gate("melt", 2, function(candidate) {
      p <- primers(candidate)
      all(is.finite(primer_record(p)$tm))
    })
  )
  base <- scheme_base(as.character(scheme)[[1L]])
  own <- switch(base,
    caps = list(
      marker_gate("caps_site", 3, function(candidate) {
        # the enzyme is the discriminating site's owner; a dCAPS primer
        # introduces it, and the design may carry no separate site row
        !is.null(candidate$marker$enzyme) ||
          (!is.null(candidate$marker$site) && nrow(candidate$marker$site) > 0L)
      }),
      marker_gate("caps_fragments", 4, function(candidate) {
        fr <- candidate$marker$fragments_ref
        fa <- candidate$marker$fragments_alt
        length(fr) > 0L && length(fa) > 0L && all(fr > 0L) && all(fa > 0L)
      })
    ),
    hrm = list(
      marker_gate("hrm_dtm", 3, function(candidate) {
        p <- candidate$marker$primers
        if (is.null(p$forward) || is.null(p$reverse)) {
          return(NA)
        }
        rec <- primer_record(c(p$forward, p$reverse))
        is.finite(abs(rec$tm[[1L]] - rec$tm[[2L]]))
      })
    ),
    arms = list(
      marker_gate("arms_inner_sizes", 3, function(candidate) {
        inner <- candidate$marker$inner
        if (is.null(inner$ref$primer) || is.null(inner$alt$primer)) {
          return(NA)
        }
        all(nchar(c(inner$ref$primer, inner$alt$primer)) > 0L)
      })
    ),
    kasp = list(
      marker_gate("kasp_terminal_base", 3, function(candidate) {
        a <- candidate$marker$assay
        if (is.null(a$as_ref) || is.null(a$as_alt)) {
          return(NA)
        }
        ref <- toupper(substr(a$as_ref[[1L]], nchar(a$as_ref[[1L]]), nchar(a$as_ref[[1L]])))
        alt <- toupper(substr(a$as_alt[[1L]], nchar(a$as_alt[[1L]]), nchar(a$as_alt[[1L]])))
        ref != alt && ref %in% c("A", "C", "G", "T") && alt %in% c("A", "C", "G", "T")
      }),
      marker_gate("kasp_stabiliser", 4, function(candidate) {
        # the designer records a deliberate stabiliser mismatch; a marker that
        # carries no such claim has nothing to check here
        candidate$stabiliser %||% TRUE
      })
    ),
    NULL
  )
  c(shared, own)
}

#' The marker's scheme, as the gate registry reads it
#' @keywords internal
#' @noRd
marker_gate_scheme <- function(marker) {
  s <- marker$scheme %||% class(marker)[[1L]]
  sub("^marker_", "", as.character(s)[[1L]])
}
