# =============================================================================
#  marker_gate.R  --  one gate record, one cost order, three outcomes
# =============================================================================

#  A gate is a plan-level value: a name, a class, the cost of asking it, the
#  stage that owns it, a human title and a predicate over one candidate.  The
#  cheapest gate is asked first, a failure or an unknown answer stops the walk,
#  and `unknown` is never a pass (ADR 0232).
#
#  Class H is physics: a failing H gate means the readout cannot work at all.
#  Class P is a prerequisite (the value is missing or malformed), class S is a
#  soft preference.  Only H predicates live here; anything needing a genome
#  engine or BLAST is a later stage, never an H gate.
#
#  A chemistry owns only its own predicates; the shared alphabet / length /
#  target / amplicon gates are added to every scheme so no chemistry can skip
#  them.  The decision graph is built from this registry, so a gate the graph
#  shows is a gate the runner asks.
# =============================================================================

# The KASP competition window: the two AS arms anneal against each other, so a
# Tm gap wider than this makes the readout a Tm difference, not an allele call.
GATE_TM_COMPETITION <- 5

#' A gate: a name, a class, a cost, a stage, a title and a predicate
#'
#' @param name a single non-empty label.
#' @param cost a single finite non-negative number; lower is asked first.
#' @param predicate a function of one candidate returning `TRUE`/`FALSE`, one of
#'   `"pass"`/`"fail"`/`"unknown"`, or [marker_gate_unknown()].
#' @param class `"H"` (physics: fail means the readout cannot work), `"P"`
#'   (prerequisite) or `"S"` (soft).
#' @param stage the pipeline stage the gate belongs to.
#' @param title the human title a decision graph prints.
#' @return a `marker_gate` list with `name`, `cost`, `predicate`, `class`,
#'   `stage` and `title`.
#' @keywords internal
#' @noRd
marker_gate <- function(name, cost, predicate, class = "H", stage = "shared",
                        title = name) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
    abort_msg("`name` must be one non-empty string.")
  }
  if (!is.numeric(cost) || length(cost) != 1L || !is.finite(cost) || cost < 0) {
    abort_msg("`cost` must be one finite non-negative number.")
  }
  if (!is.function(predicate)) {
    abort_msg("`predicate` must be a function of one candidate.")
  }
  if (!is.character(class) || length(class) != 1L || !class %in% c("H", "P", "S")) {
    abort_msg("`class` must be one of \"H\", \"P\" or \"S\".")
  }
  if (!is.character(stage) || length(stage) != 1L || is.na(stage) || !nzchar(stage)) {
    abort_msg("`stage` must be one non-empty string.")
  }
  if (!is.character(title) || length(title) != 1L || is.na(title) || !nzchar(title)) {
    abort_msg("`title` must be one non-empty string.")
  }
  structure(
    list(
      name = name, cost = as.numeric(cost), predicate = predicate,
      class = class, stage = stage, title = title
    ),
    class = "marker_gate"
  )
}

#' An unknown answer that names the field the predicate could not read
#' @param field the missing field, e.g. `"marker$site"`.
#' @return a string `"unknown: missing <field>"`; [marker_gate_answer()] reads
#'   it as `"unknown"` and [marker_gates_run()] keeps it as the reason.
#' @keywords internal
#' @noRd
marker_gate_unknown <- function(field) {
  paste0("unknown: missing ", as.character(field)[[1L]])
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
    if (startsWith(answer, "unknown")) {
      return("unknown")
    }
    if (startsWith(answer, "fail")) {
      return("fail")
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
  marker_gate_answer(marker_gate_answer_raw(gate, candidate, ...))
}

# the predicate's raw answer, so a named missing field survives to the report
marker_gate_answer_raw <- function(gate, candidate, ...) {
  tryCatch(
    gate$predicate(candidate, ...),
    error = function(e) NA
  )
}

#' Ask every gate, cheapest first, and stop at the first non-pass
#'
#' The sort is stable on `cost`, then on `name`, so two gates of the same price
#' have one declared order.  A gate that fails or answers `unknown` ends the
#' walk: a later, more expensive gate cannot turn it into a pass.
#' @param gates a list of `marker_gate` records.
#' @param candidate the value their predicates read.
#' @return `list(status, gates)`: the overall outcome and the rows asked.  Each
#'   row carries the mapped `status` and the predicate's raw `answer`.
#' @keywords internal
#' @noRd
marker_gates_run <- function(gates, candidate) {
  empty <- tibble::tibble(
    name = character(), cost = numeric(), status = character(), answer = character()
  )
  if (!length(gates)) {
    return(list(status = "pass", gates = empty))
  }
  ord <- order(
    vapply(gates, `[[`, numeric(1), "cost"),
    vapply(gates, `[[`, character(1), "name")
  )
  gates <- gates[ord]
  rows <- list()
  status <- "pass"
  for (g in gates) {
    raw <- marker_gate_answer_raw(g, candidate)
    answer <- marker_gate_answer(raw)
    rows[[length(rows) + 1L]] <- tibble::tibble(
      name = g$name, cost = g$cost, status = answer,
      answer = if (is.null(raw)) NA_character_ else as.character(raw)[[1L]]
    )
    if (answer != "pass") {
      status <- answer
      break
    }
  }
  list(status = status, gates = purrr::list_rbind(rows))
}

# ---------------------------------------------------------------------------
#  the registry: the one list the runner and the graph both read
# ---------------------------------------------------------------------------

gate_registry_state <- local({
  e <- new.env(parent = emptyenv())
  e$extra <- list()
  e$token <- 0L
  e
})

#' Register one gate for a scheme (the seam a mutation test uses)
#' @param scheme a scheme id.
#' @param gate a `marker_gate`.
#' @return the gate, invisibly.
#' @keywords internal
#' @noRd
marker_gate_register <- function(scheme, gate) {
  if (!inherits(gate, "marker_gate")) {
    abort_msg("`gate` must be a marker_gate record.")
  }
  key <- as.character(scheme)[[1L]]
  gate_registry_state$extra[[key]][[gate$name]] <- gate
  gate_registry_state$token <- gate_registry_state$token + 1L
  invisible(gate)
}

#' Remove a registered gate
#' @param scheme a scheme id.
#' @param name the gate name.
#' @return `TRUE` invisibly when a gate was removed.
#' @keywords internal
#' @noRd
marker_gate_unregister <- function(scheme, name) {
  key <- as.character(scheme)[[1L]]
  had <- !is.null(gate_registry_state$extra[[key]][[name]])
  gate_registry_state$extra[[key]][[name]] <- NULL
  if (had) gate_registry_state$token <- gate_registry_state$token + 1L
  invisible(had)
}

#' A token that changes when the registered gate set changes
#' @keywords internal
#' @noRd
gate_registry_token <- function() {
  gate_registry_state$token
}

# ---------------------------------------------------------------------------
#  local readers: a predicate names the field it could not read
# ---------------------------------------------------------------------------

gate_marker <- function(candidate) candidate$marker %||% candidate

gate_scheme <- function(candidate) {
  m <- gate_marker(candidate)
  (m$scheme %||% candidate$scheme %||% "kasp")[[1L]]
}

gate_primers <- function(candidate) {
  p <- candidate$primers
  if (is.null(p) || !length(p)) {
    p <- tryCatch(marker_primers(gate_marker(candidate)), error = function(e) character(0))
  }
  p <- unname(p[!is.na(p) & nzchar(p)])
  p
}

gate_amplicon_ranges <- function(m) {
  if (!is.null(m$assays) && length(m$assays)) {
    return(unlist(lapply(m$assays, gate_amplicon_ranges), recursive = FALSE))
  }
  if (!is.null(m$amplicon) && all(c("start", "end") %in% names(m$amplicon))) {
    return(list(c(as.numeric(m$amplicon$start[[1L]]), as.numeric(m$amplicon$end[[1L]]))))
  }
  if (!is.null(m$amplification) && all(c("start", "end") %in% names(m$amplification))) {
    return(list(c(
      as.numeric(m$amplification$start[[1L]]), as.numeric(m$amplification$end[[1L]])
    )))
  }
  assay_geometry <- !is.null(m$assay) && nrow(m$assay) &&
    all(c("as_start", "as_end", "com_start", "com_end") %in% names(m$assay))
  if (assay_geometry) {
    a <- m$assay[1L, ]
    starts <- c(a$as_start, a$as_end, a$com_start, a$com_end)
    if (!anyNA(starts)) {
      return(list(c(min(a$as_start, a$com_start), max(a$as_end, a$com_end))))
    }
  }
  if (!is.null(m$primers) && all(c("start", "end") %in% names(m$primers))) {
    return(list(c(as.numeric(m$primers$start[[1L]]), as.numeric(m$primers$end[[1L]]))))
  }
  list()
}

gate_products <- function(m) {
  if (!is.null(m$assays) && length(m$assays)) {
    return(unlist(lapply(m$assays, gate_products), use.names = FALSE))
  }
  val <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    if (!length(x) || anyNA(x)) NA_real_ else x[[1L]]
  }
  if (!is.null(m$assay) && "amplicon" %in% names(m$assay)) {
    return(val(m$assay$amplicon))
  }
  if (!is.null(m$amplicon) && "product" %in% names(m$amplicon)) {
    return(val(m$amplicon$product))
  }
  if (!is.null(m$amplicon) && all(c("start", "end") %in% names(m$amplicon))) {
    return(val(m$amplicon$end) - val(m$amplicon$start) + 1)
  }
  if (!is.null(m$outer) && !is.null(m$outer$product)) {
    return(val(m$outer$product))
  }
  if (!is.null(m$amplification) && !is.null(m$amplification$product)) {
    return(val(m$amplification$product))
  }
  if (!is.null(m$primers) && !is.null(m$primers$product)) {
    return(val(m$primers$product))
  }
  if (!is.null(m$amplification) && all(c("start", "end") %in% names(m$amplification))) {
    return(val(m$amplification$end) - val(m$amplification$start) + 1)
  }
  if (!is.null(m$primers) && all(c("start", "end") %in% names(m$primers))) {
    return(val(m$primers$end) - val(m$primers$start) + 1)
  }
  NA_real_
}

gate_target_inside <- function(m) {
  if (!is.null(m$assays) && length(m$assays)) {
    return(all(vapply(m$assays, function(a) isTRUE(gate_target_inside(a)), logical(1))))
  }
  ranges <- gate_amplicon_ranges(m)
  snp <- m$snp
  if (!length(ranges) || is.null(snp) || !nrow(snp) || is.null(snp$pos)) {
    return(marker_gate_unknown("marker$amplicon / marker$snp"))
  }
  pos <- as.numeric(snp$pos[[1L]])
  if (!is.finite(pos)) {
    return(marker_gate_unknown("marker$snp$pos"))
  }
  all(vapply(ranges, function(r) pos >= r[[1L]] && pos <= r[[2L]], logical(1)))
}

gate_selection_verdict <- function(m, stem) {
  sel <- m$selection
  if (is.null(sel)) {
    return(marker_gate_unknown("marker$selection"))
  }
  bad <- c(sel$violated %||% character(0), sel$relaxed %||% character(0))
  if (any(grepl(stem, bad, fixed = TRUE))) "fail" else "pass"
}

gate_dimer_ok <- function(m) {
  compat <- m$compatibility
  if (is.null(compat) || !"pass" %in% names(compat)) {
    return(marker_gate_unknown("marker$compatibility"))
  }
  cross <- compat[compat$kind == "cross", , drop = FALSE]
  if (!nrow(cross)) {
    return(marker_gate_unknown("marker$compatibility[cross]"))
  }
  if (anyNA(cross$pass)) marker_gate_unknown("marker$compatibility$pass") else all(cross$pass)
}

gate_complement <- function(base) {
  iupac_complement(base)
}

gate_base_equals_allele <- function(primer, allele, strand = "+") {
  if (is.null(primer) || is.null(allele) || !nzchar(primer) || !nzchar(allele)) {
    return(marker_gate_unknown("primer / allele"))
  }
  terminal <- toupper(substr(primer, nchar(primer), nchar(primer)))
  want <- toupper(allele)
  if (identical(strand, "-")) want <- toupper(gate_complement(want))
  identical(terminal, want)
}

# the base at `offset` from the 3' end (0 = terminal)
gate_base_at_offset <- function(primer, offset) {
  if (is.null(primer) || !nzchar(primer)) {
    return(marker_gate_unknown("primer"))
  }
  i <- nchar(primer) - as.integer(offset)
  if (i < 1L) {
    return(marker_gate_unknown("primer length"))
  }
  toupper(substr(primer, i, i))
}

# ---------------------------------------------------------------------------
#  shared gates: every scheme, cheapest first
# ---------------------------------------------------------------------------

gate_shared <- function() {
  list(
    marker_gate("dna_alphabet", 0, function(candidate) {
      p <- gate_primers(candidate)
      if (!length(p)) {
        return(marker_gate_unknown("primers"))
      }
      if (all(grepl("^[ACGT]+$", toupper(p)))) TRUE else FALSE
    }, title = "primer alphabet is ACGT (no N)"),
    marker_gate("primer_length", 1, function(candidate) {
      p <- gate_primers(candidate)
      if (!length(p)) {
        return(marker_gate_unknown("primers"))
      }
      all(nchar(p) >= 12L)
    }, title = "primer length >= 12 nt"),
    marker_gate("target_in_amplicon", 2, function(candidate) {
      gate_target_inside(gate_marker(candidate))
    }, title = "target inside the amplicon"),
    marker_gate("amplicon_window", 3, function(candidate) {
      m <- gate_marker(candidate)
      products <- gate_products(m)
      if (!length(products) || anyNA(products)) {
        return(marker_gate_unknown("marker$amplicon product"))
      }
      win <- marker_amplicon_window(marker_scheme(gate_scheme(candidate))$family)
      all(products >= win[[1L]] & products <= win[[2L]])
    }, title = "amplicon inside the scheme's readout window")
  )
}

# ---------------------------------------------------------------------------
#  chemistry gates
# ---------------------------------------------------------------------------

gate_kasp <- function() {
  allele_bases <- function(candidate) {
    m <- gate_marker(candidate)
    a <- m$assay
    if (is.null(a) || !nrow(a) || !all(c("as_ref", "as_alt") %in% names(a))) {
      return(NULL)
    }
    # judge the SHIPPED oligo of the chosen pairing row.  Rebuilding the
    # template-matched primer from m$template/m$snp (the old body did) makes the
    # primer and the expected allele the same two fields, so the gate can never
    # fail while a template is present - a tautology, not a gate.
    a <- a[1L, , drop = FALSE]
    offset <- m$as_variant_offset %||% 0L
    if (!is_whole_number(offset, min = 0L)) {
      abort_msg("`as_variant_offset` must be one non-negative whole number.")
    }
    offset <- as.integer(offset)
    minus <- identical(as.character(a$strand[[1L]]), "-")
    expected <- toupper(as.character(c(m$snp$ref[[1L]], m$snp$alt[[1L]])))
    if (minus) {
      expected <- vapply(
        expected,
        function(b) as.character(Biostrings::complement(Biostrings::DNAString(b))),
        character(1)
      )
    }
    shipped <- vapply(
      c(as.character(a$as_ref[[1L]]), as.character(a$as_alt[[1L]])),
      gate_base_at_offset, character(1), offset
    )
    # a deliberate 3' stabilising mismatch is a declared field of the row, not a
    # silent excuse: when it sits at the variant offset the shipped base is the
    # declared stability base
    declared <- rep(NA_character_, 2L)
    if (all(c("stab_at", "stab_base") %in% names(a)) && !is.na(a$stab_at[[1L]])) {
      stab_at <- a$stab_at[[1L]]
      if (is_whole_number(stab_at, min = 0L) && as.integer(stab_at) == offset) {
        declared[] <- toupper(as.character(a$stab_base[[1L]]))
      }
    }
    list(shipped = shipped, expected = expected, declared = declared, offset = offset)
  }
  list(
    marker_gate("kasp_3p_allele", 4, function(candidate) {
      b <- allele_bases(candidate)
      if (is.null(b)) {
        return(marker_gate_unknown("marker$assay$as_ref / as_alt"))
      }
      ok <- b$shipped == b$expected |
        (!is.na(b$declared) & b$shipped == b$declared)
      if (all(ok)) {
        return(TRUE)
      }
      i <- which(!ok)[[1L]]
      gettextf(
        "fail: shipped %s at offset %d, expected %s%s",
        b$shipped[[i]], b$offset, b$expected[[i]],
        if (is.na(b$declared[[i]])) {
          ""
        } else {
          gettextf(" (or the declared stability base %s)", b$declared[[i]])
        }
      )
    }, stage = "as", title = "AS 3' base equals the allele"),
    marker_gate("kasp_snp_offset", 5, function(candidate) {
      off <- gate_marker(candidate)$as_variant_offset
      if (is.null(off)) {
        return(marker_gate_unknown("marker$as_variant_offset"))
      }
      identical(as.integer(off), 0L)
    }, stage = "as", title = "SNP at AS 3' offset 0"),
    marker_gate("kasp_3p_window", 6, function(candidate) {
      a <- gate_marker(candidate)$assay
      if (is.null(a) || !nrow(a)) {
        return(marker_gate_unknown("marker$assay"))
      }
      # the chosen pairing is row 1 (the table is ranked best-first); judge that
      # row, not the whole candidate table
      a <- a[1L, , drop = FALSE]
      # an observed dropout is the evidence grade_assay_pairs() gated on; the raw
      # variant count is NA when the design had no variant table to count
      if ("as_dropout" %in% names(a) && !is.na(a$as_dropout)) {
        tol <- KASP_LIMITS$footprint_dropout %||% 0.05
        return(a$as_dropout <= tol)
      }
      n <- a$as_n_3p
      if (is.null(n) || !length(n) || is.na(n[[1L]])) {
        return(marker_gate_unknown("marker$assay$as_n_3p"))
      }
      n[[1L]] == 0L
    }, stage = "as", title = "no other variant within 3 nt of the 3' end"),
    marker_gate("kasp_tm_competition", 7, function(candidate) {
      th <- gate_marker(candidate)$thermo
      if (is.null(th) || !all(c("name", "tm") %in% names(th))) {
        return(marker_gate_unknown("marker$thermo$tm"))
      }
      tm <- stats::setNames(as.numeric(th$tm), th$name)
      if (!all(c("AS_ref", "AS_alt") %in% names(tm)) || anyNA(tm[c("AS_ref", "AS_alt")])) {
        return(marker_gate_unknown("marker$thermo$tm[AS_ref/AS_alt]"))
      }
      abs(tm[["AS_ref"]] - tm[["AS_alt"]]) <= GATE_TM_COMPETITION
    }, stage = "as", title = "|Tm(REF arm) - Tm(ALT arm)| <= the competition window")
  )
}

gate_asq <- function() {
  list(
    marker_gate("asq_allele_base", 4, function(candidate) {
      m <- gate_marker(candidate)
      a <- m$assay
      if (is.null(a) || !nrow(a) || !all(c("as_ref", "as_alt") %in% names(a))) {
        return(marker_gate_unknown("marker$assay$as_ref / as_alt"))
      }
      off <- m$as_variant_offset %||% 1L
      identical(gate_base_at_offset(a$as_ref[[1L]], off), toupper(m$snp$ref[[1L]])) &&
        identical(gate_base_at_offset(a$as_alt[[1L]], off), toupper(m$snp$alt[[1L]]))
    }, stage = "as", title = "variant-position base equals the allele"),
    marker_gate("asq_extension_base", 5, function(candidate) {
      m <- gate_marker(candidate)
      t <- m$template
      a <- m$assay
      if (is.null(t) || is.null(t$seq) || is.null(t$snp_i) || is.null(a)) {
        return(marker_gate_unknown("marker$template$seq / marker$template$snp_i"))
      }
      i <- as.integer(t$snp_i) + 1L
      seq <- as.character(t$seq)[[1L]]
      if (i > nchar(seq)) {
        return(marker_gate_unknown("marker$template$seq base 3' of the variant"))
      }
      want <- toupper(substr(seq, i, i))
      if (identical(as.character(a$strand[[1L]]), "-")) want <- toupper(gate_complement(want))
      want %in% c("A", "C", "G", "T") &&
        identical(gate_base_at_offset(a$as_ref[[1L]], 0L), want) &&
        identical(gate_base_at_offset(a$as_alt[[1L]], 0L), want)
    }, stage = "as", title = "extension 3' base is the template base")
  )
}

gate_caps <- function() {
  limits <- caps_limits()
  list(
    marker_gate("caps_site", 4, function(candidate) {
      m <- gate_marker(candidate)
      if (!is.null(m$enzyme) || isTRUE(m$dcaps)) {
        return(TRUE)
      }
      if (!is.null(m$site) && nrow(m$site)) {
        return(TRUE)
      }
      marker_gate_unknown("marker$enzyme / marker$site / marker$dcaps")
    }, stage = "caps", title = "restriction site present (or introduced by dCAPS)"),
    marker_gate("caps_site_count", 5, function(candidate) {
      site <- gate_marker(candidate)$site
      if (is.null(site) || !"start" %in% names(site)) {
        return(marker_gate_unknown("marker$site"))
      }
      nrow(site) == 1L
    }, stage = "caps", title = "one expected restriction site in the amplicon"),
    marker_gate("caps_fragment_delta", 6, function(candidate) {
      m <- gate_marker(candidate)
      gap <- m$gap
      if (is.null(gap)) {
        fr <- m$fragments_ref
        fa <- m$fragments_alt
        if (is.null(fr) || is.null(fa)) {
          return(marker_gate_unknown("marker$gap / fragments"))
        }
        gap <- min(abs(outer(unlist(fr), unlist(fa), "-")))
      }
      is.finite(gap) && gap >= limits$band_gap
    }, stage = "caps", title = "fragment-size difference >= gel resolution"),
    marker_gate("caps_primer_clean", 7, function(candidate) {
      m <- gate_marker(candidate)
      site <- m$site
      p <- m$primers
      if (is.null(site) || is.null(p) || is.null(p$start) || is.null(p$end)) {
        return(marker_gate_unknown("marker$site / marker$primers$start"))
      }
      fwd <- c(p$start, p$start + nchar(p$forward) - 1L)
      rev <- c(p$end - nchar(p$reverse) + 1L, p$end)
      hit <- function(r) any(site$start <= r[[2L]] & site$end >= r[[1L]])
      !hit(fwd) && !hit(rev)
    }, stage = "caps", title = "no restriction site inside a primer footprint")
  )
}

gate_arms <- function() {
  list(
    marker_gate("arms_opposite_strands", 4, function(candidate) {
      inner <- gate_marker(candidate)$inner
      if (is.null(inner) || is.null(inner$ref$strand) || is.null(inner$alt$strand)) {
        return(marker_gate_unknown("marker$inner$ref$strand / alt$strand"))
      }
      !identical(inner$ref$strand, inner$alt$strand)
    }, stage = "arms", title = "inner primers on opposite strands"),
    marker_gate("arms_inner_3p", 5, function(candidate) {
      m <- gate_marker(candidate)
      inner <- m$inner
      if (is.null(inner) || is.null(m$snp)) {
        return(marker_gate_unknown("marker$inner / marker$snp"))
      }
      gate_base_equals_allele(inner$ref$primer, m$snp$ref[[1L]], inner$ref$strand %||% "+") &&
        gate_base_equals_allele(inner$alt$primer, m$snp$alt[[1L]], inner$alt$strand %||% "-")
    }, stage = "arms", title = "each inner 3' base equals its allele"),
    marker_gate("arms_band_delta", 6, function(candidate) {
      bands <- gate_marker(candidate)$bands
      if (is.null(bands) || !all(c("band", "size") %in% names(bands))) {
        return(marker_gate_unknown("marker$bands"))
      }
      ref <- bands$size[bands$band == "REF"]
      alt <- bands$size[bands$band == "ALT"]
      if (!length(ref) || !length(alt)) {
        return(marker_gate_unknown("marker$bands[REF/ALT]"))
      }
      abs(ref[[1L]] - alt[[1L]]) >= KASP_ARMS_WINDOW$band_gap
    }, stage = "arms", title = "band-size difference >= gel resolution"),
    marker_gate("arms_outer_flanks", 7, function(candidate) {
      m <- gate_marker(candidate)
      outer <- m$outer
      inner <- m$inner
      if (is.null(outer) || is.null(inner) || is.null(outer$start) || is.null(outer$end)) {
        return(marker_gate_unknown("marker$outer / marker$inner"))
      }
      inner_lo <- min(inner$ref$start, inner$alt$start)
      inner_hi <- max(inner$ref$end, inner$alt$end)
      outer$start <= inner_lo && outer$end >= inner_hi
    }, stage = "arms", title = "outer pair flanks both inner primers")
  )
}

gate_hrm <- function() {
  list(
    marker_gate("hrm_amplicon_melt", 4, function(candidate) {
      products <- gate_products(gate_marker(candidate))
      win <- marker_amplicon_window("hrm")
      if (!length(products) || anyNA(products)) {
        return(marker_gate_unknown("marker$primers$product"))
      }
      all(products >= win[[1L]] & products <= win[[2L]])
    }, stage = "hrm", title = "amplicon length within melt resolution"),
    marker_gate("hrm_dtm", 5, function(candidate) {
      m <- gate_marker(candidate)
      if (is.null(m$snp)) {
        return(marker_gate_unknown("marker$snp"))
      }
      product <- gate_products(m)
      product <- if (length(product) && !anyNA(product)) product[[1L]] else NA_real_
      r <- hrm_resolvability(
        m$snp$ref[[1L]], m$snp$alt[[1L]],
        product = product
      )
      if (identical(r$status, "unknown")) {
        return(marker_gate_unknown("a measured homozygote dTm for this bimorphism"))
      }
      r$status %in% c("resolvable", "marginal")
    }, stage = "hrm", title = "homozygote amplicon dTm above the instrument floor")
  )
}

gate_castpcr <- function() {
  list(
    marker_gate("castpcr_mutant_3p", 4, function(candidate) {
      m <- gate_marker(candidate)
      p <- m$primers
      if (is.null(p) || is.null(p$as_primer) || is.null(m$snp)) {
        return(marker_gate_unknown("marker$primers$as_primer / marker$snp"))
      }
      strand <- if (identical(p$as_role %||% "forward", "reverse")) "-" else "+"
      gate_base_equals_allele(p$as_primer, m$snp$alt[[1L]], strand)
    }, stage = "castpcr", title = "mutant-specific 3' base equals the ALT allele"),
    marker_gate("castpcr_blocker_wt", 5, function(candidate) {
      b <- gate_marker(candidate)$blocker
      if (is.null(b) || is.null(b$allele) || is.null(b$sequence)) {
        return(marker_gate_unknown("marker$blocker$allele / sequence"))
      }
      identical(toupper(as.character(b$allele)[[1L]]), "WT") && nzchar(b$sequence)
    }, stage = "castpcr", title = "blocker covers the wild-type allele")
  )
}

gate_crispr <- function() {
  list(
    marker_gate("crispr_pam", 4, function(candidate) {
      m <- gate_marker(candidate)
      pam <- m$pam
      pfs <- m$pfs
      if ((is.null(pam) || is.na(pam)) && (is.null(pfs) || is.na(pfs))) {
        return(marker_gate_unknown("marker$pam / marker$pfs"))
      }
      if (!is.null(pam) && !is.na(pam)) nzchar(pam) && nchar(pam) == 3L else nzchar(pfs)
    }, stage = "crispr", title = "PAM adjacent to the spacer"),
    marker_gate("crispr_polyt", 5, function(candidate) {
      guide <- gate_marker(candidate)$guide
      if (is.null(guide) || !nzchar(guide)) {
        return(marker_gate_unknown("marker$guide"))
      }
      !grepl("TTTT", toupper(guide), fixed = TRUE)
    }, stage = "crispr", title = "no polyT >= 4 in the guide (U6)"),
    marker_gate("crispr_seed_offtarget", 6, function(candidate) {
      n <- gate_marker(candidate)$off_target
      if (is.null(n) || !length(n) || is.na(n[[1L]])) {
        return(marker_gate_unknown("marker$off_target"))
      }
      as.numeric(n[[1L]]) <= 0
    }, stage = "crispr", title = "no seed off-target at 0-1 mismatch")
  )
}

gate_probe <- function(stage) {
  probes <- function(candidate) {
    p <- gate_marker(candidate)$probes
    if (is.null(p) || !nrow(p) || !"probe" %in% names(p)) {
      return(NULL)
    }
    p
  }
  list(
    marker_gate(paste0(stage, "_probe_overlap"), 4, function(candidate) {
      m <- gate_marker(candidate)
      p <- probes(candidate)
      if (is.null(p) || is.null(m$snp)) {
        return(marker_gate_unknown("marker$probes / marker$snp"))
      }
      if (all(c("start", "end") %in% names(p))) {
        return(any(p$start <= m$snp$pos[[1L]] & p$end >= m$snp$pos[[1L]]))
      }
      nzchar(p$probe[[1L]]) && grepl(toupper(m$snp$ref[[1L]]), toupper(p$probe[[1L]]), fixed = TRUE)
    }, stage = stage, title = "allelic probe overlaps the variant"),
    marker_gate(paste0(stage, "_probe_5p_g"), 5, function(candidate) {
      p <- probes(candidate)
      if (is.null(p)) {
        return(marker_gate_unknown("marker$probes$probe"))
      }
      all(substr(toupper(p$probe), 1L, 1L) != "G")
    }, stage = stage, title = "probe 5' base is not G"),
    marker_gate(paste0(stage, "_probe_g_run"), 6, function(candidate) {
      p <- probes(candidate)
      if (is.null(p)) {
        return(marker_gate_unknown("marker$probes$probe"))
      }
      !any(grepl("GGGGG", toupper(p$probe), fixed = TRUE))
    }, stage = stage, title = "no >4 G run in the probe")
  )
}

gate_indel_size <- function() {
  list(
    marker_gate("indel_delta", 4, function(candidate) {
      gap <- gate_marker(candidate)$gap
      if (is.null(gap) || !length(gap) || is.na(gap[[1L]])) {
        return(marker_gate_unknown("marker$gap"))
      }
      as.numeric(gap[[1L]]) >= KASP_INDEL_SIZE_LIMITS$min_gap
    }, stage = "indel_size", title = "length difference >= resolution"),
    marker_gate("indel_unique_flanks", 5, function(candidate) {
      gate_selection_verdict(gate_marker(candidate), "gate_indel_size_unique")
    }, stage = "indel_size", title = "unique flanks"),
    marker_gate("indel_product_ceiling", 6, function(candidate) {
      products <- gate_products(gate_marker(candidate))
      win <- KASP_INDEL_SIZE_LIMITS$amplicon
      if (!length(products) || anyNA(products)) {
        return(marker_gate_unknown("marker$amplicon product"))
      }
      all(products >= win[[1L]] & products <= win[[2L]])
    }, stage = "indel_size", title = "product inside the stated size ceiling")
  )
}

gate_lamp <- function() {
  list(
    marker_gate("lamp_regions", 4, function(candidate) {
      m <- gate_marker(candidate)
      need <- c("F3", "B3", "FIP", "BIP")
      if (is.null(m$primers) || !all(need %in% names(m$primers))) {
        return(marker_gate_unknown("marker$primers[F3/B3/FIP/BIP]"))
      }
      arms <- m$lamp_arms
      if (is.null(arms) || is.null(arms$FIP$arm5) || is.null(arms$FIP$arm3)) {
        return(marker_gate_unknown("marker$lamp_arms"))
      }
      all(nzchar(unlist(m$primers[need], use.names = FALSE))) &&
        arms$FIP$arm5[[1L]] < arms$FIP$arm3[[1L]]
    }, stage = "lamp", title = "six regions in order and orientation"),
    marker_gate("lamp_distances", 5, function(candidate) {
      geo <- gate_marker(candidate)$geometry
      if (is.null(geo) || is.null(geo$ok)) {
        return(marker_gate_unknown("marker$geometry$ok"))
      }
      isTRUE(geo$ok)
    }, stage = "lamp", title = "inter-region distances inside empirical windows"),
    marker_gate("lamp_cross_dimer", 6, function(candidate) {
      gate_dimer_ok(gate_marker(candidate))
    }, stage = "lamp", title = "no cross-dimer among the set's primers")
  )
}

gate_rpa <- function() {
  list(
    marker_gate("rpa_length", 4, function(candidate) {
      m <- gate_marker(candidate)
      p <- m$primers
      seqs <- if (!is.null(p)) c(p$forward, p$reverse) else character(0)
      seqs <- seqs[!is.na(seqs) & nzchar(seqs)]
      if (!length(seqs)) {
        return(marker_gate_unknown("marker$primers$forward / reverse"))
      }
      all(nchar(seqs) >= min(RPA_PRIMER_LEN) & nchar(seqs) <= max(RPA_PRIMER_LEN))
    }, stage = "rpa", title = "primer length 30-35 nt"),
    marker_gate("rpa_homopolymer", 5, function(candidate) {
      m <- gate_marker(candidate)
      p <- m$primers
      seqs <- if (!is.null(p)) c(p$forward, p$reverse) else character(0)
      seqs <- seqs[!is.na(seqs) & nzchar(seqs)]
      if (!length(seqs)) {
        return(marker_gate_unknown("marker$primers$forward / reverse"))
      }
      all(vapply(seqs, longest_run, numeric(1)) <= 5)
    }, stage = "rpa", title = "no long homopolymer")
  )
}

gate_sanger <- function() {
  list(
    marker_gate("sanger_read_distance", 4, function(candidate) {
      m <- gate_marker(candidate)
      usable <- m$seq_primers$usable
      if (is.null(usable)) {
        return(marker_gate_unknown("marker$seq_primers$usable"))
      }
      all(as.logical(usable))
    }, stage = "sanger", title = "primer-to-target distance <= read length"),
    marker_gate("sanger_unique_site", 5, function(candidate) {
      gate_selection_verdict(gate_marker(candidate), "gate_sanger_unique")
    }, stage = "sanger", title = "unique priming site")
  )
}

gate_snapshot <- function() {
  list(
    marker_gate("snapshot_adjacent", 4, function(candidate) {
      m <- gate_marker(candidate)
      ext <- m$extension
      if (is.null(ext) || is.null(m$snp) || is.null(ext$strand)) {
        return(marker_gate_unknown("marker$extension / marker$snp"))
      }
      pos <- m$snp$pos[[1L]]
      if (identical(ext$strand, "+")) ext$end == pos - 1L else ext$start == pos + 1L
    }, stage = "snapshot", title = "probe 3' base directly adjacent to the SNP")
  )
}

gate_ssr <- function() {
  list(
    marker_gate("ssr_motif", 4, function(candidate) {
      rep <- gate_marker(candidate)[["repeat"]]
      if (is.null(rep) || is.null(rep$copies)) {
        return(marker_gate_unknown("marker$repeat$copies"))
      }
      as.integer(rep$copies[[1L]]) >= KASP_SSR_LIMITS$min_copies
    }, stage = "ssr", title = "motif present with >= n repeats"),
    marker_gate("ssr_unique_flanks", 5, function(candidate) {
      gate_selection_verdict(gate_marker(candidate), "gate_ssr_unique")
    }, stage = "ssr", title = "unique flanks"),
    marker_gate("ssr_product_detection", 6, function(candidate) {
      products <- gate_products(gate_marker(candidate))
      win <- KASP_SSR_LIMITS$amplicon
      if (!length(products) || anyNA(products)) {
        return(marker_gate_unknown("marker$amplicon product"))
      }
      all(products >= win[[1L]] & products <= win[[2L]])
    }, stage = "ssr", title = "product within detection")
  )
}

gate_duplex <- function() {
  list(
    marker_gate("duplex_distinct", 4, function(candidate) {
      m <- gate_marker(candidate)
      if (is.null(m$assays) || length(m$assays) < 2L) {
        return(marker_gate_unknown("marker$assays"))
      }
      products <- gate_products(m)
      channels <- m$readout
      sizes_distinct <- length(products) == length(m$assays) &&
        !anyNA(products) && length(unique(products)) == length(products)
      channels_distinct <- !is.null(channels) && length(unique(channels)) == length(channels)
      sizes_distinct || isTRUE(channels_distinct)
    }, stage = "duplex", title = "distinct amplicon sizes or channels"),
    marker_gate("duplex_cross_dimer", 5, function(candidate) {
      gate_dimer_ok(gate_marker(candidate))
    }, stage = "duplex", title = "no cross-dimer between cassettes")
  )
}

#' The gates a scheme registers, cheapest-first by cost
#'
#' Every scheme gets the shared alphabet / length / target / amplicon gates.  A
#' chemistry adds only the predicates its own design can judge.  A predicate
#' that cannot read a field returns [marker_gate_unknown()] with the field named;
#' it never passes.
#' @param scheme a scheme id.
#' @return a list of `marker_gate` records.
#' @keywords internal
#' @noRd
marker_scheme_gates <- function(scheme) {
  scheme <- resolve_scheme(as.character(scheme)[[1L]])$scheme
  base <- scheme_base(scheme)
  own <- switch(base,
    caps = gate_caps(),
    hrm = gate_hrm(),
    arms = gate_arms(),
    kasp = gate_kasp(),
    asq = gate_asq(),
    castpcr = gate_castpcr(),
    crispr = gate_crispr(),
    dpcr = gate_probe("dpcr"),
    taqman = gate_probe("taqman"),
    indel_size = gate_indel_size(),
    lamp = gate_lamp(),
    rpa = gate_rpa(),
    sanger = gate_sanger(),
    snapshot = gate_snapshot(),
    ssr = gate_ssr(),
    duplex = gate_duplex(),
    NULL
  )
  registered <- gate_registry_state$extra[[scheme]] %||% list()
  c(gate_shared(), own, registered)
}

#' The marker's scheme, as the gate registry reads it
#' @keywords internal
#' @noRd
marker_gate_scheme <- function(marker) {
  s <- marker$scheme %||% class(marker)[[1L]]
  sub("^marker_", "", as.character(s)[[1L]])
}
