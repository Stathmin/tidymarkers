# =============================================================================
#  marker_select.R  --  choosing among candidate assays: gate the grave, score the minor
# =============================================================================
#  A mature KASP designer is not a weighted sum.  Some flaws are fatal (a known
#  variant under a primer, an allele that cannot be told apart), others are just
#  costly.  So candidates are:
#
#    1. filtered by *hard gates* (the grave sins - any failure rejects);
#    2. ranked *lexicographically* on tier margins, i.e. the distance to the
#       threshold, tier by tier (a tier aggregates its dimensions by the
#       bottleneck, `min`, not the mean: an assay is as good as its weakest part).
#
#  When nothing clears the gates we relax them one at a time - least grave first
#  - and return the least-bad candidate with a warning per violated gate.  The
#  designer makes the trade-off; we never hide it.
# =============================================================================

# ---- the two declared orders (C6) -------------------------------------------
# Every selection stage declares *two* orders, and they are not the same thing:
#   * the GATE order - the order the stage lists its gates, grave / cheap first
#     (a fatal flaw is reported before an expensive one).  It is the order of
#     the stage's `KASP_GATES_*` vector.  The selector ANDs every gate on the
#     same candidate set (see select_with_ladder()), so this order is how the
#     gates are *shown*, not a short-circuit;
#   * the RELAXATION order - the order the ladder lowers the *soft* gates when
#     nothing clears them, LEAST grave first (the mildest trade-off is tried
#     before a worse one).  It is the order of the stage's `KASP_RELAX_*` vector.
# Both are declared by the constants below, and the text export labels both per
# stage ("all applied to the same candidates (AND)" / "least grave first").

# Which gates may be *somewhat* relaxed, least grave first.  Gates absent here
# are hard limits set by the assay's chemistry / KASP literature and are never
# lowered (a lone variant in the AS 3' window, or no allele discrimination, makes
# the assay meaningless).  NB: a *linked* variant in the AS 3' window is not such
# a violation - it rides with the ALT haplotype and is baked into the ALT primer,
# so the window count excludes it (see assemble_kasp_assay(linked=)).
KASP_RELAX_PAIR <- c("gate_amplicon", "gate_structure", "gate_tm", "gate_com_footprint")
# Least grave first.  A footprint variant (another catalogued variant *somewhere*
# under the AS primer) costs at most a fraction of the templates, so it is the
# mildest trade-off; a 6 bp self-complementary run is a small quality dip (the
# pool check still enforces 5 bp when the AS is multiplexed), so it goes next; a
# G:T / A:C *wobble* at the 3' base is the manual's worst mismatch (README
# section 3: "G:T and C:A are the most stable and give the worst
# discrimination"), so it is the graver of the three and is relaxed LAST.
KASP_RELAX_AS <- c("gate_as_footprint", "gate_as_selfcomp", "gate_wobble")

# The gate set, grave / cheap first: the AS stage decides
# discrimination and the 3' window (they are fixed by the AS placement), so the
# pair stage only gates what varies across COM placements - structure, Tm,
# amplicon and the COM footprint.  Re-gating the AS's constants here would be
# vacuous.
KASP_GATES_PAIR <- c("gate_structure", "gate_tm", "gate_amplicon", "gate_com_footprint")
KASP_GATES_AS <- c(
  "gate_discrimination", "gate_wobble", "gate_as_selfcomp",
  "gate_as_footprint", "gate_as_window"
)

# How far a gate's margin bar may be lowered (floor, in margin units: >= 0 passes
# at the original threshold).  A floor of 0 = hard (never relaxed); a negative
# floor bounds the relaxation (never -Inf).  gate_com_footprint's floor depends on
# the limits/backend, so it is filled in by grade_assay_pairs().
KASP_GATE_FLOOR_AS <- c(
  gate_discrimination = 0, gate_wobble = -1, gate_as_selfcomp = -1,
  gate_as_footprint = -1, gate_as_window = 0
)
KASP_GATE_FLOOR_PAIR <- c(
  gate_discrimination = 0, gate_structure = -3, gate_tm = -2,
  gate_amplicon = -20, gate_com_footprint = 0, gate_as_window = 0
)

# The lexicographic tiers and their tie-breakers, named (label = meaning).  The
# grade_*() functions and the decision graph both read these, so adding a tier or
# changing the order shows up in the picture.
KASP_TIERS_PAIR <- c(
  tier0 = "multiplex screen (AS + COM self/cross run)",
  tier1 = "structure (hairpin / homodimer)", tier2 = "Tm (COM vs AS / target)",
  tier3 = "amplicon length", tier4 = "footprint load",
  tier5 = "COM 3' end weakness"
)
# Tie-breakers are CONTENT keys only (a margin or a design attribute), never an
# absolute genomic coordinate: a coordinate would make the ranking depend on the
# input frame, so the same locus neighbourhood supplied at a different position
# could pick a different primer.  `as_start` / `com_start` were the last key of
# each set and were dropped for that reason.  The `dplyr::arrange` underneath is
# stable and the seeded screen is content-based, so the ranking stays
# deterministic without them.
KASP_TIES_PAIR <- c("run", "ssr")
KASP_TIERS_AS <- c(
  tier0 = "self-complementarity (AS pair)", tier1 = "discrimination",
  tier2 = "Tm", tier3 = "3' end weakness", tier4 = "footprint load"
)
KASP_TIES_AS <- c("seed_hits", "as_length")

# The duplex / ASQ / CAPS / ARMS / HRM stage constants live with their scheme
# (R/marker_duplex.R, R/marker_asq.R, R/marker_caps.R, R/marker_arms.R, R/marker_hrm.R),
# so a scheme agent edits one file: its stage, its labels and its designer.
# marker_decision_stages() / marker_criteria() read the globals from the namespace.

# Human-readable name for each gate, used in the relaxation warning and the
# decision graph.  Each scheme's own entries follow this KASP-core block (see
# `KASP_GATE_LABEL_*`); the concatenation below keeps one lookup for the
# registry, the text export and the tree.
KASP_GATE_LABEL <- c(
  gate_discrimination = "allele discrimination below min_disc",
  gate_structure = "strong COM hairpin / homodimer",
  gate_tm = "COM Tm below the AS Tm",
  gate_amplicon = "amplicon outside the accepted length window",
  gate_com_footprint = "known variant under the COM footprint",
  gate_as_window = "known variant in the AS 3' window",
  gate_wobble = "wobble (G:T / A:C) mismatch at the 3' base",
  gate_as_selfcomp = "AS primer self-complementary run above limit",
  gate_as_footprint = "AS footprint dropout above tolerance",
  KASP_GATE_LABEL_DUPLEX, KASP_GATE_LABEL_ASQ, KASP_GATE_LABEL_CAPS,
  KASP_GATE_LABEL_ARMS, KASP_GATE_LABEL_HRM
)

# Short names for the decision graph (the warnings keep the full labels).  A
# gate that a stage decides on the same physical criterion an acceptance check
# reports is labelled for its *role* (the selection rule), so the graph never
# shows two nodes with one criterion's name (C1): "discrimination (gate)" is the
# selector's screen, while the check "discrimination" reports the winner.
KASP_GATE_SHORT <- c(
  gate_discrimination = "discrimination (gate)", gate_structure = "structure",
  gate_tm = "COM Tm >= AS Tm (gate)", gate_amplicon = "amplicon length",
  gate_com_footprint = "COM footprint", gate_as_window = "AS 3' window",
  gate_wobble = "wobble mismatch", gate_as_footprint = "AS footprint",
  gate_as_selfcomp = "AS self-complement",
  KASP_GATE_SHORT_DUPLEX, KASP_GATE_SHORT_ASQ, KASP_GATE_SHORT_CAPS,
  KASP_GATE_SHORT_ARMS, KASP_GATE_SHORT_HRM
)

# Human-readable relaxation floor per soft gate (for the graph and text export).
KASP_GATE_FLOOR_LABEL <- c(
  gate_amplicon = "widen window by 20 bp",
  gate_structure = "3 kcal/mol more stable",
  gate_tm = "allow COM 2 C below AS",
  gate_com_footprint = "dropout up to 2x tolerance",
  gate_wobble = "one weak G:T / A:C 3' mismatch",
  gate_as_selfcomp = "allow a 6 bp self-complementary run",
  gate_as_footprint = "dropout up to 2x tolerance",
  KASP_GATE_FLOOR_LABEL_DUPLEX, KASP_GATE_FLOOR_LABEL_CAPS,
  KASP_GATE_FLOOR_LABEL_ARMS, KASP_GATE_FLOOR_LABEL_HRM
)

# Why a gate is hard (never lowered).
KASP_GATE_HARD_LABEL <- c(
  gate_discrimination = "no allele discrimination = no assay",
  gate_as_window = "an unlinked variant in the AS 3' window destroys specificity",
  KASP_GATE_HARD_LABEL_DUPLEX, KASP_GATE_HARD_LABEL_ASQ,
  KASP_GATE_HARD_LABEL_CAPS, KASP_GATE_HARD_LABEL_ARMS, KASP_GATE_HARD_LABEL_HRM
)

# Human-readable limit for each gate (shown as the gate's detail in the tree and
# the text export).  Parameterised from KASP_LIMITS - never a `[lo, hi]`
# placeholder (C9) - and assembled from the schemes' own entries like the labels.
KASP_GATE_LIMIT <- c(
  gate_discrimination = "discrimination >= min_disc",
  gate_structure = "hairpin/homodimer dG (reaction T) >= limit",
  gate_tm = "COM Tm >= AS Tm",
  gate_amplicon = glue::glue("amplicon within [{KASP_LIMITS$amplicon[1L]}, {KASP_LIMITS$amplicon[2L]}] bp"),
  gate_com_footprint = "COM dropout <= tol",
  gate_as_window = "no unlinked variant in AS 3' window",
  gate_wobble = "no weak G:T / A:C 3' mismatch",
  gate_as_selfcomp = glue::glue(
    "self-complementary run <= {DUPLEX_MAX_SELFCOMP} bp"
  ),
  gate_as_footprint = "AS footprint dropout <= tol",
  KASP_GATE_LIMIT_DUPLEX, KASP_GATE_LIMIT_ASQ, caps_gate_limit(),
  KASP_GATE_LIMIT_ARMS, KASP_GATE_LIMIT_HRM
)

# ---- the soft gates think the acceptance checks read -----------------------
# A soft gate may be relaxed to its floor, and the winner the ladder then returns
# sits below the gate's *original* threshold.  The acceptance check that measures
# the same physical criterion must not then report that winner as a failure -
# otherwise "relaxed" and "accepted" contradict (C5).  This maps each soft gate
# to the check it decides; when the ladder lowered the gate for the winner,
# `marker_gate_relaxed_bar()` gives the bar the selection really judged against.
KASP_GATE_CHECK <- list(
  gate_amplicon = "amplicon length (bp)",
  gate_structure = c("worst hairpin dG37", "worst homodimer dG37"),
  gate_tm = "COM Tm >= AS Tm",
  gate_as_footprint = "AS footprint dropout",
  gate_com_footprint = "COM footprint dropout"
)

#' The acceptance bar a relaxed soft gate lowers its check to
#'
#' The floor of a soft gate bounds how far the ladder may relax it; the check
#' that measures the same criterion must read the *same* bound, or a relaxed
#' winner (which the selector deliberately accepted, with a warning) would be
#' reported as an acceptance failure (C5).  The floor is stored in the gate's
#' margin units, so this restates it in the check's units: a window, a lower
#' bound on a dG, a lower bound on a Tm difference, or a dropout tolerance.
#' @param label an acceptance-check label (see `KASP_GATE_CHECK`).
#' @param limits thresholds (see `KASP_LIMITS`).
#' @return `list(limit, test)`: the relaxed limit as text, and a predicate on the
#'   check's observed value.
#' @keywords internal
#' @noRd
marker_gate_relaxed_bar <- function(label, limits = KASP_LIMITS) {
  tol <- limits$footprint_dropout %||% 0.05
  drop <- -KASP_GATE_FLOOR_PAIR[["gate_structure"]]
  switch(label,
    "amplicon length (bp)" = {
      bp <- -KASP_GATE_FLOOR_PAIR[["gate_amplicon"]]
      lim <- c(limits$amplicon[1L] - bp, limits$amplicon[2L] + bp)
      list(
        limit = glue::glue("[{lim[1L]}, {lim[2L]}] (relaxed)"),
        test = function(obs) dplyr::between(obs, lim[1L], lim[2L])
      )
    },
    "COM Tm >= AS Tm" = {
      bar <- KASP_GATE_FLOOR_PAIR[["gate_tm"]] # the margin IS the Tm difference
      list(
        limit = glue::glue(">= {bar} (relaxed)"),
        test = function(obs) obs >= bar
      )
    },
    "worst hairpin dG37" = {
      bar <- limits$hairpin_dg - drop
      list(limit = glue::glue(">= {bar} (relaxed)"), test = function(obs) obs >= bar)
    },
    "worst homodimer dG37" = {
      bar <- limits$homodimer_dg - drop
      list(limit = glue::glue(">= {bar} (relaxed)"), test = function(obs) obs >= bar)
    },
    "AS footprint dropout" = list(
      limit = glue::glue("<= {2 * tol} (relaxed)"),
      test = function(obs) is.na(obs) || obs <= 2 * tol
    ),
    "COM footprint dropout" = list(
      limit = glue::glue("<= {2 * tol} (relaxed)"),
      test = function(obs) is.na(obs) || obs <= 2 * tol
    )
  )
}

#' Does a primer trio pass the panel multiplex screen?
#'
#' The same base-pair rule [primer_set_compatibility()] applies to a finished
#' assay (self run <= 5 bp, cross run < 6 bp), computed per row for the pair
#' stage.  `1L` marks a trio that passes it; `0L` one that does not, and also
#' covers a table without oligos.
#' @keywords internal
#' @noRd
trio_screen_clean <- function(as_ref, as_alt, com) {
  vapply(seq_along(as_ref), function(k) {
    p <- c(as_ref[k], as_alt[k], com[k])
    if (anyNA(p) || any(!nzchar(p))) {
      return(0L)
    }
    self <- vapply(p, function(x) duplex_selfcomp(x)$run, integer(1L))
    cross <- c(
      complementary_run(p[1L], p[2L]), complementary_run(p[1L], p[3L]),
      complementary_run(p[2L], p[3L])
    )
    as.integer(all(self <= DUPLEX_MAX_SELFCOMP) && all(cross < DUPLEX_MIN_CROSS_RUN))
  }, integer(1L))
}

#' Grade candidate AS x COM pairs: hard gates + tiered margins
#'
#' Turns the flat inputs into the two things the selection needs: boolean gate
#' columns (the grave sins) and numeric margins (how far *inside* its threshold a
#' dimension sits - the minor sins, comparable across dimensions).  Margins are
#' already aggregated per tier by the bottleneck (`pmin`), so a pairing is scored
#' by its weakest link.
#' @param assays one row per (AS, COM) pairing.
#' @param limits thresholds (see `KASP_LIMITS`).
#' @param as_tm_mean mean AS Tm of the chosen AS placement.
#' @return a list with `data` (graded tibble), `gates`, `tiers` and `ties`.
#' @keywords internal
#' @noRd
grade_assay_pairs <- function(assays, limits, as_tm_mean, com_tm_target = COM_TM_TARGET) {
  tol <- limits$footprint_dropout %||% 0.05
  # the COM primer's 3'-terminal dG37 (its 3'-end stability) is a design dimension
  # only when the designer computed it; a bare candidate table (unit tests) omits
  # it, and the tier then has no opinion rather than an error.
  if (!"com_dg_3p" %in% names(assays)) assays$com_dg_3p <- NA_real_
  use_drop <- "com_dropout" %in% names(assays) && any(!is.na(assays$com_dropout))
  # footprint load: expected dropout when DECIPHER is available, else the
  # weighted count (still weights-aware, just position-blind)
  foot <- if (use_drop) {
    as.numeric(assays$com_dropout)
  } else if ("w_var" %in% names(assays)) {
    as.numeric(assays$w_var)
  } else {
    as.numeric(assays$n_var)
  }
  gate_foot <- if (use_drop) {
    is.na(assays$com_dropout) | assays$com_dropout <= tol
  } else {
    assays$n_var == 0L
  }
  use_win_drop <- "as_dropout" %in% names(assays) && any(!is.na(assays$as_dropout))
  win_margin <- if (use_win_drop) -as.numeric(assays$as_dropout) else -as.numeric(assays$as_n_3p)
  gate_win <- if (use_win_drop) {
    is.na(assays$as_dropout) | assays$as_dropout <= tol
  } else {
    assays$as_n_3p == 0L
  }
  # The pool screen the panel applies to the final trio is a hard rule (Wang
  # 2025 rule 2: self run <= 5 bp, cross run < 6 bp), so a COM that lets the
  # trio pass it is preferred over one that does not.  A bare candidate table
  # (unit tests) carries no oligos; the tier then has no opinion (0 everywhere)
  # and the remaining tiers decide, as before.
  assays$trio_clean <- if (all(c("as_ref", "as_alt", "com") %in% names(assays))) {
    trio_screen_clean(assays$as_ref, assays$as_alt, assays$com)
  } else {
    0L
  }
  d <- assays |>
    dplyr::mutate(
      .row = if (".row" %in% names(assays)) .data$.row else dplyr::row_number(),
      m_disc = .data$discrimination - limits$discrimination,
      m_structure = pmin(
        .data$com_homodimer - limits$homodimer_dg,
        .data$com_hairpin - limits$hairpin_dg
      ),
      m_tm_com = .data$com_tm - as_tm_mean,
      m_tm_tgt = -abs(.data$com_tm - com_tm_target),
      m_amplicon = pmin(
        .data$amplicon - limits$amplicon[1L],
        limits$amplicon[2L] - .data$amplicon
      ),
      m_footprint = -foot,
      m_window = win_margin,
      # README section 3 asks the COM primer for a LOW 3'-end stability (a strong
      # terminal pair misprimes and extends the wrong template).  dg_3p is the
      # terminal-5-mer dG37 (more negative = more stable), so maximise it: the
      # weakest 3' end (closest to 0) wins.
      m_com_3p_weak = as.numeric(.data$com_dg_3p),
      gate_discrimination = .data$discrimination >= limits$discrimination,
      # an unevaluable structure margin is unknown, not a pass (and not a fail)
      gate_structure = is.na(.data$m_structure) | .data$m_structure >= 0,
      gate_tm = .data$com_tm >= as_tm_mean,
      gate_amplicon = .data$amplicon >= limits$amplicon[1L] & .data$amplicon <= limits$amplicon[2L],
      gate_com_footprint = gate_foot,
      gate_as_window = gate_win,
      # the tiers themselves: lexicographic, and within a tier a bottleneck
      # (discrimination and the AS window are fixed at the AS stage, so they are
      # not re-ranked here)
      tier0 = .data$trio_clean,
      tier1 = .data$m_structure,
      tier2 = pmin(.data$m_tm_com, .data$m_tm_tgt),
      tier3 = .data$m_amplicon,
      tier4 = .data$m_footprint,
      tier5 = .data$m_com_3p_weak
    )
  list(
    data = d,
    gates = KASP_GATES_PAIR,
    tiers = names(KASP_TIERS_PAIR),
    # tie-breakers, ascending (smaller is better)
    ties = KASP_TIES_PAIR,
    # the margin that measures each gate, so a relaxed gate can be minimised first
    gate_margin = c(
      gate_discrimination = "m_disc", gate_structure = "m_structure",
      gate_tm = "m_tm_com", gate_amplicon = "m_amplicon",
      gate_com_footprint = "m_footprint", gate_as_window = "m_window"
    ),
    # how far each gate may be lowered (never -Inf).  Footprint tolerance scales
    # with the accepted dropout.
    gate_floor = {
      fl <- KASP_GATE_FLOOR_PAIR
      fl["gate_com_footprint"] <- if (use_drop) -2 * tol else -3
      fl
    }
  )
}

#' Grade candidate AS primers: hard gates + tiered margins
#'
#' The AS-side twin of `grade_assay_pairs()`: the same vocabulary (gates for the
#' grave sins, margins ranked lexicographically) applied to one oligo on its own.
#' @param as_cand one row per AS placement.
#' @param limits thresholds (see `KASP_LIMITS`).
#' @param min_disc discrimination floor.
#' @return a list with `data` (graded tibble, carrying `as_row`), `gates`, `tiers`,
#'   `ties`.
#' @keywords internal
#' @noRd
grade_as_candidates <- function(as_cand, limits, min_disc, tm_target = AS_TM_TARGET) {
  tol <- limits$footprint_dropout %||% 0.05
  use_drop <- "as_dropout" %in% names(as_cand) && any(!is.na(as_cand$as_dropout))
  win_margin <- if (use_drop) -as.numeric(as_cand$as_dropout) else -as.numeric(as_cand$n_3p)
  gate_win <- if (use_drop) {
    is.na(as_cand$as_dropout) | as_cand$as_dropout <= tol
  } else {
    as_cand$n_3p == 0L
  }
  # the whole-footprint rule: an unlinked variant under the AS primer is a sin
  # only when it disrupts annealing, so gate on the expected dropout (position-
  # and identity-aware) - exactly like the COM footprint - and fall back to the
  # raw count only when DECIPHER is unavailable.  A linked variant is already
  # excluded from the count (as_exclude), so linkage is honoured for free.
  use_foot_drop <- "as_foot_dropout" %in% names(as_cand) && any(!is.na(as_cand$as_foot_dropout))
  foot <- if (use_foot_drop) {
    as.numeric(as_cand$as_foot_dropout)
  } else {
    as.numeric(as_cand$w_var)
  }
  gate_foot <- if (use_foot_drop) {
    is.na(as_cand$as_foot_dropout) | as_cand$as_foot_dropout <= tol
  } else {
    as_cand$n_var == 0L
  }
  # Wang 2025's self-complementarity rule, applied where the primer is picked:
  # a primer whose run the joint pool rejects must not win the AS ladder first.
  # Both allele primers can enter the tube, so both are measured.
  selfcomp_run <- function(x) {
    vapply(x, function(p) {
      if (is.na(p) || !nzchar(p)) NA_integer_ else duplex_selfcomp(p)$run
    }, integer(1))
  }
  ref_seq <- if ("ref_primer" %in% names(as_cand)) as_cand$ref_primer else NULL
  alt_seq <- if ("alt_primer" %in% names(as_cand)) as_cand$alt_primer else NULL
  if (is.null(alt_seq) || all(is.na(alt_seq))) {
    alt_seq <- ref_seq
  }
  selfcomp <- rep(NA_integer_, nrow(as_cand))
  if (!is.null(ref_seq)) {
    selfcomp <- unname(pmax(
      selfcomp_run(ref_seq), selfcomp_run(alt_seq)
    ))
  }
  d <- as_cand |>
    dplyr::mutate(
      as_row = dplyr::row_number(),
      m_disc = .data$discrimination - min_disc,
      m_selfcomp = ifelse(
        is.na(selfcomp), 0L, DUPLEX_MAX_SELFCOMP - selfcomp
      ),
      gate_as_selfcomp = is.na(selfcomp) | selfcomp <= DUPLEX_MAX_SELFCOMP,
      m_tm = -abs(.data$tm - tm_target),
      # KASP wants a WEAK 3' end on the allele-specific primer: Taq must fail to
      # extend the primer on the mismatched (wrong) allele, and the deliberate
      # destabilising mismatch near the 3' end (see design_as_primers()) works
      # only if the terminal pair is weak to begin with.  dg_3p is the terminal
      # 5-mer dG37 (more negative = more stable), so maximise it (weakest wins).
      m_3p_weak = as.numeric(.data$dg_3p),
      m_footprint = -foot,
      m_window = win_margin,
      m_wobble = -as.numeric(.data$wobble),
      gate_discrimination = .data$discrimination >= min_disc,
      gate_wobble = is.na(.data$wobble) | !.data$wobble,
      gate_as_footprint = gate_foot,
      gate_as_window = gate_win,
      tier0 = .data$m_selfcomp,
      tier1 = .data$m_disc,
      tier2 = .data$m_tm,
      tier3 = .data$m_3p_weak,
      tier4 = .data$m_footprint
    )
  list(
    data = d,
    gates = KASP_GATES_AS,
    tiers = names(KASP_TIERS_AS),
    ties = KASP_TIES_AS,
    gate_margin = c(
      gate_wobble = "m_wobble", gate_discrimination = "m_disc",
      gate_as_selfcomp = "m_selfcomp",
      gate_as_footprint = "m_footprint", gate_as_window = "m_window"
    ),
    # footprint tolerance scales with the accepted dropout, like the pair stage
    gate_floor = {
      fl <- KASP_GATE_FLOOR_AS
      fl["gate_as_footprint"] <- if (use_foot_drop) -2 * tol else -1
      fl
    }
  )
}

#' Order rows lexicographically: `desc` columns high-to-low, then `asc` low-to-high
#' @keywords internal
#' @noRd
order_by_margins <- function(data, desc, asc = character(0)) {
  dplyr::arrange(
    data,
    dplyr::across(dplyr::all_of(intersect(desc, names(data))), dplyr::desc),
    dplyr::across(dplyr::all_of(intersect(asc, names(data))))
  )
}

#' Sort candidates lexicographically on tiers then ties (no gating)
#'
#' Used to build shortlists (e.g. which placements to seed-screen) with the same
#' ordering the final selection uses.
#' @keywords internal
#' @noRd
rank_candidates <- function(data, tiers, ties) order_by_margins(data, tiers, ties)

#' Pick the best candidate, lowering gate thresholds only as far as necessary
#'
#' Hard gates (floor 0) are never lowered: if nothing clears them, the design is
#' **doomed** (`best = NULL`).  Soft gates are relaxed in `relax_order` (least
#' grave first) and only **as far as the best achievable margin** - never to
#' `-Inf`, and never below the gate's floor.  A lowered gate stays active at the
#' new bound; among the survivors the choice is still the plain lexicographic tier
#' ranking (the relaxation does not override it).  Reports which thresholds were
#' lowered and which the winner still sits below.
#' @param data the graded tibble (see `grade_assay_pairs()`).
#' @param gates gate column names (all must be TRUE to pass).
#' @param relax_order soft gate names in the order they may be lowered.
#' @param tiers margin columns, ranked high-to-low, in order.
#' @param ties column names for ascending tie-breaks.
#' @param gate_margin named map `gate -> margin column`.
#' @param gate_floor named map `gate -> floor` (margin units; 0 = hard).
#' A candidate that clears no gate is how the ladder says "doomed": there is no
#' flag to return the least-bad row instead (`skip_on_failure` was removed with
#' PANEL-CHEMISTRY-LADDER), so a caller cannot turn a refusal into a second pass.
#' @param bncc optional BNCC policy (a list passed to `bncc_rank()`, e.g.
#'   `list(stage = "pair")`).  `NULL` keeps the declared lexicographic order
#'   (the default); when set, the survivors are ranked by band priority and the
#'   weighted Chebyshev regret of `R/marker_bncc.R` instead, and the winner is
#'   the first row of the ranked table.  The Pareto front rides on the returned
#'   table as `.pareto`.
#' @return list with `best` (one row, or `NULL`), `relaxed` and `violated`.
#' @keywords internal
#' @noRd
select_with_ladder <- function(data, gates, relax_order, tiers, ties,
                               gate_margin = NULL, gate_floor = NULL,
                               bncc = NULL) {
  if (!nrow(data)) {
    return(list(
      best = NULL, relaxed = character(0), violated = character(0),
      bars = NULL, survivors = NULL
    ))
  }
  floors <- rlang::set_names(rep(0, length(gates)), gates)
  floors[names(gate_floor)] <- gate_floor
  bars <- rlang::set_names(rep(0, length(gates)), gates)
  passes <- function() {
    ok <- rep(TRUE, nrow(data))
    for (g in gates) {
      m <- data[[gate_margin[[g]]]]
      ok <- ok & !is.na(m) & m >= bars[[g]] # an unknown margin is not evidence
    }
    ok
  }
  # relax soft gates, least grave first, each only to the best achievable margin
  # among the rows that clear every other gate: a row already rejected by another
  # gate must not raise this gate's bar and doom the usable rows.  When no row
  # clears the others at all, this gate gives way to its floor so the remaining
  # gates can be judged against it.
  for (g in relax_order) {
    if (any(passes())) break
    if (floors[[g]] >= 0) next # hard
    others <- setdiff(gates, g)
    ok_other <- rep(TRUE, nrow(data))
    for (g2 in others) {
      m2 <- data[[gate_margin[[g2]]]]
      ok_other <- ok_other & !is.na(m2) & m2 >= bars[[g2]]
    }
    m <- data[[gate_margin[[g]]]][ok_other]
    if (!any(!is.na(m))) {
      # no candidate clears the other gates at their current bars: this gate
      # must give way fully, or a joint relaxation of two soft gates could
      # never be reached (each would wait for the other)
      bars[[g]] <- floors[[g]]
      next
    }
    best_achievable <- max(m, na.rm = TRUE)
    if (is.finite(best_achievable) && best_achievable < 0) {
      bars[[g]] <- max(floors[[g]], best_achievable)
    }
  }
  ok <- passes()
  lowered <- names(bars)[bars < 0]
  if (!any(ok)) {
    return(list(
      best = NULL, relaxed = lowered, violated = lowered,
      bars = bars, survivors = NULL
    ))
  }
  surv <- data[ok, , drop = FALSE]
  surv_ranked <- if (is.null(bncc)) {
    order_by_margins(surv, tiers, intersect(ties, names(surv)))
  } else {
    NULL
  }
  best <- if (is.null(bncc)) {
    surv_ranked[1L, , drop = FALSE]
  } else {
    args <- utils::modifyList(list(data = surv, tiers = tiers), bncc)
    if (is.null(args$ties)) args$ties <- intersect(ties, names(surv))
    args$ties <- intersect(args$ties, names(surv))
    do.call(bncc_rank, args)$data[1L, , drop = FALSE]
  }
  violated <- gates[vapply(gates, function(g) {
    m <- best[[gate_margin[[g]]]]
    !is.na(m) && m < 0
  }, logical(1))]
  # `survivors` keeps the gate-passing rows in the same ranking order.  A later
  # genome screen must choose among these only: replacing the winner with a row
  # below its gate bars would trade a genome-clean pairing for a failed gate.
  list(
    best = best, relaxed = lowered, violated = unique(violated),
    bars = bars, survivors = surv_ranked
  )
}

#' Warn (once) about the gates the chosen assay had to relax
#' @keywords internal
#' @noRd
warn_relaxed <- function(violated) {
  if (!length(violated)) {
    return(invisible(NULL))
  }
  labels <- unname(KASP_GATE_LABEL[violated])
  labels[is.na(labels)] <- violated[is.na(labels)]
  cli::cli_warn(c(
    gettext("No assay cleared every hard constraint; returned the least-bad after relaxing some."),
    rlang::set_names(gettext(labels), rep("*", length(labels)))
  ))
  invisible(NULL)
}

#' One candidate's gate status and the gates that refused it
#'
#' Runs the scheme's registry gates on a probe marker whose `assay` is that one
#' candidate row: the status the final screen would give it, recorded once at
#' design time so the suite search never re-runs a gate per combination.
#' @keywords internal
#' @noRd
candidate_gate_status <- function(d, marker, scheme) {
  gates <- marker_scheme_gates(scheme)
  one <- function(i) {
    row <- d[i, , drop = FALSE]
    tm <- c(
      AS_ref = primer_tm(row$as_ref[[1L]]),
      AS_alt = primer_tm(row$as_alt[[1L]]),
      COM = as.numeric(row$com_tm[[1L]])
    )
    probe <- list(
      scheme = marker$scheme, kind = marker$kind, snp = marker$snp,
      template = marker$template, strand = row$strand[[1L]], assay = row,
      limits = marker$limits, as_variant_offset = marker$as_variant_offset,
      thermo = tibble::tibble(name = names(tm), tm = unname(tm))
    )
    cand <- list(
      marker = probe,
      primers = unname(c(row$as_ref[[1L]], row$as_alt[[1L]], row$com[[1L]])),
      scheme = marker$scheme
    )
    v <- tryCatch(marker_gates_run(gates, cand), error = function(e) NULL)
    if (is.null(v)) {
      return(list(status = "unknown", reason = "gate evaluation failed"))
    }
    bad <- v$gates[v$gates$status != "pass", , drop = FALSE]
    if (!nrow(bad)) {
      return(list(status = "pass", reason = "pass"))
    }
    status <- if (any(bad$status == "fail")) "fail" else "unknown"
    list(status = status, reason = paste(bad$name, collapse = ", "))
  }
  rows <- lapply(seq_len(nrow(d)), one)
  tibble::tibble(
    gate_status = vapply(rows, `[[`, character(1), "status"),
    reason = vapply(rows, `[[`, character(1), "reason")
  )
}

#' The pair-candidate table a KASP marker carries
#'
#' The grader's rows (one per COM placement) plus the registry status, the gates
#' that refused it, and the suite-cost fields.  A rejected pairing stays in the
#' table; a pairing that lost only on a gate the ladder relaxed is `relaxed`.
#' @keywords internal
#' @noRd
marker_pair_candidates <- function(d, marker, relaxed = character()) {
  if (is.null(d) || !nrow(d)) {
    return(NULL)
  }
  st <- candidate_gate_status(d, marker, marker$scheme)
  d$gate_status <- st$gate_status
  d$reason <- st$reason
  if (length(relaxed)) {
    only_relaxed <- vapply(
      d$reason, function(r) {
        bad <- trimws(strsplit(r, ",", fixed = TRUE)[[1L]])
        length(bad) && all(bad %in% relaxed)
      }, logical(1)
    )
    d$gate_status[d$gate_status == "fail" & only_relaxed] <- "relaxed"
  }
  # one tube, two dye channels, three oligos: the same for every KASP pairing
  d$cost <- 1L
  d$oligos <- 3L
  d$tubes <- 1L
  d$channels <- 2L
  d$shared_com <- NA
  d
}

#' The COM-candidate table a KASP marker carries
#'
#' The COM pool the chosen AS placement was paired with, each row carrying the
#' best registry status any pairing with that COM reached.
#' @keywords internal
#' @noRd
marker_com_candidates <- function(pool, pairs) {
  if (is.null(pool) || !nrow(pool)) {
    return(NULL)
  }
  out <- pool
  if (!is.null(pairs) && nrow(pairs) && all(c("com", "gate_status", "reason") %in% names(pairs))) {
    rank <- c(pass = 1L, relaxed = 2L, unknown = 3L, fail = 4L)
    by_com <- pairs |>
      dplyr::mutate(.rank = rank[.data$gate_status]) |>
      dplyr::arrange(.data$.rank) |>
      dplyr::distinct(.data$com, .keep_all = TRUE) |>
      dplyr::select("com", "gate_status", "reason")
    out <- dplyr::left_join(out, by_com, by = "com")
  }
  if (!"gate_status" %in% names(out)) {
    out$gate_status <- "unknown"
    out$reason <- NA_character_
  }
  out$cost <- 1L
  out
}
