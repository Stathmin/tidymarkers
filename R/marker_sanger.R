# =============================================================================
#  marker_sanger.R  --  Sanger sequencing (dideoxy read-out) as a marker scheme
# =============================================================================
#  Sanger reads the variant as a *base in a chromatogram*, not as a ratio or a
#  band, so there is no allele-specific primer and no restriction site: one
#  flanking primer pair delimits an amplicon that is read with a sequencing
#  primer.  The design rules below are the consensus of the sequencing-core
#  guidance surveyed for this file:
#
#   * amplicon ~400-800 bp around the variant, with the variant >= ~50 bp from
#     the primer binding sites so it sits inside the high-quality read and never
#     under a primer;
#     https://duckduckgo.com/html/?q=Sanger+sequencing+amplicon+design+primer+400-800+bp+variant+distance+from+primer
#     (Sanger validation guide: amplicon 400-800 bp, variant >= 50 bp from the
#     primer binding sites, specificity checks against the reference genome).
#   * primer length 17-25 nt, Tm ~55-65 C (50-70 acceptable), GC ~50% (we keep
#     the package GC window 40-60%), no hairpins / dimers, avoid long runs and
#     >2 identical 3' bases (Cornell BRC Sanger primer-design guide);
#   * the first ~50 bases of a read are low quality (a 650 bp read with 50 bp
#     low-quality edges leaves a 550 bp usable window), which is the ">= 50 bp
#     from the read start" rule above;
#     https://molbiologytools.com/sanger_primer_designer_help
#   * the pair must amplify exactly one product genome-wide, or the chromatogram
#     is a mixture of two templates.
#
#  The designer itself never simulates a chromatogram: it returns a well-formed,
#  unique amplicon with the variant correctly placed, plus the sequencing primers
#  that read into it.  The read *physics* that are modelled there are geometric:
#  the variant must sit between `min_dist` and `read_length` bp of the sequencing
#  primer's 5' end.
#
#  What is deliberately NOT modelled is reported as an explicit limit in
#  `$readout`, never guessed at:
#   * the chromatogram itself: reading a trace (base calls, peak heights) is the
#     job of the trace ecosystem (`sangerseqR` / `sangeranalyseR` /
#     `seqinr::read.abif`), not of a marker designer;
#   * heterozygous indel deconvolution (ICE / TIDE / Poly Peak Parser): run one
#     of those tools on the trace;
#   * a minor allele below ~15-20% of the trace (`SANGER_DETECTION$floor`), which
#     sits under the chromatogram's call threshold and cannot be called a
#     heterozygote from a single read.
#  The floor is a literature default, not a calibration of the caller's
#  instrument, hence `calibrated = FALSE`.
#
#  Selection is real (not decorative): every gate declared by scheme_def_sanger()
#  is computed here and applied by select_with_ladder() (C7).  The cheap margins
#  (variant distance, amplicon window, Tm, 3'-end composition, 3'-seed
#  uniqueness) are computed for every candidate pair; the expensive ones (primer
#  hairpin/homodimer, the full in-silico PCR) are confirmed on the shortlist, so
#  a design never pays for an OligoArrayAux call per candidate.
# =============================================================================

# The Sanger acceptance windows (the constraints the gates below encode).  Tm is
# the sequencing-core 55-65 C rather than the tighter KASP COM window.  A read
# is usable from `min_dist` (the low-quality lead) to `read_length` bp past the
# sequencing primer's 5' end; past that the base quality / peak spacing is no
# longer reliable enough for a heterozygous call.
KASP_SANGER_LIMITS <- list(
  amplicon = c(400L, 800L),
  tm = c(55, 65),
  gc = c(0.40, 0.60),
  min_dist = 50L,
  read_length = 700L
)

# The read-out limits, stated rather than modelled.  `floor` is the minor-allele
# fraction below which a secondary peak is not distinguishable from noise in a
# dideoxy trace (the ~15-20% visibility limit of a minor peak; the ICE/TIDE
# dilution series probes the same boundary).  `mixed` is the fraction from which
# a heterozygote is called.  `calibrated = FALSE`: both are a literature default
# for a generic capillary instrument, not a calibration of the caller's own
# trace.  `status = "not_modelled"` says the package does not read a trace;
# `tools` names the engines that do, so a caller is never left to guess.
SANGER_DETECTION <- list(
  floor = 0.15,
  mixed = 0.20,
  calibrated = FALSE,
  status = "not_modelled",
  tools = c("sangerseqR", "sangeranalyseR", "ICE", "TIDE", "Poly Peak Parser")
)

# How far each *soft* Sanger gate may be relaxed - the bounded floor the ladder
# stops at (never -Inf, C8).  The amplicon window widens 200 bp each side, the Tm
# window 5 C each side, and the 3'-end rule tolerates a 3-base 3' homopolymer;
# the primer structure confirmation tolerates 3 kcal/mol more stable a duplex.
KASP_SANGER_FLOOR <- list(amplicon = 200L, tm = 5, primer = 1L, structure = 3)

# The same three margins as the ladder reads them — negative, keyed by gate — in
# the `KASP_GATE_FLOOR_<SCHEME>` spelling so the C5 invariant can see them
# (ZV211).  Derived from the paddings above: one number, one home.
KASP_GATE_FLOOR_SANGER <- c(
  gate_sanger_amplicon = -as.numeric(KASP_SANGER_FLOOR$amplicon),
  gate_sanger_tm = -as.numeric(KASP_SANGER_FLOOR$tm),
  gate_sanger_primer = -as.numeric(KASP_SANGER_FLOOR$primer)
)

# The Sanger selection gates, in *application* order (grave / cheap first, C6):
# the variant must be readable (a hard, cheap placement test), then the pair's
# cheap windows, then the 3'-end / structure quality, then the expensive
# genome-wide uniqueness.  `dist` and `unique` are hard: a variant under a primer
# and a non-unique amplicon cannot be read at all.
KASP_GATES_SANGER <- c(
  "gate_sanger_dist", "gate_sanger_amplicon", "gate_sanger_tm",
  "gate_sanger_primer", "gate_sanger_unique"
)
# The *relaxation* order - least grave first (C6, and different from the gate
# order on purpose): widening the amplicon or Tm window is a mild trade-off, then
# a tolerated 3' homopolymer (mispriming risk); the placement and uniqueness
# gates are hard and never relaxed.
KASP_RELAX_SANGER <- c("gate_sanger_amplicon", "gate_sanger_tm", "gate_sanger_primer")
KASP_TIERS_SANGER <- c(tier1 = "variant centrality", tier2 = "Tm balance", tier3 = "amplicon length")

# Short names for the decision graph.
KASP_GATE_SHORT_SANGER <- c(
  gate_sanger_dist = "variant from read start",
  gate_sanger_amplicon = "amplicon length (Sanger)",
  gate_sanger_tm = "primer Tm (Sanger)",
  gate_sanger_primer = "primer 3' end / structure",
  gate_sanger_unique = "unique amplicon"
)

# Human-readable limit, relaxation floor and hard-stop reason per gate.
KASP_GATE_LIMIT_SANGER <- c(
  gate_sanger_dist = glue::glue("variant >= {KASP_SANGER_LIMITS$min_dist} bp from each read start"),
  gate_sanger_amplicon = glue::glue(
    "amplicon within [{KASP_SANGER_LIMITS$amplicon[1L]}, {KASP_SANGER_LIMITS$amplicon[2L]}] bp"
  ),
  gate_sanger_tm = glue::glue(
    "both primers Tm within [{KASP_SANGER_LIMITS$tm[1L]}, {KASP_SANGER_LIMITS$tm[2L]}] C"
  ),
  gate_sanger_primer = "no 3' homopolymer >= 3 / no hairpin or homodimer",
  gate_sanger_unique = "exactly one in-silico amplicon; no off-target exact primer hits"
)
KASP_GATE_FLOOR_LABEL_SANGER <- c(
  gate_sanger_amplicon = "widen the amplicon window by 200 bp",
  gate_sanger_tm = "widen the Tm window by 5 C",
  gate_sanger_primer = "tolerate a 3-base 3' homopolymer"
)
KASP_GATE_HARD_LABEL_SANGER <- c(
  gate_sanger_dist = "a variant under a primer or in the low-quality read lead is unreadable",
  gate_sanger_unique = "a non-unique amplicon cannot be called"
)

# ---- shared selection for the flanking-pair schemes (sanger/ssr/indel_size) ---
# All three pick ONE flanking pair around a forbidden core and grade it the same
# way: enumerate forward x reverse pairs, give each declared gate a margin
# ("how far inside its threshold", >= 0 passes) and let select_with_ladder()
# apply the two declared orders; the expensive gates (structure, in-silico PCR)
# are confirmed on the shortlist.  The helpers live here, beside the first of the
# three, because they are shared by all three and the shared package files must
# not grow.

# The cap on the candidate pool per side: a >= 1 kb flank can offer ~500 starts x
# 8 lengths, so the full forward x reverse grid would be millions of rows.  Every
# position is kept (the placement tiers must see the whole flank); only the
# near-duplicate lengths are dropped, and the pool is capped by Tm closeness to
# the scheme's target - a bounded, documented pool instead of an O(starts^2) one.
KASP_MARKER_MAX_PER_SIDE <- 600L

# The seam's confirmation walk: how many rejected pairings one design may screen.
# It is a constant, not a caller argument, so no drop of chemistry can turn a
# locus into an exhaustive genome grid (PANEL-CHEMISTRY-LADDER).
KASP_CONFIRM_WALK <- 8L

#' Name the physical sanity gate that removed a design's candidates
#'
#' The seam's refusal is silent (it is a filter, not a message); a scheme that
#' ends with no winner says which gate did it, so a Tm-99 candidate is reported
#' as a Tm rejection instead of a blanket "no primer set".
#' @param pick a `select_flanking_pair()` result.
#' @return a message string, or `NULL` when the sanity gate removed nothing.
#' @keywords internal
#' @noRd
sanity_refusal <- function(pick) {
  gate <- pick$sanity_gate
  if (!length(gate)) {
    return(NULL)
  }
  gettextf(
    "No candidate passed the physical primer sanity gate (%s).",
    paste(gate, collapse = ", ")
  )
}

#' Keep one length per start position, capped by Tm closeness to a target
#'
#' The bound that keeps `flanking_pair_grid()` affordable on a long flank:
#' positions are preserved (so the placement tiers still see the whole flank) and
#' for each only the length whose Tm is closest to `target` is kept.
#' @param cand a candidate primer tibble (see `primer_candidates()`).
#' @param target the preferred Tm (C).
#' @param max_per_side pool cap.
#' @return a thinned tibble.
#' @keywords internal
#' @noRd
trim_primers <- function(cand, target, max_per_side = KASP_MARKER_MAX_PER_SIDE) {
  if (!nrow(cand)) {
    return(cand)
  }
  cand <- cand[order(abs(cand$tm - target), cand$start, cand$len), ]
  utils::head(cand[!duplicated(cand$start), ], max_per_side)
}

#' Every forward x reverse pair flanking a core, with its raw metrics
#'
#' The candidate grid the flanking-pair schemes select from.  `fwd` must end
#' before `lo`, `rev` must start after `hi`, so both bind outside the core and the
#' variant (or repeat / indel) sits between them under neither primer.
#' @param seq the template (plus strand).
#' @param lo,hi inclusive plus-strand bounds of the forbidden core.
#' @param lengths primer lengths to try.
#' @param tm_range,gc_range accepted windows (already widened to the gate floor).
#' @param target the preferred Tm (C) the pool is thinned toward.
#' @return a tibble (one row per pair) with the suffix-joined primer metrics and
#'   `product`, `dtm`, or `NULL` when no pair can flank the core.
#' @keywords internal
#' @noRd
flanking_pair_grid <- function(seq, lo, hi, lengths, tm_range, gc_range,
                               target = mean(tm_range)) {
  n <- nchar(as.character(seq))
  if (lo < 1L || hi > n) {
    return(NULL)
  }
  fwd <- primer_candidates(seq, seq_len(max(lo - 1L, 0L)), lengths, "+", tm_range, gc_range) |>
    dplyr::filter(.data$end < lo) |>
    trim_primers(target) |>
    dplyr::mutate(run = terminal_run(.data$primer))
  rev <- primer_candidates(seq, seq.int(hi + 1L, n), lengths, "-", tm_range, gc_range) |>
    dplyr::filter(.data$start > hi) |>
    trim_primers(target) |>
    dplyr::mutate(run = terminal_run(.data$primer))
  if (!nrow(fwd) || !nrow(rev)) {
    return(NULL)
  }
  dplyr::cross_join(fwd, rev, suffix = c("_f", "_r")) |>
    dplyr::mutate(
      product = .data$end_r - .data$start_f + 1L,
      dtm = abs(.data$tm_f - .data$tm_r)
    )
}

#' Length of a primer's 3'-terminal run of one base
#'
#' The Sanger / generic primer rule forbids a 3' homopolymer longer than two
#' bases (a stable 3' run misprimes).  Reported as a count, so a gate can rank it.
#'
#' The count is case-folded (ADR 0122: a soft-masked template is the same
#' sequence) and it is `NA` when the 3' base is no base at all: an unknown
#' anchor is not a clean one, and the ladder reads an `NA` margin as "unknown"
#' rather than as a measurement of zero (ADR 0132).
#' @param primer oligo(s) 5'->3'.
#' @return an integer vector, one per primer (`NA` where the 3' base is unknown).
#' @keywords internal
#' @noRd
terminal_run <- function(primer) {
  run <- stringr::str_match(primer, "(?i)([ACGT])\\1*$")[, 1L]
  known <- !is.na(match(stringr::str_to_upper(stringr::str_sub(primer, -1L)), c("A", "C", "G", "T")))
  out <- ifelse(is.na(run), 0L, nchar(run))
  out[!known] <- NA_integer_
  out
}

#' The 3'-seed uniqueness margin of a primer pair
#'
#' The fast specificity pre-screen of the README: each primer's 3'-terminal seed
#' is counted genome-wide, and a pair whose both seeds occur exactly once scores
#' 0 (passes); each extra genome hit costs one margin unit.  `NA` when the genome
#' is an indexed `marker_genome` (`specificity_seed()` needs an in-memory
#' `DNAStringSet`), which the ladder reads as "unknown" and lets through to the
#' full in-silico PCR.
#' @param primer_f,primer_r the pair's oligos.
#' @param genome a `marker_genome` or `DNAStringSet`.
#' @param k 3'-seed length.
#' @return a numeric vector, one per pair.
#' @keywords internal
#' @noRd
seed_margin <- function(primer_f, primer_r, genome, k = SEED_K) {
  if (inherits(genome, "marker_genome")) {
    return(rep(NA_real_, length(primer_f)))
  }
  primers <- unique(c(primer_f, primer_r))
  s <- specificity_seed(stats::setNames(primers, primers), genome, k = k, max_mismatch = 0L)
  hits <- rlang::set_names(s$hits, s$primer)
  1 - pmax(hits[primer_f], hits[primer_r])
}

#' Is a flanking pair free of a hairpin / homodimer (and palindromes)?
#'
#' The structural half of the primer-quality rule.  This is a design-time
#' *filter*, not a reported check: without OligoArrayAux it answers `TRUE` so a
#' bare machine still returns a candidate (the design must not be blocked by a
#' tool it cannot run), and the hairpin/dimer rows of
#' [marker_design_checks()] remain `NA` - the verdict is `unknown`, never a pass.
#' It needs *both* capabilities the body reads (hairpin fold and duplex dG):
#' with only one, a missing dG would read as a pass through `na.rm = TRUE`.
#' @param primer_f,primer_r the pair's oligos.
#' @param limits thresholds (see `KASP_LIMITS`).
#' @param engines optional `marker_engines` adapter list (see `engine_has()`);
#'   `NULL` reads the session default; it gates the pair structure screen.
#' @return a single logical.
#' @keywords internal
#' @noRd
pair_structure_ok <- function(primer_f, primer_r, limits = KASP_LIMITS, engines = NULL) {
  if (!(engine_has("hairpin_dg", engines) && engine_has("duplex_dg", engines))) {
    return(TRUE)
  }
  p <- c(primer_f, primer_r)
  if (any(primer_palindrome(p))) {
    return(FALSE)
  }
  hairpin <- oligo_dg_vec(p)
  homodimer <- c(thermo_duplex_dg(p[[1L]], p[[1L]]), thermo_duplex_dg(p[[2L]], p[[2L]]))
  all(hairpin >= limits$hairpin_dg, na.rm = TRUE) &&
    all(homodimer >= limits$homodimer_dg, na.rm = TRUE)
}

#' Bound a caller's confirmation walk to the seam policy
#'
#' The walk is fail-fast by policy, so the seam never accepts `Inf`: a caller
#' that asks for the whole grid gets `KASP_CONFIRM_WALK` screens.
#' @param x a requested walk length.
#' @return one whole number in `1:KASP_CONFIRM_WALK`.
#' @keywords internal
#' @noRd
clamp_confirm_walk <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
    return(KASP_CONFIRM_WALK)
  }
  max(1L, min(as.integer(x), KASP_CONFIRM_WALK))
}

#' Select one flanking pair through the ladder, then confirm its expensive gates
#'
#' Phase 1 is the shared `select_with_ladder()` over the *cheap* margins, so the
#' declared gate order, relaxation order and floors are the ones the DAG shows.
#' Phase 2 walks the tier-ordered survivors and applies the *expensive* gate(s)
#' via `confirm()` (OligoArrayAux structure, in-silico PCR): the first candidate
#' the confirmation accepts wins, so a design never runs the expensive test on
#' more than `max_alternatives` pairs, and a candidate the confirmation rejects is
#' dropped and the ladder re-run (which can also relax a soft gate further).
#' @param grid the candidate grid (see `flanking_pair_grid()`).
#' @param gates,relax,tiers the scheme's declared stage (C6).
#' @param margins,floors named maps gate -> margin column / gate -> floor.
#' @param ties ascending tie-break columns.
#' @param confirm `function(row)` -> `TRUE` (accept), `FALSE` (drop) or `NA`
#'   (unknown, accept); `NULL` skips the phase.
#' @param max_alternatives how many rejected candidates to walk past; capped at
#'   `KASP_CONFIRM_WALK` (8) so a caller cannot turn the walk into the whole
#'   grid.  `Inf` is clamped, never honoured.
#' @param group optional column whose value identifies candidates that share one
#'   `confirm()` result.  When a group is rejected, every candidate in it is
#'   dropped in one step instead of being walked one at a time.
#' @return the `select_with_ladder()` result (`best`, `relaxed`, `violated`),
#'   with `best = NULL` when nothing passes (doomed), plus `sanity` (the physical
#'   gate counts that removed candidates) and `sanity_gate` (their names).
#'   Fail-fast is the policy here, not a caller flag: a candidate that clears no
#'   gate is doomed, so every scheme inherits it without passing anything.
#' @keywords internal
#' @noRd
select_flanking_pair <- function(grid, gates, relax, tiers, margins, floors,
                                 ties = character(0), confirm = NULL, max_alternatives = 8L,
                                 group = NULL) {
  grid <- dplyr::mutate(grid, .row = dplyr::row_number())
  # the walk bound is a seam rule, not a knob: a caller asking for the whole
  # grid gets KASP_CONFIRM_WALK screens, never `Inf`
  max_alternatives <- clamp_confirm_walk(max_alternatives)
  # the physical sanity gate runs before the ladder and before any screen: a
  # Tm-99 "primer" costs one regex, not an in-silico PCR
  sanity <- primer_sanity_gate(grid)
  rejected <- sanity[!is.na(sanity)]
  grid <- grid[is.na(sanity), , drop = FALSE]
  pick <- function(d) {
    select_with_ladder(d, gates, relax, tiers, ties,
      gate_margin = margins, gate_floor = floors
    )
  }
  res <- pick(grid)
  if (length(rejected)) {
    counts <- table(rejected)
    res$sanity <- tibble::tibble(
      gate = names(counts), n = as.integer(counts)
    )
    res$sanity_gate <- unique(rejected)
  } else {
    res$sanity <- tibble::tibble(gate = character(0), n = integer(0))
    res$sanity_gate <- character(0)
  }
  if (is.null(confirm)) {
    return(res)
  }
  # walk the tier-ordered winners: the first the confirmation accepts wins; a
  # rejected one is dropped and the ladder re-run (which may relax a soft gate
  # further for the survivors), so the expensive test runs on few pairs.  The
  # walk is bounded by `max_alternatives` (<= KASP_CONFIRM_WALK) whatever a
  # caller asks for: at most that many screens per design, never the whole grid.
  n_walk <- max_alternatives
  for (i in seq_len(n_walk)) {
    if (is.null(res$best)) {
      return(res)
    }
    if (!isFALSE(confirm(res$best))) {
      return(res)
    }
    if (!is.null(group) && group %in% names(grid)) {
      # one screen answers every candidate of the group, so reject them together
      grid <- dplyr::filter(grid, .data[[group]] != res$best[[group]][[1L]])
    } else {
      grid <- dplyr::filter(grid, .data$.row != res$best$.row[[1L]])
    }
    res <- pick(grid)
    # keep the seam's sanity summary across the re-picks
    res$sanity <- if (length(rejected)) {
      counts <- table(rejected)
      tibble::tibble(gate = names(counts), n = as.integer(counts))
    } else {
      tibble::tibble(gate = character(0), n = integer(0))
    }
    res$sanity_gate <- unique(rejected)
  }
  res$best <- NULL
  res
}

#' A sequencing primer that reads into the variant
#'
#' A Sanger read only sees the variant when it starts >= `min_dist` bp away from
#' it (the low-quality lead), so a candidate is kept only when `keep()` holds.
#' @param seq the template (plus strand).
#' @param side `"+"` (reads the plus strand, 3' end at the right) or `"-"`.
#' @param starts plus-strand start positions the primer may take.
#' @param lengths,tm_range,gc_range accepted windows.
#' @param keep the predicate the candidate must satisfy (the min_dist rule).
#' @return a one-row tibble or `NULL`.
#' @keywords internal
#' @noRd
seq_primer_at <- function(seq, side, starts, lengths, tm_range, gc_range, keep) {
  cand <- primer_candidates(seq, starts, lengths, side, tm_range, gc_range)
  cand <- cand[keep(cand), , drop = FALSE]
  if (!nrow(cand)) {
    return(NULL)
  }
  # the best-reading nested primer: Tm closest to the window centre, then the
  # lowest 3'-terminal run (cleanest 3' anchor)
  mid <- mean(tm_range)
  cand[order(abs(cand$tm - mid), terminal_run(cand$primer)), ][1L, ]
}

#' Design a sequencing primer pair that reads into the variant
#'
#' Returns the forward and reverse sequencing primers (each inside the amplicon,
#' at least `min_dist` from the variant, Tm-screened and free of a 3' homopolymer),
#' preferring a nested primer and falling back to the flanking pair (the routine
#' workflow).  A nested primer is kept only when its 3' seed is unique, so the
#' read is not a mixture.  The nested search window is deliberately narrow (<= 40
#' bp inside the PCR primer), so the design stays a handful of Tm calls.
#' @param seq the template (plus strand); `si` the variant's template position.
#' @param start_f,end_r plus-strand coordinates of the flanking pair's ends.
#' @param flank_f,flank_r the flanking PCR primers (the fallback sequencing ones).
#' @param min_dist minimal read-start distance.
#' @param read_length usable read span from the primer's 5' end; a variant past
#'   it cannot be called reliably from that read.
#' @param genome a `marker_genome` or `DNAStringSet` (for the seed screen).
#' @return a list (`forward`, `reverse`, `nested`, `usable`).
#' @keywords internal
#' @noRd
sanger_seq_primers <- function(seq, si, start_f, end_r, flank_f, flank_r, min_dist, genome,
                               lengths, tm_range, gc_range,
                               read_length = KASP_SANGER_LIMITS$read_length) {
  nested_lens <- intersect(c(20L, 22L), lengths)
  if (!length(nested_lens)) {
    nested_lens <- min(lengths)
  }
  window <- 40L
  fwd <- seq_primer_at(
    seq, "+", start_f + seq.int(0L, window), nested_lens, tm_range, gc_range,
    function(cand) cand$end <= si - min_dist & si - cand$start <= read_length
  )
  rev <- seq_primer_at(
    seq, "-", seq.int(end_r - window - max(nested_lens) + 1L, end_r - min(nested_lens) + 1L),
    nested_lens, tm_range, gc_range,
    function(cand) {
      cand$start >= si + min_dist & cand$end <= end_r & cand$end - si <= read_length
    }
  )
  if (!is.null(fwd) && !is.null(rev) && !inherits(genome, "marker_genome")) {
    p <- c(fwd$primer, rev$primer)
    if (any(seed_margin(p, p, genome) < 0)) {
      fwd <- rev <- NULL
    }
  }
  forward <- fwd$primer %||% flank_f
  reverse <- rev$primer %||% flank_r
  forward_start <- fwd$start %||% start_f
  forward_end <- fwd$end %||% (start_f + nchar(flank_f) - 1L)
  reverse_start <- rev$start %||% (end_r - nchar(flank_r) + 1L)
  reverse_end <- rev$end %||% end_r
  # A read is usable from `min_dist` (low-quality lead) to `read_length` bp of
  # the primer's 5' end.  The nested search already enforces the upper bound; a
  # *flanking* fallback can still be too far away, so mark the side instead of
  # presenting a pair that silently cannot call the variant.
  dist <- c(forward = si - forward_start, reverse = reverse_end - si)
  usable <- dist >= min_dist & dist <= read_length
  if (!all(usable)) {
    sides <- paste(names(usable)[!usable], collapse = " and ")
    msg <- gettext("No usable Sanger read reaches the variant (%s): more than %s bp from the read primer.")
    cli::cli_warn(c(
      sprintf(msg, sides, read_length),
      "i" = gettext("The amplicon is returned, but that side cannot call the variant.")
    ))
  }
  list(
    forward = forward,
    reverse = reverse,
    nested = !is.null(fwd) && !is.null(rev),
    # template coordinates of the actual read primers (the PCR pair when a
    # nested read primer was not found), converted to genomic by the designer
    forward_start = forward_start,
    forward_end = forward_end,
    reverse_start = reverse_start,
    reverse_end = reverse_end,
    usable = usable
  )
}

#' Design a Sanger sequencing marker at a variant
#'
#' The amplicon analogue of [assemble_kasp_assay()]: a single flanking pair
#' delimits a ~400-800 bp product, the variant sits at least `min_dist` bp
#' inside both ends (clear of the low-quality read lead and of either primer),
#' the pair is checked for genome-wide uniqueness with [in_silico_pcr()], and the
#' sequencing primers that read into the variant are returned.  There is no
#' allele-specific primer - Sanger reads the variant directly - so the design
#' optimises the amplicon window, the variant placement and the Tm balance, then
#' gates on the primer quality and off-target uniqueness.  Every gate the scheme
#' declares is evaluated here (C7); a soft one may be relaxed to its floor, in the
#' declared order, and the result records which were (`$selection`).
#'
#' It does **not** simulate or read the chromatogram, so it returns a
#' well-formed, unique amplicon, not a predicted trace.  `$readout` states that
#' limit (`status = "not_modelled"`, the minor-allele floor, and the tools that
#' do read a trace), so the absence of a trace model is visible in the result.
#' A known population variant under a primer is flagged as allele dropout when
#' `population` is supplied (`$allele_dropout`, `$allele_dropout_risk`).
#' @param genome a `marker_genome` or `DNAStringSet`.
#' @param snp one-row target (`chrom`, `pos`, `ref`, `alt`).
#' @param flank template half-width (must leave room for the amplicon).
#' @param min_dist minimal distance from the variant to each amplicon end (the
#'   read start / primer binding site).
#' @param read_length usable read span from the sequencing primer's 5' end.  A
#'   variant farther than this is not reliably callable; the design still
#'   returns, but warns and flags that side in `$seq_primers$usable`.
#' @param min_product,max_product the accepted amplicon window.
#' @param lengths primer lengths to try.
#' @param tm_range,gc_range accepted primer windows.
#' @param check_unique when `TRUE`, require exactly one [in_silico_pcr()] product.
#' @param population optional population table already used by the package's
#'   haplotype-aware markers (`haplotype`, `freq`, `chrom`, `pos`, `ref`, `alt`,
#'   see [marker_attach_haplotypes()]).  A known variant under a PCR or read
#'   primer interferes with that primer's binding (allele dropout), so it is
#'   **warned and flagged** in `$allele_dropout` + `$allele_dropout_risk`, not
#'   passed silently.  When absent the design still returns, but
#'   `$allele_dropout_risk` is `NA` and a warning says the check was not run.
#' @param ... passed to [in_silico_pcr()] (e.g. `BPPARAM`).
#' @param engines optional `marker_engines` adapter list (see `engine_has()`);
#'   `NULL` reads the session default.  It gates the pair structure screen.
#' @return a `marker_sanger` list (`snp`, `primers`, `amplicon`, `seq_primers`,
#'   `selection`, `readout`, `allele_dropout`, `allele_dropout_risk`), or `NULL`
#'   (with a message) when no unique pair passes the gates.  `readout` is the
#'   declared limit (`SANGER_DETECTION`): the minor-allele floor, and
#'   `status = "not_modelled"` because this package designs the amplicon, it does
#'   not call the trace.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' sanger <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "sanger"),
#'   flank = 500, progress = FALSE
#' )$report$marker[[1]]
#' sanger$primers
#' @family Sanger
#' @export
design_sanger_marker <- function(genome, snp, flank = 500L,
                                 min_dist = KASP_SANGER_LIMITS$min_dist,
                                 read_length = KASP_SANGER_LIMITS$read_length,
                                 min_product = KASP_SANGER_LIMITS$amplicon[1L],
                                 max_product = KASP_SANGER_LIMITS$amplicon[2L],
                                 lengths = 18:25, tm_range = KASP_SANGER_LIMITS$tm,
                                 gc_range = KASP_SANGER_LIMITS$gc,
                                 check_unique = TRUE, population = NULL, ..., engines = NULL) {
  lifecycle::deprecate_warn(
    "0.4.1",
    "tidymarkers::design_sanger_marker()",
    details = "Use marker_plan() + marker_tech() + marker_solve() instead.",
    id = "tidymarkers-0.4.1-design_sanger_marker"
  )
  design_sanger_marker_engine(
    genome = genome, snp = snp, flank = flank,
    min_dist = min_dist, read_length = read_length,
    min_product = min_product, max_product = max_product, lengths = lengths,
    tm_range = tm_range, gc_range = gc_range, check_unique = check_unique,
    population = population, ..., engines = engines
  )
}

design_sanger_marker_engine <- function(genome, snp, flank = 500L,
                                        min_dist = KASP_SANGER_LIMITS$min_dist,
                                        read_length = KASP_SANGER_LIMITS$read_length,
                                        min_product = KASP_SANGER_LIMITS$amplicon[1L],
                                        max_product = KASP_SANGER_LIMITS$amplicon[2L],
                                        lengths = 18:25, tm_range = KASP_SANGER_LIMITS$tm,
                                        gc_range = KASP_SANGER_LIMITS$gc,
                                        check_unique = TRUE, population = NULL, ..., engines = NULL) {
  min_dist <- check_base_pairs(min_dist, "min_dist")
  # a malformed window reached `mean()` and the filters as a fact (ADR 0088)
  tm_range <- check_window(tm_range, "tm_range")
  gc_range <- check_window(gc_range, "gc_range", unit = c(0, 1))
  prod <- check_window_pair(min_product, max_product, "min_product", "max_product")
  min_product <- prod[[1L]]
  max_product <- prod[[2L]]
  tmpl <- snp_template(genome, snp$chrom, snp$pos, flank)
  si <- tmpl$snp_i
  amp_pad <- KASP_SANGER_FLOOR$amplicon
  tm_pad <- KASP_SANGER_FLOOR$tm
  # the pair flanks the variant (fwd ends before it, rev starts after it); the
  # hard `dist` gate below then keeps only the pairs that leave the variant clear
  # of both read starts, so no guard band is applied here (it would be vacuous)
  grid <- flanking_pair_grid(
    tmpl$seq,
    lo = si, hi = si, lengths = lengths,
    tm_range = c(tm_range[1L] - tm_pad, tm_range[2L] + tm_pad), gc_range = gc_range
  )
  if (is.null(grid)) {
    cli::cli_inform(gettext("No flanking pair kept the variant clear of both read starts for Sanger."))
    return(NULL)
  }
  grid <- grid |>
    dplyr::filter(dplyr::between(.data$product, min_product - amp_pad, max_product + amp_pad)) |>
    dplyr::mutate(
      m_dist = pmin(si - .data$end_f, .data$start_r - si) - min_dist,
      m_amplicon = pmin(.data$product - min_product, max_product - .data$product),
      m_tm = pmin(
        .data$tm_f - tm_range[1L], tm_range[2L] - .data$tm_f,
        .data$tm_r - tm_range[1L], tm_range[2L] - .data$tm_r
      ),
      m_primer = 2L - pmax(.data$run_f, .data$run_r),
      m_unique = seed_margin(.data$primer_f, .data$primer_r, genome),
      tier1 = -abs(si - (.data$start_f + .data$end_r) / 2),
      tier2 = -abs(.data$tm_f - .data$tm_r),
      tier3 = .data$m_amplicon
    )
  confirm <- function(b) {
    if (check_unique && nrow(in_silico_pcr(b$primer_f, b$primer_r, genome, ...)) != 1L) {
      return(FALSE)
    }
    pair_structure_ok(b$primer_f, b$primer_r, engines = engines)
  }
  sel <- select_flanking_pair(
    grid, KASP_GATES_SANGER, KASP_RELAX_SANGER, names(KASP_TIERS_SANGER),
    margins = c(
      gate_sanger_dist = "m_dist", gate_sanger_amplicon = "m_amplicon",
      gate_sanger_tm = "m_tm", gate_sanger_primer = "m_primer",
      gate_sanger_unique = "m_unique"
    ),
    floors = KASP_GATE_FLOOR_SANGER,
    ties = c("dtm", "product"), confirm = confirm
  )
  if (is.null(sel$best)) {
    # name the gate that actually doomed the design, not a blanket reason
    if (any(!is.na(grid$m_unique)) && !any(grid$m_unique >= 0, na.rm = TRUE)) {
      cli::cli_inform(gettext("No flanking pair has unique 3' ends (every candidate's 3' seed repeats in the genome)."))
    } else {
      cli::cli_inform(gettext("No flanking pair kept the variant clear of both read starts for Sanger."))
    }
    return(NULL)
  }
  primers <- pair_to_list(sel$best)
  seq_primers <- sanger_seq_primers(
    tmpl$seq, si, primers$start, primers$end,
    primers$forward, primers$reverse, min_dist, genome, lengths, tm_range, gc_range,
    read_length = read_length
  )
  amp0 <- snp$pos - si
  for (nm in c("forward_start", "forward_end", "reverse_start", "reverse_end")) {
    seq_primers[[nm]] <- seq_primers[[nm]] + amp0
  }
  out <- list(
    snp = snp, primers = primers,
    amplicon = tibble::tibble(start = primers$start + amp0, end = primers$end + amp0),
    seq_primers = seq_primers,
    selection = list(relaxed = sel$relaxed, violated = sel$violated),
    readout = SANGER_DETECTION
  )
  out <- structure(out, class = c("marker_sanger", "marker"))
  if (is.null(population)) {
    out$allele_dropout <- sanger_dropout_empty()
    out$allele_dropout_risk <- NA
    cli::cli_warn(c(
      gettext("Sanger: no population variants supplied; primer-over-variant allele dropout is not checked."),
      "i" = gettext("`allele_dropout_risk` is unknown, not a pass.")
    ))
    return(out)
  }
  h <- normalise_haplotypes(population)
  hits <- sanger_primer_variants(out, h)
  out$allele_dropout <- hits
  out$allele_dropout_risk <- nrow(hits) > 0L
  if (nrow(hits)) {
    cli::cli_warn(c(
      gettext("Sanger: {nrow(hits)} population variant(s) fall under a primer (allele-dropout risk)."),
      "i" = gettext(
        "A variant in a primer binding site can lose that allele (or the whole product); see `$allele_dropout`."
      )
    ))
  }
  marker_attach_haplotypes(out, population, snp)
}

#' Population variants that fall under a designed Sanger primer
#'
#' Allele dropout is a *primer-binding* problem: a variant in the 17-25 nt a
#' primer anneals to can weaken that primer for the haplotype carrying it, so the
#' amplicon (or that allele) disappears in a fraction of the population.  Every
#' primer's binding site is mapped to plus-strand coordinates (the reverse
#' primers cover `start..start + length - 1` on the minus strand, the same span
#' on the plus strand) and every population variant inside a span is reported.
#' The target position itself is excluded: the variant is placed at least
#' `min_dist` from both read starts and never under a primer by construction.
#' @param marker a `marker_sanger` object.
#' @param haplotypes a normalised population table.
#' @return a tibble (`primer`, `start`, `end`, `pos`, `haplotype`, `freq`, `risk`),
#'   one row per variant per primer, or that table with no rows.
#' @keywords internal
#' @noRd
sanger_primer_variants <- function(marker, haplotypes) {
  h <- haplotypes[haplotypes$chrom == marker$snp$chrom[1L] & haplotypes$pos != marker$snp$pos[1L], ,
    drop = FALSE
  ]
  if (!nrow(h)) {
    return(sanger_dropout_empty())
  }
  amp <- marker$amplicon
  sp <- marker$seq_primers
  spans <- tibble::tibble(
    primer = c("PCR_F", "PCR_R", "read_F", "read_R"),
    start = c(
      amp$start[1L],
      amp$end[1L] - nchar(marker$primers$reverse) + 1L,
      sp$forward_start %||% amp$start[1L],
      sp$reverse_start %||% (amp$end[1L] - nchar(sp$reverse) + 1L)
    )
  ) |>
    dplyr::mutate(end = .data$start + c(
      nchar(marker$primers$forward), nchar(marker$primers$reverse),
      nchar(sp$forward), nchar(sp$reverse)
    ) - 1L) |>
    dplyr::distinct(.data$primer, .data$start, .data$end)
  hits <- lapply(seq_len(nrow(spans)), function(i) {
    inside <- h$pos >= spans$start[i] & h$pos <= spans$end[i]
    if (!any(inside)) {
      return(NULL)
    }
    tibble::tibble(
      primer = spans$primer[i], start = spans$start[i], end = spans$end[i],
      pos = h$pos[inside], haplotype = h$haplotype[inside], freq = h$freq[inside],
      risk = "allele dropout"
    )
  })
  # list_rbind() over all-NULL hits is a 0x0 tibble, not NULL
  out <- purrr::list_rbind(hits)
  if (!nrow(out)) sanger_dropout_empty() else out
}

# the documented shape of `$allele_dropout`, with no rows: an empty 0x0 table
# would make a reader of `$risk` get NULL instead of a column (ADR 0152)
sanger_dropout_empty <- function() {
  tibble::tibble(
    primer = character(), start = integer(), end = integer(), pos = integer(),
    haplotype = character(), freq = numeric(), risk = character()
  )
}

#' @noRd
marker_print_sanger <- function(x, ...) {
  cat(
    "<marker_sanger>", x$snp$chrom, ":", x$snp$pos, " ",
    x$snp$ref, ">", x$snp$alt, "\n",
    sep = ""
  )
  cat("  amplicon:", x$primers$product, "bp (Sanger read)\n")
  cat("  F:", x$primers$forward, "\n  R:", x$primers$reverse, "\n")
  if (!is.null(x$seq_primers)) {
    how <- if (isTRUE(x$seq_primers$nested)) "nested" else "flanking"
    cat("  sequencing primers (", how, "):\n", sep = "")
    cat("    F:", x$seq_primers$forward, "\n    R:", x$seq_primers$reverse, "\n")
    if (!is.null(x$seq_primers$usable) && !all(x$seq_primers$usable)) {
      bad <- names(x$seq_primers$usable)[!x$seq_primers$usable]
      cat(
        "  unusable read:", paste(bad, collapse = ", "),
        "(variant beyond read reach)\n"
      )
    }
  }
  if (length(x$selection$relaxed)) {
    cat("  relaxed:", paste(x$selection$relaxed, collapse = ", "), "\n")
  }
  if (!is.null(x$readout)) {
    cat(
      "  read-out: not modelled (minor allele below",
      sprintf("%.0f%%", 100 * x$readout$floor), "is invisible)",
      "- use", paste(x$readout$tools[1:2], collapse = " / "), "\n"
    )
  }
  if (isTRUE(x$allele_dropout_risk)) {
    cat("  allele-dropout risk:", nrow(x$allele_dropout), "population variant(s) under a primer\n")
  } else if (identical(x$allele_dropout_risk, NA)) {
    cat("  allele-dropout: not checked (no population variants supplied)\n")
  }
  invisible(x)
}

#' The Sanger scheme definition (internal, wired into the shared registry)
#'
#' One scheme's declarative row plus its decision-tree vocabulary, in the shape
#' the registry expects: the chemistry's attributes, its selection gates (hard /
#' soft), its ranking tiers, and the short / limit / floor / hard labels the
#' decision graph and text export read.
#' @return a list (`scheme`, `family`, `label`, `discrimination`, `readout`,
#'   `zygosity`, `amplicon`, `loci`, `verdict`, `gates`, `relax`, `tiers`,
#'   `gate_short`, `gate_limit`, `gate_floor_label`, `gate_hard_label`,
#'   `stage_label`).
#' @keywords internal
#' @noRd
marker_map_sanger <- function(marker, scheme = NULL, ...) {
  sp <- map_amplicon(marker)
  start <- sp[["start"]]
  end <- sp[["end"]]
  fwd <- marker$primers$forward
  rev <- marker$primers$reverse
  features <- list(
    spec_row("PCR F", start, start + nchar(fwd) - 1L, "+", "primer"),
    spec_row("PCR R", end - nchar(rev) + 1L, end, "-", "primer")
  )
  sequences <- list("PCR F" = fwd, "PCR R" = rev)
  sp_read <- marker$seq_primers
  if (!is.null(sp_read)) {
    if (!identical(sp_read$forward, fwd)) {
      rs <- sp_read$forward_start %||% start
      re <- sp_read$forward_end %||% (rs + nchar(sp_read$forward) - 1L)
      features <- c(features, list(spec_row("read F", rs, re, "+", "seq")))
      sequences[["read F"]] <- sp_read$forward
    }
    if (!identical(sp_read$reverse, rev)) {
      rs <- sp_read$reverse_start %||% (end - nchar(sp_read$reverse) + 1L)
      re <- sp_read$reverse_end %||% end
      features <- c(features, list(spec_row("read R", rs, re, "-", "seq")))
      sequences[["read R"]] <- sp_read$reverse
    }
  }
  map_spec(marker, features = features, sequences = sequences)
}

scheme_def_sanger <- function() {
  list(
    scheme = "sanger",
    family = "sanger",
    label = "Sanger sequencing (dideoxy read-out)",
    discrimination = "direct base call of the variant",
    readout = "dideoxy chromatogram (capillary)",
    zygosity = "co-dominant (direct read)",
    amplicon = "400-800 bp",
    loci = 1L,
    verdict = "usable Sanger amplicon",
    gates = KASP_GATES_SANGER,
    relax = KASP_RELAX_SANGER,
    tiers = KASP_TIERS_SANGER,
    gate_short = KASP_GATE_SHORT_SANGER,
    gate_limit = KASP_GATE_LIMIT_SANGER,
    gate_floor_label = KASP_GATE_FLOOR_LABEL_SANGER,
    gate_hard_label = KASP_GATE_HARD_LABEL_SANGER,
    # Z8.5: a dideoxy read resolves a minor allele down to a floor
    # (`SANGER_DETECTION$floor`, ~15-20% of the trace) and `calibrated = FALSE`
    # says that floor is a literature default, not this caller's calibration.
    # Declaring the quantity here keeps it on its own line in the report instead
    # of folding it into a single "sensitivity".
    analytical = "MAF",
    stage_label = "Sanger amplicon"
  )
}
