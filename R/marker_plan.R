# =============================================================================
#  marker_plan.R  --  the design plan: a layered grammar of marker design
# =============================================================================
#  Designing markers is a *plan* built up in layers, then solved: start from the
#  genome with marker_plan(), add the target loci (marker_targets()), the variant /
#  haplotype context (marker_context()) and the available chemistries with their
#  costs (marker_tech()), then run marker_solve(plan).
#  `marker_plan()` is the base (like `ggplot()`), `marker_targets()`/`marker_context()`/
#  `marker_tech()` are layers added with `+` (like `geom_*()`), and `marker_solve()` is
#  the compute verb (like `ggplot_build()`).  The plan holds only *what* to do, so
#  it is cheap to build and inspect; the cost of designing lives in the solve.
# =============================================================================

# Relative cost of each chemistry (bigger = harder / more expensive to run).  The
# solver walks the allowed schemes cheapest-first and stops at the first that
# designs, so KASP is tried long before fragment analysis, and fragment analysis
# is never run when a KASP already answers the target.
KASP_TECH_COSTS <- c(
  kasp = 1, duplex = 2, hrm = 3, arms = 4, caps = 5,
  castpcr = 6, taqman = 6, indel_size = 10, ssr = 12, snapshot = 15, dpcr = 20,
  lamp = 25, rpa = 25, crispr = 30, sanger = 40
)

# Bundles of chemistries a workflow typically has on hand.  `full` is not a
# preset id; leaving `schemes` unset already means "every designable scheme".
# `lax` is a *preset*, not a chemistry: it runs the KASP engine on the relaxed
# haplotype ladder (see `lax_preset()`).
KASP_TECH_PRESETS <- list(
  kasp = c("kasp", "duplex"),
  gel = c("kasp", "caps", "arms", "indel_size", "ssr"),
  lab = c("kasp", "duplex", "hrm", "caps", "arms", "taqman", "castpcr", "dpcr"),
  field = c("kasp", "lamp", "rpa", "crispr"),
  lax = "kasp"
)

# schemes whose designer understands a haplotype table (the KASP assembly family)
haplotype_schemes <- function() c("kasp")

# The readout a chemistry uses to tell an avoid template from the target ALT.
# Every chemistry has one: "there is no representable layer" is not an answer,
# only a hole.  `efficiency` is the AS-arm margin (KASP family), `fragment` a
# digest/gel band set (CAPS, ARMS, SSR, InDel-size), `presence` a signal that is
# there or not (TaqMan, dPCR, LAMP, RPA, CRISPR, castPCR), `melt` a curve whose
# shape follows the amplicon sequence (HRM), and `size` a read/peak whose
# position follows the product (Sanger, SNaPshot).
AVOID_MODES <- c(
  primer = "presence", kasp = "efficiency", duplex = "efficiency",
  asq = "efficiency", caps = "fragment", arms = "fragment", ssr = "fragment",
  indel_size = "fragment", hrm = "melt", crispr = "presence",
  taqman = "presence", dpcr = "presence", lamp = "presence", rpa = "presence",
  castpcr = "presence", sanger = "size", snapshot = "size"
)

#' How a scheme represents an avoid template in its readout
#'
#' The avoid set is not one number for every chemistry: a KASP arm avoids a
#' template when its 3' margin survives, a CAPS pair when the digest differs, a
#' presence chemistry when no signal appears, HRM when the curve shifts and
#' Sanger/SNaPshot when the read or peak moves.  `solve_one()` and the layer
#' screen read this, so no scheme refuses the plan's avoid set (wave
#' 2026-12-13).
#' @param scheme a scheme id (see [marker_schemes()]); a composed technology
#'   answers with its base chemistry's mode.
#' @return one of `"efficiency"`, `"fragment"`, `"presence"`, `"melt"`,
#'   `"size"`.
#' @keywords internal
#' @noRd
scheme_avoid_mode <- function(scheme) {
  sc <- tryCatch(resolve_scheme(scheme)$scheme, error = function(e) scheme)
  base <- scheme_base(sc)
  mode <- unname(AVOID_MODES[base])
  if (length(mode) != 1L || is.na(mode)) {
    abort_msg("Scheme {scheme} has no declared avoid readout; add it to AVOID_MODES.")
  }
  mode
}

#' The recorded reason a scheme could not read the plan's avoid set
#'
#' `solve_one()` records this cause for a scheme whose objective has no
#' off-template contrast.  A caller that asked for the scheme explicitly is
#' refused unless the plan says the skip is authorised (the system does, so a
#' multi-chemistry system can still report the chemistry and name the gap).
#' @return a single translated string.
#' @keywords internal
#' @noRd
avoid_unread_cause <- function() {
  gettext("the avoid set is not represented by this chemistry")
}

#' Is a pairing of a scheme's primers skipped on a genome-level failure of the
#' leading one?  (The opt-out of the two-pass design, roadmap X.)
#'
#' The two-pass design ranks a scheme's candidate pairings on genome-free margins
#' first (the ladder), then genome-screens the leading ones (an off-target exact
#' primer hit, a second in-silico PCR product, an inverted repeat) and keeps the
#' first clean pairing - see [assemble_kasp_assay()] (`pair_screen`); the fragment
#' schemes confirm through `select_flanking_pair()` instead.  A pairing-level
#' failure is fatal only where the scheme is strict (`KASP_SPECIFICITY_STRICT`):
#' strict, the pass can doom the target; tolerant, it only moves the winner.
#' HRM melts its whole amplicon, so a locus that amplifies twice still resolves.
#' Every scheme in `two_pass_schemes()` is decided here; a scheme outside it has
#' no second pass and the question does not arise.
#' @param scheme a scheme id (see [marker_schemes()]).
#' @return a single logical.
#' @keywords internal
#' @noRd
pair_failure_dooms <- function(scheme) {
  !scheme %in% c("hrm", "sanger") && marker_specificity(scheme) %in% KASP_SPECIFICITY_STRICT
}

#' The genome-level screen of a scheme's leading pairing (the second pass)
#'
#' The gate the second pass applies: the pair must give exactly one *tolerated*
#' in-silico PCR product inside the family's amplicon window, scanned at radius
#' 1-2 with the chemistry's 3'-weighted ladder ([pcr_gate()]).  An exact-only
#' product count is not this gate: a middle mismatch can still amplify.  An
#' error (no genome, no scanner) is *unknown* and does not block, as in
#' [assemble_kasp_assay()].  A `genome` of `NULL` returns `NULL`: no second
#' pass to run.
#' @param genome a `marker_genome` or `DNAStringSet`, or `NULL`.
#' @param primer_f,primer_r the pairing's oligos.
#' @param family amplicon family for the product window (see
#'   `marker_amplicon_window()`).
#' @param target optional locus (`chrom`, `pos`) the product must cover.
#' @return `TRUE`/`FALSE`, or `NULL` when there is no genome to screen.
#' @details One screen answers every candidate that reuses the same pairing, so
#'   a `marker_genome()` result memoises the verdict in its `cache` env keyed by
#'   family, oligos and target.  The design walk re-tests the same outer pair for
#'   each inner set; without this, a bounded walk still pays for the same PCR
#'   repeatedly.
#' @keywords internal
#' @noRd
genome_screen_count <- function(genome) {
  cache <- if (is.list(genome) && is.environment(genome$cache)) genome$cache else NULL
  if (is.null(cache)) {
    return(0L)
  }
  as.integer(cache[[".screen_count"]] %||% 0L)
}

#' @keywords internal
#' @noRd
count_genome_screen <- function(genome) {
  cache <- if (is.list(genome) && is.environment(genome$cache)) genome$cache else NULL
  if (!is.null(cache)) {
    cache[[".screen_count"]] <- genome_screen_count(genome) + 1L
  }
  invisible(NULL)
}

#' @keywords internal
#' @noRd
pair_screen_ok <- function(genome, primer_f, primer_r, family = "kasp", target = NULL) {
  if (is.null(genome)) {
    return(NULL)
  }
  cache <- if (is.list(genome) && is.environment(genome$cache)) genome$cache else NULL
  key <- if (is.null(cache)) {
    NULL
  } else {
    paste(
      "pair_screen", family, primer_f, primer_r,
      if (is.null(target)) "" else paste(target, collapse = ":"),
      sep = "\r"
    )
  }
  if (!is.null(key) && exists(key, envir = cache, inherits = FALSE)) {
    return(get(key, envir = cache, inherits = FALSE))
  }
  count_genome_screen(genome)
  gate <- tryCatch(
    pcr_gate(primer_f, primer_r, genome, family = family, target = target),
    error = function(e) NULL
  )
  out <- if (is.null(gate)) NA else pcr_gate_ok(gate)
  if (!is.null(key)) {
    assign(key, out, envir = cache)
  }
  out
}

#' The schemes whose designer runs the two-pass design (roadmap X)
#'
#' The assembly family screens its leading assay through `pair_screen` in
#' [assemble_kasp_assay()]; the remaining designers screen the pairing they
#' picked (`confirm` in `select_flanking_pair()`, or HRM's widened shortlist).
#' Every scheme here therefore decides on genome-free margins in the first pass
#' and only *moves the winner* in the second, except where
#' `pair_failure_dooms()` makes the failure fatal.  The schemes left out have no
#' genome-free ranking to walk - they read the genome directly (probes, guides,
#' isothermal, multiplex).
#' @return a character vector of scheme ids.
#' @seealso `pair_failure_dooms()`, `pair_screen_ok()`
#' @keywords internal
#' @noRd
two_pass_schemes <- function() {
  c("kasp", "duplex", "asq", "caps", "arms", "hrm", "indel_size", "ssr", "sanger")
}

# `two_pass()` was removed in ZV224: no body named it, and the designers read
# `two_pass_schemes()` where they screen.  A helper with only its test as a
# caller is a copy of the rule, not the rule (ADR 0165).

# The columns every target table carries (an `alt2` keeps a multi-allelic site's
# second ALT, `type` its class, `kind` what the chemistry must read: a
# substitution or an indel; `label` falls back to the panel's `id`; `strand`
# is the strand `ref`/`alt` are written on, normalised by `marker_design_at()`)
target_cols <- function() {
  c("label", "chrom", "pos", "ref", "alt", "alt2", "type", "kind", "strand")
}

# The target kinds a chemistry can be asked to read.
TARGET_KINDS <- c("substitution", "indel")

#' Infer a target's kind from its alleles unless the caller named it
#'
#' `snp` and `indel` are not chemistries: they are what the target *is*.  Two
#' alleles of equal length are a substitution; unequal lengths are an indel
#' (the caller may override `kind`, which the plan then carries to every
#' chemistry).
#' @keywords internal
#' @noRd
target_kind <- function(ref, alt, kind = NULL) {
  ref <- as.character(ref)
  alt <- as.character(alt)
  inferred <- ifelse(nchar(ref) == nchar(alt), "substitution", "indel")
  if (is.null(kind)) {
    kind <- rep(NA_character_, length(ref))
  }
  kind <- as.character(kind)
  fill <- is.na(kind) | !nzchar(kind)
  kind[fill] <- inferred[fill]
  bad <- !(kind %in% TARGET_KINDS)
  if (any(bad)) {
    i <- which(bad)[[1L]]
    abort_msg(gettextf(
      "Target row %d has `kind` = %s; a target kind is \"substitution\" or \"indel\".",
      i, format(kind[[i]])
    ))
  }
  kind
}

#' An empty target table
#' @keywords internal
#' @noRd
empty_targets <- function() {
  tibble::tibble(
    label = character(), chrom = character(), pos = integer(),
    ref = character(), alt = character(), alt2 = character(), type = character(),
    kind = character(), strand = character()
  )
}

#' Refuse a target POS that is not a positive integer
#'
#' Runs on the value the caller gave, before any cast: `as.integer(250.9)` is
#' `250`, so a check that ran afterwards scored a locus nobody named (ADR 0045).
#' @keywords internal
#' @noRd
check_target_pos <- function(pos) {
  bad <- bad_position(pos)
  if (any(bad)) {
    i <- which(bad)[[1L]]
    abort_msg(gettextf(
      "Every target needs a positive integer `pos`; row %d is %s.",
      i, format(pos[[i]])
    ))
  }
  invisible(pos)
}

#' Refuse a target row whose chromosome or alleles cannot name a locus
#'
#' A missing chromosome, or an allele that is not DNA, would reach the designer
#' as `NA` and produce a verdict about a place that does not exist.  The POS is
#' checked earlier, on the value the caller gave (see `check_target_pos()`).
#' @keywords internal
#' @noRd
check_target_loci <- function(x) {
  bad_chrom <- is.na(x$chrom) | !nzchar(x$chrom)
  if (any(bad_chrom)) {
    abort_msg(gettextf(
      "A target has no chromosome name (row %d).", which(bad_chrom)[[1L]]
    ))
  }
  dna <- function(v) !is.na(v) & nzchar(v) & grepl("^[ACGTN]+$", v)
  bad_allele <- !dna(x$ref) | !dna(x$alt)
  if (any(bad_allele)) {
    i <- which(bad_allele)[[1L]]
    abort_msg(gettextf(
      "Target row %d needs DNA alleles in `ref` and `alt` (ACGTN); got %s/%s.",
      i, format(x$ref[[i]]), format(x$alt[[i]])
    ))
  }
  bad_alt2 <- !is.na(x$alt2) & !dna(x$alt2)
  if (any(bad_alt2)) {
    i <- which(bad_alt2)[[1L]]
    abort_msg(gettextf(
      "Target row %d has `alt2` = %s, not a DNA allele (ACGTN).",
      i, format(x$alt2[[i]])
    ))
  }
  bad_strand <- is.na(x$strand) | !(x$strand %in% c("+", "-"))
  if (any(bad_strand)) {
    i <- which(bad_strand)[[1L]]
    abort_msg(gettextf(
      "Target row %d has `strand` = %s; a target strand is \"+\" or \"-\".",
      i, format(x$strand[[i]])
    ))
  }
  same <- x$ref == x$alt
  if (any(same)) {
    abort_msg(gettextf(
      "Target row %d has `ref` equal to `alt` (%s); that is not a variant.",
      which(same)[[1L]], x$ref[[which(same)[[1L]]]]
    ))
  }
  invisible(x)
}

#' Normalise a target table (derive a `label` if absent)
#' @keywords internal
#' @noRd
normalise_targets <- function(x) {
  x <- tibble::as_tibble(x)
  need_cols(x, c("chrom", "pos", "ref", "alt"), arg = "targets")
  x$chrom <- as.character(x$chrom)
  check_target_pos(x$pos)
  x$pos <- as.integer(x$pos)
  x$ref <- toupper(as.character(x$ref))
  x$alt <- toupper(as.character(x$alt))
  if (!"label" %in% names(x)) {
    x$label <- if ("id" %in% names(x)) {
      as.character(x$id)
    } else {
      glue::glue("{x$chrom}:{x$pos} {x$ref}>{x$alt}")
    }
  }
  if (!"alt2" %in% names(x)) x$alt2 <- NA_character_
  x$alt2 <- as.character(x$alt2)
  if (!"type" %in% names(x)) x$type <- NA_character_
  if (!"kind" %in% names(x)) x$kind <- NA_character_
  x$kind <- target_kind(x$ref, x$alt, x$kind)
  if (!"strand" %in% names(x)) x$strand <- "+"
  x$strand <- as.character(x$strand)
  check_target_loci(x[, target_cols()])
}

#' One row (or a table) of target loci for [marker_targets()]
#' @keywords internal
#' @noRd
target_rows <- function(chrom, pos, ref, alt, alt2 = NULL, data, type, label,
                        kind = NULL, strand = "+") {
  if (!is.null(data)) {
    return(normalise_targets(data))
  }
  if (is.null(chrom) || is.null(pos) || is.null(ref) || is.null(alt)) {
    abort_msg("Give `chrom`, `pos`, `ref`, `alt`, or a `data` table.")
  }
  check_target_pos(pos)
  out <- tibble::tibble(
    chrom = as.character(chrom), pos = as.integer(pos),
    ref = toupper(as.character(ref)), alt = toupper(as.character(alt))
  )
  out$label <- if (is.null(label)) {
    glue::glue("{out$chrom}:{out$pos} {out$ref}>{out$alt}")
  } else {
    as.character(label)
  }
  out$alt2 <- if (is.null(alt2)) NA_character_ else toupper(as.character(alt2))
  out$type <- if (is.null(type)) NA_character_ else as.character(type)
  out$kind <- target_kind(out$ref, out$alt, kind)
  out$strand <- as.character(strand)
  check_target_loci(out[, target_cols()])
}

#' A plan layer (internal; layers are added with `+`)
#' @keywords internal
#' @noRd
marker_layer <- function(apply, label, constructor = label,
                         records = function(plan) list()) {
  structure(
    list(apply = apply, label = label, constructor = constructor, records = records),
    class = "marker_layer"
  )
}

#' Start a marker-design plan
#'
#' The base of the grammar, like `ggplot()`.  Add layers with `+`:
#' [marker_targets()] (which loci), [marker_context()] (variants / haplotypes the
#' design should know about) and [marker_tech()] (which chemistries are available,
#' and how expensive each is).  Then [marker_solve()] runs the design.
#'
#' The plan is a plain list: it is cheap to build, print and inspect, and it
#' carries no results until you solve it.
#' @param genome a `marker_genome` or `DNAStringSet` (see [marker_genome()]).
#' @param targets optional target table (`chrom`, `pos`, `ref`, `alt`, and an
#'   optional `label`/`type`) to seed the plan; otherwise add them with
#'   [marker_targets()].
#' @param region optional region: a `GRanges`, or a data frame with `chrom`,
#'   `start`, `end`, that may name several intervals on several chromosomes.
#'   At solve time it expands to every variant the context places inside any of
#'   them, so the plan sweeps sites x chemistries without a target list
#'   (roadmap Y2.1, ADR 0230); a variant outside every interval is never a
#'   target, and a `ref == alt` row is the reference allele, not a target.
#' @details Add [marker_context()] with `depth =` to weight each genotype by its
#'   sequencing depth, so low-confidence calls are dropped before design (Y5.3).
#' @return a `marker_plan`.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' plan <- marker_plan(genome) +
#'   marker_targets(loci) +
#'   marker_tech(preset = "lab")
#' plan
#' @family plan
#' @export
marker_plan <- function(genome, targets = NULL, region = NULL) {
  if (is.null(genome)) {
    abort_msg("`genome` is required (see marker_genome()).")
  }
  out <- structure(
    list(
      genome = genome,
      targets = if (is.null(targets)) empty_targets() else normalise_targets(targets),
      region = if (is.null(region)) NULL else normalise_region(region),
      variants = NULL, haplotypes = NULL, depth = NULL, avoid = NULL,
      schemes = NULL, costs = NULL, exclude = NULL, task = "any",
      kind = NULL, preset = NULL,
      traps = NULL, trap_policy = "reject", trap_max_mismatch = 1L,
      allow_linked_targets = FALSE, ld_min = NULL, maf_min = NULL,
      crate = NULL, layers = list()
    ),
    class = "marker_plan"
  )
  # a plan seeded with targets/region already carries those inputs
  out$layers <- plan_seed_layers(out)
  out
}

#' Add target loci to a plan
#'
#' A target layer: either a table (`data=`, e.g. [marker_example()] or your own),
#' or explicit columns.  Added twice, the rows accumulate (so several
#' [marker_targets()] layers compose).
#' @param data a target table (`chrom`, `pos`, `ref`, `alt`; optional `label`,
#'   `type`, `alt2`, `strand`, `id`) used instead of the explicit columns.
#' @param chrom,pos,ref,alt one or more loci (vectors, recycled).
#' @param alt2 optional second ALT for a multi-allelic site (`alt = "A"`,
#'   `alt2 = "C"`).  The site is then degenerate: one ALT primer with an IUPAC
#'   3' base covers every ALT, so it is still one design.
#' @param kind what the target is: `"substitution"` or `"indel"`.  Omitted, it
#'   is inferred from the allele lengths (equal = substitution, unequal = indel)
#'   and stored on the plan, so every chemistry reads the same target kind.
#' @param strand strand the `ref`/`alt` alleles are written on (`"+"` or
#'   `"-"`); a minus-strand locus is reverse-complemented before design.
#' @return a plan layer (add it with `+`).  Crate policy (linked candidates, LD
#'   and MAF bounds, a locus dossier) lives in [marker_crate_policy()].
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' marker_plan(genome) + marker_targets(loci)
#' marker_plan(genome) +
#'   marker_targets(chrom = loci$chrom, pos = as.integer(loci$pos), ref = loci$ref, alt = loci$alt)
#' @family plan
#' @export
marker_targets <- function(data = NULL, chrom = NULL, pos = NULL, ref = NULL,
                           alt = NULL, alt2 = NULL, kind = NULL,
                           strand = "+") {
  marker_layer(
    function(plan) {
      probe <- if (is.character(data) && length(data) == 1L) {
        crate_input(data, "targets")$data
      } else {
        data
      }
      if (
        !is.null(probe) && is.data.frame(probe) &&
          all(c("locus", "chrom", "pos", "ref", "alt") %in% names(probe)) &&
          (
            all(c("population", "genome_build", "gwas_run") %in% names(probe)) ||
              any(c("ld_r2", "maf") %in% names(probe))
          )
      ) {
        return(crate_target_layer(plan, data))
      }
      plan$targets <- dplyr::bind_rows(
        plan$targets,
        target_rows(chrom, pos, ref, alt, alt2, data, NULL, NULL, kind, strand)
      )
      plan
    },
    label = "targets",
    constructor = "marker_targets",
    records = function(plan) {
      list(targets = list(
        n = nrow(plan$targets),
        labels = if ("label" %in% names(plan$targets)) {
          as.character(utils::head(plan$targets$label, 5L))
        } else {
          character(0)
        }
      ))
    }
  )
}

#' Add crate target policy to a plan
#'
#' A policy layer: how the plan treats a GWAS locus and its candidates when
#' [marker_crate()] exports the record.  `dossier` is evidence attached to the
#' GWAS locus table; add this layer before or after [marker_targets()] — a
#' dossier added later is attached to the GWAS context already in the plan.
#' @param allow_linked_targets when `TRUE`, a crate target whose lead assay is
#'   not usable is retried on the next-ranked linked candidate.  This is target
#'   policy, so it belongs in the plan, not in [marker_crate()].
#' @param ld_min,maf_min optional inclusive lower bounds on LD r2 and MAF for a
#'   crate candidate.  A bound on an unmeasured value refuses the candidate.
#' @param dossier optional locus dossier (`locus`, `gene`, `source`,
#'   `source_version`, `retrieved_at`, `confidence`) carried by the plan for the
#'   crate record.  It is evidence, not a filter.
#' @return a plan layer (add it with `+`).
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' marker_plan(genome) +
#'   marker_crate_policy(ld_min = 0.8, maf_min = 0.05) +
#'   marker_targets(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
#' @family plan
#' @export
marker_crate_policy <- function(allow_linked_targets = FALSE, ld_min = NULL,
                                maf_min = NULL, dossier = NULL) {
  marker_layer(
    function(plan) {
      crate_check_bound(ld_min, "ld_min")
      crate_check_bound(maf_min, "maf_min")
      if (isTRUE(allow_linked_targets)) plan$allow_linked_targets <- TRUE
      if (!is.null(ld_min)) plan$ld_min <- ld_min
      if (!is.null(maf_min)) plan$maf_min <- maf_min
      if (!is.null(dossier)) {
        if (!is.null(plan$crate$gwas)) {
          plan <- crate_set_dossier(plan, dossier)
        } else {
          plan$crate$dossier_arg <- dossier
        }
      }
      plan
    },
    label = "crate policy",
    constructor = "marker_crate_policy",
    records = function(plan) {
      candidates <- plan$crate$variants
      list(linked = list(
        allow = isTRUE(plan$allow_linked_targets),
        candidates = if (is.data.frame(candidates)) nrow(candidates) else 0L,
        ld_min = plan$ld_min,
        maf_min = plan$maf_min
      ))
    }
  )
}

# An avoid set enters the objective as rows the designer can place in the
# window: a position and the base to substitute.  A set of sequences has no
# offsets, so it belongs to the trap layer, which aligns it to the target.
check_avoid <- function(avoid) {
  if (!is.data.frame(avoid)) {
    abort_msg("`avoid` must be a data frame of variants or sequences.")
  }
  if (!all(c("pos", "alt") %in% names(avoid))) {
    abort_msg(c(
      "`avoid` must be a variant table with `pos` and `alt`.",
      "i" = "Homolog or paralog sequences go to `marker_traps()`, which aligns them to the target window."
    ))
  }
  bad <- is.na(suppressWarnings(as.integer(avoid$pos)))
  if (any(bad)) {
    abort_msg("`avoid$pos` must be whole numbers: {sum(bad)} row(s) are not.")
  }
  if (any(is.na(as.character(avoid$alt)))) {
    abort_msg("`avoid$alt` must carry a base for every row.")
  }
  invisible(avoid)
}

#' Add variant / haplotype context to a plan
#'
#' The design should know what else is polymorphic where it works: `variants`
#' lets it count and weight other variants under a primer, `haplotypes` (a tidy
#' haplotype table, see [assemble_kasp_assay()]) lets it bake co-segregating
#' sites into an ALT primer and mark a design as linkage-dependent.
#' @param variants a tidy variant table (`chrom`, `pos`, and either `alt` or
#'   `ref_genome`; optional `pop_freq`), e.g. from [ensembl_variants()].
#' @param haplotypes a tidy haplotype table (`haplotype`, `freq`, `chrom`,
#'   `pos`, `ref`, `alt`).
#' @param avoid an off set the design must discriminate against: a haplotype
#'   table (other alleles of the locus) or a `homolog_set` (sequences).  It is a
#'   term of the objective, not a post-hoc verdict: an allele under the AS
#'   primer's footprint lowers `discrimination` or removes the candidate
#'   (ADR 0228).  `NULL` leaves the number unchanged.
#' @param depth optional per-site sequencing depth: a VCF path (read with
#'   [read_variant_depth()]) or a table with `chrom`, `pos`, `depth` (and
#'   optional `alt_depth`/`genotype`).  Stored as the plan's `depth` table after
#'   [variant_confidence()], so the solver can gate low-confidence calls.
#' @param min_depth,min_weight passed to [variant_confidence()] (`3L` and `0.5`).
#' @return a plan layer (add it with `+`).
#' @examples
#' \dontrun{
#' genome <- ath_genome()
#' marker_plan(genome) + marker_context(variants = ensembl_variants("Chr4", 268901, 271503))
#' }
#' marker_plan(Biostrings::DNAStringSet(c(Chr1 = "ACGTACGTACGTACGT"))) +
#'   marker_context(
#'     variants = tibble::tibble(chrom = "Chr1", pos = 1L, ref = "A", alt = "C"),
#'     depth = tibble::tibble(chrom = "Chr1", pos = 1L, depth = 10L, alt_depth = 0L, genotype = "0/0")
#'   )
#' @family plan
#' @export
marker_context <- function(variants = NULL, haplotypes = NULL,
                           depth = NULL, avoid = NULL,
                           min_depth = 3L, min_weight = 0.5) {
  marker_layer(
    function(plan) {
      if (!is.null(variants)) plan$variants <- variants
      if (!is.null(haplotypes)) plan$haplotypes <- haplotypes
      if (!is.null(avoid)) plan$avoid <- check_avoid(avoid)
      if (!is.null(depth)) {
        depth_tbl <- if (is.character(depth) && length(depth) == 1L && !is.na(depth) && nzchar(depth)) {
          read_variant_depth(depth)
        } else {
          depth
        }
        depth_tbl <- variant_confidence(depth_tbl, min_depth = min_depth, min_weight = min_weight)
        attr(depth_tbl, "min_depth") <- min_depth
        attr(depth_tbl, "min_weight") <- min_weight
        plan$depth <- depth_tbl
      }
      plan
    },
    label = "context",
    constructor = "marker_context",
    records = function(plan) {
      out <- list()
      if (!is.null(variants)) {
        out$variants <- list(n = if (is.data.frame(variants)) nrow(variants) else length(variants))
      }
      if (!is.null(haplotypes)) {
        out$haplotypes <- list(
          n = if (is.data.frame(haplotypes)) nrow(haplotypes) else length(haplotypes),
          haplotypes = if (is.data.frame(haplotypes) && "haplotype" %in% names(haplotypes)) {
            length(unique(as.character(haplotypes$haplotype)))
          } else {
            NA_integer_
          }
        )
      }
      if (!is.null(depth)) {
        # the solver reads the normalised table, so its extra columns and the
        # confidence bounds are what this layer actually handed over
        out$depth <- list(
          n = if (is.data.frame(plan$depth)) nrow(plan$depth) else length(plan$depth),
          min_depth = attr(plan$depth, "min_depth"),
          min_weight = attr(plan$depth, "min_weight")
        )
      }
      if (!is.null(avoid)) out$avoid <- list(n = nrow(avoid))
      out
    }
  )
}

#' What the deprecated ids in a scheme vector ask for
#'
#' A vector may mix canonical and deprecated ids.  The kinds/presets an alias
#' names are returned once; two conflicting kinds are a refusal, not a silent
#' choice (wave 2026-12-12 #3, item 6).
#' @param schemes a character vector of scheme ids, or `NULL`.
#' @return a list: `kind`, `preset` (each `NULL` when unnamed).
#' @keywords internal
#' @noRd
scheme_alias_meta <- function(schemes) {
  if (is.null(schemes)) {
    return(list(kind = NULL, preset = NULL))
  }
  a <- scheme_aliases()
  i <- match(as.character(schemes), a$alias)
  kind <- unique(a$kind[i][!is.na(a$kind[i])])
  preset <- unique(a$preset[i][!is.na(a$preset[i])])
  if (length(kind) > 1L) {
    abort_msg(
      "The deprecated schemes you named ask for two target kinds ({paste(kind, collapse = ', ')}); ",
      "name the chemistry and put the kind on marker_targets().",
      class = "marker_kind_conflict"
    )
  }
  list(
    kind = if (length(kind)) kind[[1L]] else NULL,
    preset = if (length(preset)) preset[[1L]] else NULL
  )
}

#' Declare which chemistries a plan may use, and their costs
#'
#' The tech layer.  `schemes` is an allow-list (leaving it unset means every
#' designable scheme); `preset` names a bundle (`KASP_TECH_PRESETS`); `exclude`
#' drops schemes from the allowed set.  `costs` is a cost schema - a relative
#' effort per chemistry, bigger meaning harder - and the solver walks the allowed
#' schemes cheapest-first, stopping at the first that designs.
#'
#' A chemistry is "available" if its designer is installed (see [marker_schemes()]);
#' a custom chemistry you wrote as `design_<name>_marker()` + `scheme_def_<name>()`
#' is discovered automatically and can be named here like any other.
#' @param schemes scheme ids to allow (see [marker_schemes()]); `NULL` = all.
#'   The deprecated ids `snp`, `indel`, `multi`, `lax` map to `kasp` with their
#'   target kind / preset and warn once.
#' @param costs a named cost per scheme, e.g. [marker_costs()]; `NULL` = defaults.
#' @param preset a bundle name in `KASP_TECH_PRESETS` (`"kasp"`, `"gel"`,
#'   `"lab"`, `"field"`, or `"lax"` for the relaxed haplotype ladder).
#' @param exclude scheme ids to drop from the allowed set.
#' @param task "any", "codominant" or "dominant": narrows the ladder to the
#'   chemistries that answer that zygosity question (see [marker_schemes_for()]).
#' @param priors a table from [marker_priors()] with `outcomes = `; it moves a
#'   scheme with more laboratory successes ahead of one with more failures.
#'   Ordering only: no scheme is dropped and no verdict changes.
#' @return a plan layer (add it with `+`).
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' marker_plan(genome) + marker_tech(preset = "lab", costs = marker_costs(hrm = 1.2))
#' @family plan
#' @export
marker_tech <- function(schemes = NULL, costs = NULL, preset = NULL, exclude = NULL,
                        priors = NULL, task = c("any", "codominant", "dominant")) {
  task <- match.arg(task)
  # the deprecated ids are read here, before the task narrowing rewrites
  # `schemes`: their kind/preset is what they actually name
  alias <- scheme_alias_meta(schemes)
  # a zygosity task narrows the ladder before anything else reads it: a
  # presence/absence screen must not land on a zygosity-calling chemistry by
  # accident, and an explicitly named scheme outside the task is a refusal, not
  # a silent drop (ADR 0229)
  if (!identical(task, "any")) {
    allowed <- marker_schemes_for(task)$scheme
    if (is.null(schemes)) {
      schemes <- allowed
    } else {
      picked <- intersect(as_scheme_ids(schemes), allowed)
      if (!length(picked)) {
        abort_msg(gettextf(
          "No scheme in `schemes` answers the `%s` task. See marker_schemes_for().",
          task
        ))
      }
      schemes <- picked
    }
  }
  schemes <- as_scheme_ids(schemes)
  exclude <- if (is.null(exclude)) NULL else as_scheme_ids(exclude)
  # `costs` and `priors` below name their unknown ids; `exclude` did not, and
  # `plan_schemes()` judges only what survives the drop, so a misspelt
  # exclusion read as "that scheme was never allowed".
  unknown <- setdiff(c(schemes, exclude), marker_schemes()$scheme)
  if (length(unknown)) {
    abort_msg(gettextf(
      "Unknown scheme(s): %s. See marker_schemes().",
      paste(unknown, collapse = ", ")
    ))
  }
  if (!is.null(priors)) {
    if (!is.data.frame(priors) || !all(c("scheme", "works", "fails") %in% names(priors))) {
      abort_msg("`priors` must be a table from marker_priors(outcomes = ).")
    }
    priors$scheme <- vapply(
      as.character(priors$scheme),
      function(s) resolve_scheme(s)$scheme,
      character(1),
      USE.NAMES = FALSE
    )
    unknown <- setdiff(as.character(priors$scheme), marker_schemes()$scheme)
    if (length(unknown)) {
      abort_msg(gettextf(
        "Unknown scheme(s) in `priors`: %s. See marker_schemes().",
        paste(unknown, collapse = ", ")
      ))
    }
    bad <- !is.numeric(priors$works) || !is.numeric(priors$fails)
    if (!bad) {
      bad <- any(
        !is.finite(priors$works) | priors$works < 0 |
          !is.finite(priors$fails) | priors$fails < 0
      )
    }
    if (bad) {
      abort_msg("`priors$works` and `priors$fails` must be finite, non-negative counts.")
    }
  }
  if (!is.null(costs)) {
    if (!is.numeric(costs) || is.null(names(costs)) || any(!nzchar(names(costs)))) {
      abort_msg("`costs` must be a named numeric vector (see marker_costs()).")
    }
    unknown <- setdiff(names(costs), names(KASP_TECH_COSTS))
    if (length(unknown)) {
      abort_msg(gettextf(
        "Unknown chemistry cost(s): %s. Known schemes: %s.",
        paste(unknown, collapse = ", "), paste(names(KASP_TECH_COSTS), collapse = ", ")
      ))
    }
    if (any(!is.finite(costs) | costs < 0)) {
      abort_msg("Every cost must be one finite, non-negative number.")
    }
  }
  if (!is.null(preset)) {
    preset <- match.arg(preset, names(KASP_TECH_PRESETS))
    schemes <- KASP_TECH_PRESETS[[preset]]
  }
  marker_layer(
    function(plan) {
      if (!is.null(schemes)) plan$schemes <- schemes
      if (!is.null(costs)) plan$costs <- costs
      if (!is.null(exclude)) plan$exclude <- exclude
      if (!is.null(priors)) plan$priors <- priors
      # the deprecated id's kind/preset is what it meant; an explicit `preset`
      # wins over the alias's preset
      if (!is.null(alias$kind)) plan$kind <- alias$kind
      chosen_preset <- if (!is.null(preset)) preset else alias$preset
      if (!is.null(chosen_preset)) plan$preset <- chosen_preset
      # the zygosity task narrowed the ladder above; keep it on the plan, or a
      # reader cannot tell why a chemistry is absent
      plan$task <- task
      plan
    },
    label = "tech",
    constructor = "marker_tech",
    records = function(plan) {
      out <- list()
      tech_given <- !is.null(schemes) || !is.null(costs) || !is.null(exclude) ||
        !is.null(preset) || !identical(task, "any")
      if (tech_given) {
        out$tech <- list(
          schemes = plan$schemes,
          task = plan$task,
          costs = names(plan$costs),
          exclude = plan$exclude
        )
      }
      if (!is.null(priors)) out$priors <- list(n = nrow(priors))
      out
    }
  )
}

#' Check the trap mismatch budget (one non-negative whole number)
#' @keywords internal
#' @noRd
check_trap_max_mismatch <- function(x) {
  bad <- length(x) != 1L || !is.numeric(x) || is.na(x) ||
    x < 0 || x != floor(x)
  if (bad) {
    abort_msg("`trap_max_mismatch` must be one non-negative whole number; got {format(x)}.")
  }
  as.integer(x)
}

#' Normalise a traps layer to one named set per target
#'
#' ADR 0226: the historical `homolog_set` (or any table with `sequence`) stays
#' plan-scoped under `"*"`; a named list, or a table with `target_id`, is
#' target-scoped.  Keeping the field a named list means [marker_apply_traps()]
#' can resolve target first and `"*"` second without a second plan field.
#' @keywords internal
#' @noRd
normalise_traps <- function(traps) {
  if (is.null(traps)) {
    return(NULL)
  }
  if (is.list(traps) && !is.data.frame(traps)) {
    nms <- names(traps)
    if (!length(traps)) {
      return(list())
    }
    if (is.null(nms) || anyNA(nms) || any(!nzchar(nms))) {
      abort_msg("`traps` given as a list must name every target id (names cannot be empty).")
    }
    if (anyDuplicated(nms)) {
      abort_msg("`traps` repeats target id(s): {.val {unique(nms[duplicated(nms)])}}.")
    }
    for (nm in nms) {
      need_cols(traps[[nm]], "sequence", arg = paste0("traps[[\"", nm, "\"]]"))
    }
    return(traps)
  }
  if (!is.data.frame(traps)) {
    abort_msg("`traps` must be a data frame or a named list of data frames.")
  }
  if ("target_id" %in% names(traps)) {
    need_cols(traps, c("target_id", "sequence"), arg = "traps")
    ids <- as.character(traps$target_id)
    if (anyNA(ids) || any(!nzchar(ids))) {
      abort_msg("`traps$target_id` cannot be empty or `NA`.")
    }
    return(split(traps, ids))
  }
  need_cols(traps, "sequence", arg = "traps")
  list("*" = traps)
}

#' Resolve a traps list to one set for the legacy global wrapper
#' @keywords internal
#' @noRd
global_traps <- function(sets) {
  if (is.null(sets) || !length(sets)) {
    return(NULL)
  }
  if (!is.null(sets[["*"]])) {
    return(sets[["*"]])
  }
  if (length(sets) == 1L) {
    return(sets[[1L]])
  }
  dplyr::bind_rows(sets)
}

#' Screen the plan's primers against competitive homologs
#'
#' The traps layer.  A designed primer that anneals to a near-identical copy
#' (homeolog or paralog) can report the wrong allele, so the plan can carry the
#' copies found by [competitive_homologs()] and screen every KASP assay against
#' them.  The layer only stores the set and the mismatch budget; the verdict
#' policy is a separate layer, [marker_trap_policy()], and [marker_solve()]
#' applies both.
#'
#' `traps` may be one plan-scoped `homolog_set` (the historical form, stored
#' under `"*"`) or target-scoped sets: a named list keyed by target id, or a
#' table with `target_id` and `sequence` (ADR 0226).  A target with its own set
#' is screened only against that set; every other target falls back to `"*"`.
#' `traps = NULL` (the default) leaves the screen off, so a plan without this
#' layer keeps every earlier verdict.
#' @param traps optional `homolog_set` from [competitive_homologs()], a named
#'   list of such sets, or a data frame with `target_id` and `sequence`;
#'   `NULL` disables the screen.
#' @param max_mismatch largest number of mismatches still counted as a trap hit
#'   (default `1`).
#' @return a plan layer (add it with `+`).
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' marker_plan(genome) + marker_traps()
#' @family plan
#' @export
marker_traps <- function(traps = NULL, max_mismatch = 1L) {
  traps <- normalise_traps(traps)
  max_mismatch <- check_trap_max_mismatch(max_mismatch)
  marker_layer(
    function(plan) {
      if (!is.null(plan$traps) && !identical(plan$traps, traps)) {
        abort_msg(
          "A plan carries two `marker_traps()` layers with different sets; ",
          "one target has one trap set (ADR 0226)."
        )
      }
      plan$traps <- traps
      plan$trap_max_mismatch <- max_mismatch
      plan
    },
    label = "traps",
    constructor = "marker_traps",
    records = function(plan) {
      sets <- plan$traps %||% list()
      list(traps = list(
        sets = length(sets),
        copies = sum(vapply(
          sets, function(x) if (is.data.frame(x)) nrow(x) else 0L, integer(1)
        )),
        engine = "homolog_trap_hits",
        method = "vmatchPattern",
        max_mismatch = plan$trap_max_mismatch
      ))
    }
  )
}

#' Decide what a trap hit does to a plan's verdict
#'
#' The trap-policy layer, paired with [marker_traps()].  `"reject"` makes a
#' marker that hits a trap unusable (the solver then tries the next chemistry),
#' `"penalise"` keeps it but marks it `"warn"`, and `"report"` only records the
#' hit.  The policy is read by [marker_solve()]; it does not change anything
#' unless a traps layer supplied a non-empty set.
#' @param policy what a trap hit does: `"reject"`, `"penalise"` or `"report"`.
#' @return a plan layer (add it with `+`).
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' marker_plan(genome) + marker_trap_policy("report")
#' @family plan
#' @export
marker_trap_policy <- function(policy = c("reject", "penalise", "report")) {
  policy <- match.arg(policy)
  marker_layer(
    function(plan) {
      plan$trap_policy <- policy
      plan
    },
    label = "trap_policy",
    constructor = "marker_trap_policy",
    records = function(plan) list(policies = list(trap_policy = plan$trap_policy))
  )
}

#' A cost schema for the chemistries
#'
#' Returns the default relative-cost vector, optionally overridden.  Bigger means
#' harder: the solver will not run a more expensive chemistry when a cheaper one
#' already designs the target.  Overriding `snp = 1, caps = 10` says "KASP is ten
#' times easier than a CAPS assay" - so a KASP win pre-empts the CAPS search.
#' @param ... named cost overrides, e.g. `marker_costs(hrm = 1.2, caps = 8)`.
#' @return a named numeric vector (one cost per scheme).
#' @examples
#' marker_costs()
#' marker_costs(hrm = 1.2)
#' @family plan
#' @export
marker_costs <- function(...) {
  ov <- c(...)
  if (length(ov) && (is.null(names(ov)) || any(!nzchar(names(ov))))) {
    abort_msg("`...` must be named costs, e.g. marker_costs(hrm = 1.2).")
  }
  base <- KASP_TECH_COSTS
  unknown <- setdiff(names(ov), names(base))
  if (length(unknown)) {
    abort_msg(gettextf(
      "Unknown chemistry cost(s): %s. Known schemes: %s.",
      paste(unknown, collapse = ", "), paste(names(base), collapse = ", ")
    ))
  }
  if (length(ov) && (!is.numeric(ov) || any(!is.finite(ov) | ov < 0))) {
    abort_msg("Every cost must be one finite, non-negative number.")
  }
  base[names(ov)] <- as.numeric(ov)
  base
}

#' @export
"+.marker_plan" <- function(e1, e2) {
  if (!inherits(e2, "marker_layer")) {
    abort_msg(
      paste0(
        "Only marker_*() layers (marker_targets(), marker_context(), ",
        "marker_tech(), marker_traps(), marker_trap_policy()) can be added ",
        "to a marker_plan."
      )
    )
  }
  out <- e2$apply(e1)
  append_plan_layers(out, e2$constructor, e2$records(out))
}

#' @export
print.marker_plan <- function(x, ...) {
  n <- nrow(x$targets)
  cat(glue::glue(
    "<marker_plan> {n} target(s); layers: {paste(plan_layer_names(x), collapse = ' + ')}\n"
  ))
  if (!is.null(x$region)) {
    ranges <- paste0(
      x$region$chrom, ":", x$region$start, "-", x$region$end,
      collapse = ", "
    )
    cat(glue::glue("  region: {ranges}\n"))
  }
  chain <- plan_chain_of(x)
  if (length(chain)) {
    cat(glue::glue("  chain: {paste(names(chain), collapse = ', ')}\n"))
  }
  if (n) {
    print(utils::head(x$targets[, c("label", "chrom", "pos", "ref", "alt")], 8L))
  }
  tech <- if (is.null(x$schemes)) "all designable" else paste(x$schemes, collapse = ", ")
  cat(glue::glue("  context: {if (is.null(x$variants)) 'none' else 'variants'}", "\n"))
  cat(glue::glue("  tech: {tech}", "\n"))
  invisible(x)
}

#' The schemes a plan may try, cheapest first
#'
#' Resolves the tech layer to an ordered character vector: the allowed schemes
#' (explicit, preset, or every designable scheme), minus any `exclude`, ordered by
#' cost ascending (ties keep registry order).
#' @keywords internal
#' @noRd
plan_schemes <- function(plan) {
  allowed <- plan$schemes
  if (is.null(allowed)) allowed <- per_locus_schemes()
  allowed <- vapply(allowed, function(s) resolve_scheme(s)$scheme, character(1), USE.NAMES = FALSE)
  exclude <- if (is.null(plan$exclude)) {
    NULL
  } else {
    vapply(plan$exclude, function(s) resolve_scheme(s)$scheme, character(1), USE.NAMES = FALSE)
  }
  allowed <- setdiff(allowed, exclude)
  unknown <- setdiff(allowed, marker_schemes()$scheme)
  if (length(unknown)) {
    cli::cli_abort(glue::glue(
      gettext("Unknown scheme(s) in the plan: {paste(unknown, collapse = ', ')}; see marker_schemes().")
    ))
  }
  costs <- plan$costs %||% KASP_TECH_COSTS
  cost <- unname(costs[allowed])
  cost[is.na(cost)] <- Inf
  # a prior orders the attempts, it does not remove one: each net success
  # halves the effective cost and each net failure doubles it.  The verdict is
  # unchanged because every scheme is still tried.
  if (!is.null(plan$priors) && nrow(plan$priors)) {
    net <- plan$priors$works - plan$priors$fails
    adj <- stats::setNames(as.numeric(net), plan$priors$scheme)[allowed]
    adj[is.na(adj)] <- 0
    cost <- cost * ifelse(adj > 0, 1 / (1 + adj), 1 + pmax(-adj, 0))
  }
  reg <- marker_schemes()$scheme
  allowed[order(cost, match(allowed, reg))]
}
