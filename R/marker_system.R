#' Design one marker system over every allele at a locus
#'
#' A single allele-design call answers one REF/ALT question.  A breeding panel
#' needs the other question: given every allele at this locus, the chemistries
#' the lab can run and the homologs that must stay dark, return markers that
#' tell the alleles apart.  This is a composition over the plan grammar
#' (ADR 0229): it builds the same layer stack a user would, designs one biallelic
#' marker per non-reference allele, and then reconciles the arms into a matrix.
#'
#' @param alleles a table with one row per allele: `allele`, `chrom`, `pos`,
#'   `ref`, `alt` and optional `role` (`"ref"`, `"alt"`, `"avoid"`).  Exactly one
#'   `ref` row is required; `alt == ref` marks it.  An `avoid` row is an allele
#'   the system must not amplify but does not have to call.
#' @param chemistries the allow-list [marker_tech()] takes (`NULL` = every
#'   scheme).
#' @param context a `marker_plan` carrying the genome and context layers
#'   (`variants`, `haplotypes`, `depth`, `avoid`).  A plan that already carries
#'   targets, tech or traps is refused: one source of truth per layer.
#' @param traps the set [marker_traps()] accepts.
#' @param policy one of `"reject"`, `"penalise"`, `"report"` (see
#'   [marker_trap_policy()]).
#' @param task `"any"`, `"codominant"` or `"dominant"`: narrows `chemistries`
#'   through [marker_schemes_for()], so a presence/absence screen does not land
#'   on a zygosity-calling chemistry by accident.
#' @param ... passed to [marker_solve()] (`flank`, `cores`, `BPPARAM`, ...).
#' @return a list of class `marker_system`: `system` (one row per allele),
#'   `designs` (per allele), `ref_arm`, `com`, `allele_matrix` (allele x arm
#'   product widths), `compatibility` (the one-tube dimer table) and
#'   `uncovered`.
#' @family plan
#' @export
design_system <- function(alleles, chemistries = NULL, context = NULL,
                          traps = NULL, policy = c("reject", "penalise", "report"),
                          task = c("any", "codominant", "dominant"), ...) {
  policy <- match.arg(policy)
  task <- match.arg(task)
  al <- normalise_system_alleles(alleles)
  if (is.null(context) || !inherits(context, "marker_plan")) {
    abort_msg("`context` must be a marker_plan carrying the genome (see marker_plan()).")
  }
  # a fresh marker_plan() holds an empty `targets` table, so "already carries"
  # means non-empty, not non-NULL: the system sets targets, schemes and traps
  carries <- function(x) {
    if (is.null(x)) {
      return(FALSE)
    }
    if (is.data.frame(x)) nrow(x) > 0L else length(x) > 0L
  }
  for (layer in c("targets", "schemes", "traps")) {
    if (carries(context[[layer]])) {
      abort_msg(gettextf(
        "`context` already carries `%s`; the system sets that layer itself.",
        layer
      ))
    }
  }
  genome <- context$genome
  if (is.null(genome)) {
    abort_msg("`context` has no genome; build it with marker_plan(genome).")
  }

  # not `ref`/`alt`: those names are also tibble columns below, and the mask
  # would shadow the table with the column halfway through the tibble()
  ref_row <- al[al$role == "ref", , drop = FALSE]
  alt_rows <- al[al$role != "ref", , drop = FALSE]
  if (nrow(ref_row) != 1L) {
    abort_msg("`alleles` must carry exactly one row with role \"ref\" (alt == ref).")
  }
  if (!nrow(alt_rows)) {
    abort_msg("`alleles` must carry at least one non-reference allele.")
  }

  # every alt becomes one biallelic target; the off set is every other allele
  # (including the avoid rows), which is ADR 0228 with the tables the package
  # already normalises
  targets <- tibble::tibble(
    chrom = alt_rows$chrom, pos = alt_rows$pos,
    ref = ref_row$ref[[1L]], alt = alt_rows$alt, label = alt_rows$allele
  )
  avoid <- tibble::tibble(
    haplotype = al$allele, freq = NA_real_, chrom = al$chrom,
    pos = al$pos, ref = al$ref, alt = al$alt
  )
  avoid <- avoid[avoid$alt != avoid$ref, , drop = FALSE]

  # one design per non-reference allele: the avoid table must not contain the
  # target allele itself, and one plan carries one avoid layer, so the loop is
  # over plans, not over the targets of one plan
  runs <- lapply(seq_len(nrow(alt_rows)), function(i) {
    avoid_i <- avoid[avoid$haplotype != alt_rows$allele[[i]], , drop = FALSE]
    p <- marker_plan(genome) + marker_targets(targets[i, , drop = FALSE])
    if (!is.null(context$variants) || !is.null(context$haplotypes) ||
      !is.null(context$depth)) {
      p <- p + marker_context(
        variants = context$variants, haplotypes = context$haplotypes,
        depth = context$depth
      )
    }
    if (nrow(avoid_i)) {
      p <- p + marker_context(avoid = avoid_i)
    }
    p <- p + marker_tech(schemes = chemistries, task = task)
    if (!is.null(traps)) {
      p <- p + marker_traps(traps) + marker_trap_policy(policy)
    }
    list(plan = p, run = marker_solve(p, ...))
  })
  plan <- runs[[1L]]$plan
  rep <- dplyr::bind_rows(lapply(runs, function(r) r$run$report))

  designs <- rep$marker
  names(designs) <- rep$label
  ok <- vapply(designs, function(m) !is.null(m), logical(1))

  # the shared REF arm and COM: the reference allele's design is the anchor
  anchor <- designs[ok][[1L]]
  ref_arm <- anchor$assay$as_ref[[1L]]
  com <- anchor$assay$com[[1L]]

  windows <- system_windows(anchor, al)
  matrix <- system_allele_matrix(windows, designs[ok], ref_arm, com)
  pool <- c(
    `REF` = ref_arm,
    stats::setNames(
      vapply(designs[ok], function(m) m$assay$as_alt[[1L]], character(1)),
      paste0("ALT_", names(designs[ok]))
    ),
    COM = com
  )
  pool <- pool[!duplicated(pool)]
  compatibility <- primer_set_compatibility(pool)

  # one row per allele, reference included: the reference is covered by the
  # shared REF arm by construction, so it has no ALT design of its own
  at <- match(al$allele, rep$label)
  system <- tibble::tibble(
    allele = al$allele,
    role = al$role,
    scheme = ifelse(al$role == "ref", anchor$scheme, rep$scheme[at]),
    ok = ifelse(al$role == "ref", TRUE, ok[at]),
    verdict = vapply(at, function(i) {
      if (is.na(i) || is.null(designs[[i]])) {
        return(NA_character_)
      }
      ev <- designs[[i]]$evaluation
      if (is.data.frame(ev) && "verdict" %in% names(ev)) ev$verdict[[1L]] else NA_character_
    }, character(1)),
    discrimination = vapply(at, function(i) {
      if (is.na(i) || is.null(designs[[i]])) NA_real_ else
        designs[[i]]$efficiency$discrimination[[1L]]
    }, numeric(1))
  )
  structure(
    list(
      system = system, designs = designs, ref_arm = ref_arm, com = com,
      allele_matrix = matrix, compatibility = compatibility,
      uncovered = system$allele[!system$ok], plan = plan
    ),
    class = c("marker_system", "list")
  )
}

#' @keywords internal
#' @noRd
normalise_system_alleles <- function(alleles) {
  need <- c("allele", "chrom", "pos", "ref", "alt")
  if (!is.data.frame(alleles) || !all(need %in% names(alleles))) {
    abort_msg("`alleles` must be a data frame with `allele`, `chrom`, `pos`, `ref`, `alt`.")
  }
  al <- tibble::as_tibble(alleles)
  al$pos <- as.integer(al$pos)
  if (!"role" %in% names(al)) {
    al$role <- ifelse(al$alt == al$ref, "ref", "alt")
  }
  if (length(unique(al$chrom)) != 1L || length(unique(al$pos)) != 1L) {
    abort_msg("Every allele row must share one `chrom` and one `pos` (one locus).")
  }
  if (length(unique(al$ref)) != 1L) {
    abort_msg("Every allele row must carry the same `ref` base.")
  }
  al
}

#' Allele templates on the design window
#'
#' One window, one row per allele: the reference window with that allele's base
#' substituted.  Built from the design's own template, so no genome read is
#' needed and every template covers the amplicon.
#' @keywords internal
#' @noRd
system_windows <- function(anchor, al) {
  win <- as.character(anchor$template$seq)
  start <- anchor$snp$pos[[1L]] - (anchor$template$snp_i - 1L)
  lapply(stats::setNames(seq_len(nrow(al)), al$allele), function(i) {
    s <- win
    j <- al$pos[[i]] - start + 1L
    if (j >= 1L && j <= nchar(s)) {
      substr(s, j, j) <- al$alt[[i]]
    }
    s
  })
}

#' Allele x arm product matrix
#' @keywords internal
#' @noRd
system_allele_matrix <- function(windows, designs, ref_arm, com) {
  seqs <- Biostrings::DNAStringSet(unlist(windows))
  arms <- c(
    REF = ref_arm,
    vapply(designs, function(m) m$assay$as_alt[[1L]], character(1))
  )
  out <- matrix(
    NA_integer_, nrow = length(windows), ncol = length(arms),
    dimnames = list(names(windows), names(arms))
  )
  for (a in names(arms)) {
    res <- suppressWarnings(in_silico_pcr(arms[[a]], com, seqs))
    if (nrow(res)) {
      out[res$chrom, a] <- res$width
    }
  }
  out
}
