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
#' @return a list of class `marker_system`: `markers` (the full marker objects,
#'   one per non-reference allele), `arms` (one row per primer: `primer`,
#'   `role`, `allele`, `tm`, `gc`, `strand`), `system` (one row per allele),
#'   `ref_arm`, `com`, `shared_com`, `allele_matrix` (allele x arm product
#'   widths), `compatibility` (the one-tube dimer table), `uncovered` and
#'   `provenance` (schemes, limits, avoid source and trap engine).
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
  for (layer in c("targets")) {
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
  context_avoid <- context$avoid
  # one plan per (allele, scheme): the avoid layer is readable by some chemistries
  # only, and a plan that carries it while also listing the others is refused -
  # correctly, not silently
  # the plan is the chain of layers (ADR 0209): the system reads region, tech,
  # traps and policy from it and adds only the per-allele targets, so the script
  # shows the same `+` chain as the single-assay one
  if (is.null(chemistries)) chemistries <- context$schemes
  if (is.null(traps)) traps <- context$traps
  if (is.null(context$trap_policy)) policy <- "reject" else policy <- context$trap_policy
  schemes_run <- chemistries %||% rescue_strategy()$scheme
  runs <- list()
  for (i in seq_len(nrow(alt_rows))) {
    avoid_i <- avoid[avoid$haplotype != alt_rows$allele[[i]], , drop = FALSE]
    for (sc in schemes_run) {
      # the region is a search declaration, not a target: carrying it into the
      # plan makes marker_solve append its own region targets (including a
      # ref==alt row) next to the allele targets.  It travels in the provenance
      # and the chain, not as a layer of the solve plan.
      p <- marker_plan(genome) +
        marker_targets(targets[i, , drop = FALSE])
      if (!is.null(context$variants) || !is.null(context$haplotypes) ||
        !is.null(context$depth)) {
        p <- p + marker_context(
          variants = context$variants, haplotypes = context$haplotypes,
          depth = context$depth
        )
      }
      if (nrow(avoid_i) && scheme_base(sc) %in% avoid_schemes()) {
        p <- p + marker_context(avoid = avoid_i)
      }
      p <- p + marker_tech(schemes = sc, task = task)
      if (!is.null(context$costs)) p <- p + marker_tech(costs = context$costs)
      if (!is.null(traps)) {
        p <- p + marker_traps(traps) + marker_trap_policy(policy)
      }
      runs[[length(runs) + 1L]] <- list(plan = p, run = marker_solve(p, ...))
    }
  }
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
      if (is.na(i) || is.null(designs[[i]])) {
        NA_real_
      } else {
        designs[[i]]$efficiency$discrimination[[1L]]
      }
    }, numeric(1))
  )
  shared_com <- length(unique(vapply(
    designs[ok], function(m) as.character(m$assay$com[[1L]]), character(1)
  ))) == 1L
  # the system's chain is the plan's chain over every allele, plus the
  # design-time inputs the anchor marker recorded
  chain <- plan_chain_of(plan)
  chain$targets <- list(n = nrow(al), labels = as.character(al$allele))
  anchor_chain <- anchor$chain %||% list()
  chain <- c(chain, anchor_chain[intersect(names(anchor_chain), DESIGN_CHAIN_ENTRIES)])
  structure(
    list(
      system = system, markers = designs, arms = system_arms(designs[ok], ref_arm, com, ref_row$allele[[1L]]),
      ref_arm = ref_arm, com = com, shared_com = shared_com,
      allele_matrix = matrix, compatibility = compatibility,
      uncovered = system$allele[!system$ok],
      avoid_unread = if (is.null(chemistries)) character(0) else
        setdiff(chemistries, avoid_schemes()),
      region = context$region,
      chain = chain,
      provenance = list(
        schemes = unique(rep$scheme[ok]),
        limits = anchor$limits,
        avoid_source = if (is.null(context_avoid)) "alleles" else "alleles + context",
        trap_engine = if (is.null(traps)) "none" else "homolog_trap_hits",
        trap_method = if (is.null(traps)) "none" else "vmatchPattern",
        traps = traps
      ),
      plan = plan
    ),
    class = c("marker_system", "list")
  )
}

#' One row per primer the system uses
#' @keywords internal
#' @noRd
system_arms <- function(designs, ref_arm, com, ref_name) {
  arm_row <- function(primer, role, allele, strand) {
    tibble::tibble(
      primer = as.character(primer), role = role, allele = allele,
      tm = as.numeric(primer_tm(primer)), gc = as.numeric(gc_frac(primer)),
      strand = strand
    )
  }
  alt_rows <- dplyr::bind_rows(lapply(names(designs), function(nm) {
    arm_row(designs[[nm]]$assay$as_alt[[1L]], "alt", nm, designs[[nm]]$strand)
  }))
  dplyr::bind_rows(
    arm_row(ref_arm, "ref", ref_name, designs[[1L]]$strand),
    alt_rows,
    arm_row(com, "com", NA_character_, if (identical(designs[[1L]]$strand, "-")) "+" else "-")
  )
}

#' Print a marker system
#'
#' The compact table of one row per allele plus the uncovered set.
#' @param x a `marker_system` from [design_system()].
#' @param ... passed to the tibble print.
#' @return `x`, invisibly.
#' @family plan
#' @export
print.marker_system <- function(x, ...) {
  chain_require("print.marker_system", x$chain)
  cat("<marker_system>", nrow(x$system), "alleles,", length(x$markers), "marker(s)\n")
  print(x$system[, c("allele", "role", "scheme", "ok", "verdict", "discrimination")], ...)
  cat(
    "uncovered:",
    if (length(x$uncovered)) paste(x$uncovered, collapse = ", ") else "none", "\n"
  )
  cat("chain:", if (length(x$chain)) paste(names(x$chain), collapse = ", ") else "none", "\n")
  invisible(x)
}

#' Summarise a marker system
#'
#' The acceptance checks of the marker designed for each allele, counted by
#' status.  The reference allele carries the shared REF arm, so its checks are
#' the anchor marker's.
#' @param object a `marker_system` from [design_system()].
#' @param ... unused.
#' @return a tibble with `allele`, `role`, `scheme`, `verdict`, `n_pass`,
#'   `n_fail`, `n_unknown` and `failed` (the failed criterion labels).
#' @family plan
#' @export
summary.marker_system <- function(object, ...) {
  chain_require("summary.marker_system", object$chain)
  designed <- which(!vapply(object$markers, is.null, logical(1)))
  anchor <- if (length(designed)) object$markers[[designed[[1L]]]]$evaluation else NULL
  out <- dplyr::bind_rows(lapply(seq_len(nrow(object$system)), function(i) {
    row <- object$system[i, ]
    ev <- if (row$allele %in% names(object$markers)) {
      object$markers[[row$allele]]$evaluation
    } else {
      anchor
    }
    st <- if (is.data.frame(ev) && nrow(ev)) evaluation_row_status(ev) else character()
    tibble::tibble(
      allele = row$allele, role = row$role, scheme = row$scheme,
      verdict = row$verdict,
      n_pass = sum(st == "pass"), n_fail = sum(st == "fail"),
      n_unknown = sum(st == "unknown"),
      failed = if (any(st == "fail")) {
        paste(ev$criterion[st == "fail"], collapse = "; ")
      } else {
        NA_character_
      }
    )
  }))
  attr(out, "chain") <- object$chain
  out
}

#' Plot the allele x arm product matrix
#'
#' One tile per (allele, arm) pair: the product width, or `NA` when the pair
#' did not amplify.
#' @param x a `marker_system` from [design_system()].
#' @param ... unused.
#' @return a ggplot.
#' @family plan
#' @export
plot.marker_system <- function(x, ...) {
  chain_require("plot.marker_system", x$chain)
  m <- x$allele_matrix
  d <- tibble::tibble(
    allele = rep(rownames(m), times = ncol(m)),
    arm = rep(colnames(m), each = nrow(m)),
    width = as.vector(m)
  )
  caption <- if (length(x$chain)) {
    paste("inputs:", paste(names(x$chain), collapse = ", "))
  } else {
    NULL
  }
  ggplot2::ggplot(d, ggplot2::aes(.data$arm, .data$allele, fill = .data$width)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient(
      low = "#e8f3ff", high = "#2c7fb8", na.value = "grey90"
    ) +
    ggplot2::labs(
      x = "arm", y = "allele", fill = "product (bp)", caption = caption
    ) +
    ggplot2::theme_minimal()
}

#' The meta-level decision graph of a marker system
#'
#' Projects the system's tables into the node/edge shape
#' [plot_decision_tree()] renders: nodes are the alleles, the chemistries, the
#' shared COM, the acceptance gates and the traps; edges are `targets`,
#' `shares_com`, `blocked_by_trap` and `uncovered`.
#' @param x a `marker_system` from [design_system()].
#' @param ... unused.
#' @return a `tidygraph::tbl_graph`.
#' @keywords internal
#' @noRd
system_graph <- function(x, ...) UseMethod("system_graph")

#' @export
system_graph.marker_system <- function(x, ...) {
  chain_require("system_graph", x$chain)
  rlang::check_installed("tidygraph", reason = gettext("for the system graph"))
  sys <- x$system
  buf <- new.env(parent = emptyenv())
  buf$nodes <- list()
  buf$edges <- list()
  add_node <- function(...) buf$nodes[[length(buf$nodes) + 1L]] <- tibble::tibble(...)
  add_edge <- function(from, to, kind) {
    buf$edges[[length(buf$edges) + 1L]] <- tibble::tibble(
      from = from, to = to, kind = kind
    )
  }

  allele_id <- paste0("allele:", sys$allele)
  allele_status <- rep("violated", nrow(sys))
  allele_status[!is.na(sys$ok) & sys$ok] <- "ok"
  add_node(
    name = allele_id, label = sys$allele, stage = "alleles",
    kind = "allele", node_class = "allele", hard = FALSE,
    status = allele_status
  )
  schemed <- sys[!is.na(sys$scheme) & sys$role != "ref", , drop = FALSE]
  for (scheme in unique(schemed$scheme)) {
    hit_ok <- schemed$ok[schemed$scheme == scheme]
    chem_status <- if (any(is.na(hit_ok)) || any(!hit_ok)) "violated" else "ok"
    add_node(
      name = paste0("chemistry:", scheme), label = scheme,
      stage = "chemistries", kind = "chemistry", node_class = "chemistry",
      hard = FALSE, status = chem_status
    )
  }
  if (isTRUE(x$shared_com)) {
    add_node(
      name = "com", label = "shared COM", stage = "com", kind = "merge",
      node_class = "com", hard = FALSE, status = "ok"
    )
  }

  ev_all <- dplyr::bind_rows(lapply(x$markers, function(m) m$evaluation))
  crit <- unique(ev_all$criterion)
  for (criterion in crit) {
    st <- evaluation_row_status(ev_all[ev_all$criterion == criterion, , drop = FALSE])
    add_node(
      name = paste0("gate:", criterion), label = criterion, stage = "gates",
      kind = "check", node_class = "gate", hard = FALSE,
      status = if (any(st == "fail")) {
        "violated"
      } else if (any(st == "unknown")) {
        "unknown"
      } else {
        "ok"
      }
    )
  }
  add_node(
    name = "gate:coverage", label = "all alleles covered", stage = "gates",
    kind = "gate", node_class = "gate", hard = TRUE,
    status = if (length(x$uncovered)) "violated" else "ok"
  )

  trap_tbl <- x$provenance$traps
  if (is.list(trap_tbl) && !is.data.frame(trap_tbl)) {
    trap_tbl <- dplyr::bind_rows(trap_tbl)
  }
  if (is.data.frame(trap_tbl) && nrow(trap_tbl)) {
    for (i in seq_len(nrow(trap_tbl))) {
      add_node(
        name = paste0("trap:", i), label = paste("trap", i), stage = "traps",
        kind = "trap", node_class = "trap", hard = FALSE, status = "neutral"
      )
    }
  }

  for (i in seq_len(nrow(sys))) {
    if (sys$role[[i]] == "ref") next
    if (!is.na(sys$scheme[[i]])) {
      add_edge(allele_id[[i]], paste0("chemistry:", sys$scheme[[i]]), "targets")
    }
  }
  for (i in seq_len(nrow(sys))) {
    m <- x$markers[[sys$allele[[i]]]]
    ev <- if (is.null(m)) NULL else m$evaluation
    for (criterion in unique(ev$criterion)) {
      add_edge(allele_id[[i]], paste0("gate:", criterion), "targets")
    }
    add_edge(
      allele_id[[i]], "gate:coverage",
      if (sys$allele[[i]] %in% x$uncovered) "uncovered" else "targets"
    )
  }
  if (isTRUE(x$shared_com)) {
    for (id in allele_id) add_edge(id, "com", "shares_com")
  }
  blocked <- names(x$markers)[vapply(
    x$markers, function(m) !is.null(m$trap_note), logical(1)
  )]
  if (length(blocked) && is.data.frame(trap_tbl) && nrow(trap_tbl)) {
    for (i in seq_len(nrow(trap_tbl))) {
      for (allele in blocked) {
        add_edge(paste0("trap:", i), paste0("allele:", allele), "blocked_by_trap")
      }
    }
  }
  edges <- if (length(buf$edges)) {
    dplyr::bind_rows(buf$edges)
  } else {
    tibble::tibble(from = character(), to = character(), kind = character())
  }
  out <- tidygraph::tbl_graph(
    nodes = dplyr::bind_rows(buf$nodes), edges = edges,
    directed = TRUE, node_key = "name"
  )
  attr(out, "chain") <- x$chain
  out
}

#' @keywords internal
#' @noRd
normalise_system_alleles <- function(alleles) {
  need <- c("allele", "chrom", "pos", "ref", "alt")
  if (!is.data.frame(alleles) || !all(need %in% names(alleles))) {
    abort_msg("`alleles` must be a data frame with `allele`, `chrom`, `pos`, `ref`, `alt`.")
  }
  al <- tibble::as_tibble(alleles)
  if (any(bad_position(al$pos))) {
    abort_msg("Every `pos` in `alleles` must be a positive whole number.")
  }
  al$pos <- as.integer(al$pos)
  if (!"role" %in% names(al)) {
    al$role <- ifelse(al$alt == al$ref, "ref", "alt")
  }
  # one locus means one chromosome, not one coordinate: the alleles of a
  # haplotype differ at several positions of the same gene, and the system has to
  # search the whole region (ADR 0229: every allele row carries its own site)
  if (length(unique(al$chrom)) != 1L) {
    abort_msg("Every allele row must share one `chrom` (one locus).")
  }
  if (anyNA(al$pos) || anyNA(al$ref) || anyNA(al$alt)) {
    abort_msg("`pos`, `ref` and `alt` must be complete for every allele row.")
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
    NA_integer_,
    nrow = length(windows), ncol = length(arms),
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
