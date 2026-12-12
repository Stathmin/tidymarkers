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
#'   `ref` row is required; `alt == ref` marks it.  The rows may sit on several
#'   chromosomes (a homoeolog set such as 4A/4B/4D): every row carries its own
#'   `chrom`, `pos`, `ref` and `alt`, and each non-reference allele becomes its
#'   own target there.  An `avoid` row is an allele the system must not amplify
#'   but does not have to call.
#' @param chemistries the allow-list [marker_tech()] takes (`NULL` = every
#'   scheme, or the context plan's own `schemes`).
#' @param context a `marker_plan` carrying the genome and context layers
#'   (`region`, `variants`, `haplotypes`, `depth`, `avoid`, `schemes`, `traps`,
#'   `trap_policy`, `task`).  A plan that already carries targets is refused:
#'   the system sets that layer itself.  The other layers are inherited, so the
#'   same plan a single-assay script wrote can be handed to the system.
#' @param traps the set [marker_traps()] accepts; `NULL` inherits the context
#'   plan's traps.
#' @param policy one of `"reject"`, `"penalise"`, `"report"` (see
#'   [marker_trap_policy()]); omitted, it inherits the context plan's policy.
#' @param task `"any"`, `"codominant"` or `"dominant"`: narrows `chemistries`
#'   through [marker_schemes_for()], so a presence/absence screen does not land
#'   on a zygosity-calling chemistry by accident.  Omitted, it inherits the
#'   context plan's task.
#' @param ... passed to [marker_solve()] (`flank`, `cores`, `BPPARAM`, ...).
#' @return a list of class `marker_system`: `markers` (the full marker objects,
#'   one per non-reference allele), `arms` (one row per primer: `primer`,
#'   `role`, `allele`, `tm`, `gc`, `strand`), `system` (one row per allele with
#'   its own `chrom`/`pos`), `ref_arm`, `com`, `shared_com`, `allele_matrix`
#'   (allele x arm product widths), `compatibility` (the one-tube dimer table),
#'   `uncovered`, `region_results` (every other region candidate that was
#'   designed), `avoid_unread` (schemes whose objective cannot read the avoid
#'   set), `avoid_skipped` (allele rows on another chromosome, screened by
#'   traps and the allele matrix rather than by the objective), `chain`,
#'   `provenance` and `plan`.
#' @family plan
#' @export
design_system <- function(alleles, chemistries = NULL, context = NULL,
                          traps = NULL, policy = c("reject", "penalise", "report"),
                          task = c("any", "codominant", "dominant"), ...) {
  dots <- rlang::list2(...)
  policy_missing <- missing(policy)
  task_missing <- missing(task)
  policy <- match.arg(policy)
  task <- match.arg(task)
  al <- normalise_system_alleles(alleles)
  if (is.null(context) || !inherits(context, "marker_plan")) {
    abort_msg("`context` must be a marker_plan carrying the genome (see marker_plan()).")
  }
  # a fresh marker_plan() holds an empty `targets` table, so "already carries"
  # means non-empty, not non-NULL: the system sets targets itself
  carries <- function(x) {
    if (is.null(x)) {
      return(FALSE)
    }
    if (is.data.frame(x)) nrow(x) > 0L else length(x) > 0L
  }
  if (carries(context$targets)) {
    abort_msg("`context` already carries `targets`; the system sets that layer itself.")
  }
  genome <- context$genome
  if (is.null(genome)) {
    abort_msg("`context` has no genome; build it with marker_plan(genome).")
  }
  # the context is the plan chain: a layer the caller already wrote is inherited,
  # not refused, so `design_system(alleles, context = plan)` reads the same plan
  # the single-assay script wrote (ADR 0230)
  if (is.null(chemistries)) chemistries <- context$schemes
  if (is.null(traps)) traps <- context$traps
  if (policy_missing && !is.null(context$trap_policy)) policy <- context$trap_policy
  policy <- match.arg(policy)
  if (task_missing && !is.null(context$task)) task <- context$task
  task <- match.arg(task)

  # not `ref`/`alt`: those names are also tibble columns below, and the mask
  # would shadow the table with the column halfway through the tibble()
  ref_row <- al[al$role == "ref", , drop = FALSE]
  alt_rows <- al[al$role == "alt", , drop = FALSE]
  if (nrow(ref_row) != 1L) {
    abort_msg("`alleles` must carry exactly one row with role \"ref\" (alt == ref).")
  }
  if (!nrow(alt_rows)) {
    abort_msg("`alleles` must carry at least one non-reference allele.")
  }

  # every alt becomes one biallelic target on ITS OWN chromosome and position;
  # the off set is every other allele (including the avoid rows), which is
  # ADR 0228 with the tables the package already normalises
  targets <- tibble::tibble(
    chrom = alt_rows$chrom, pos = alt_rows$pos,
    ref = alt_rows$ref, alt = alt_rows$alt, label = alt_rows$allele
  )
  dup <- duplicated(target_key(targets))
  if (any(dup)) {
    abort_msg(gettextf(
      "Alleles %s name the same biallelic target; one of them needs its own site.",
      paste(targets$label[dup], collapse = ", ")
    ))
  }
  context_avoid <- context$avoid
  # one union avoid set for every candidate: the solver filters it to each
  # target's own chromosome and drops the target's own allele, so a homoeolog
  # row on 4D never becomes a 4A offset (ADR 0230)
  avoid_union <- system_avoid_union(al, context_avoid)

  # one shared design cache: the region candidates are the same table for every
  # allele, and the avoid set a target reads is deterministic from its own row,
  # so a cache hit is the same design, not one built under another objective
  cache <- new.env(parent = emptyenv())
  runs <- lapply(seq_len(nrow(alt_rows)), function(i) {
    tgt <- targets[i, , drop = FALSE]
    av <- system_avoid(al, tgt, context_avoid)
    p <- marker_plan(genome, region = context$region) + marker_targets(tgt)
    if (!is.null(context$variants) || !is.null(context$haplotypes) || !is.null(context$depth)) {
      p <- p + marker_context(
        variants = context$variants, haplotypes = context$haplotypes,
        depth = context$depth
      )
    }
    if (nrow(av$table)) {
      p <- p + marker_context(avoid = av$table)
    }
    # the solver narrows this union per target (chromosome and self); the plan's
    # `avoid` field keeps the loop target's own table for provenance, and each
    # marker records the slice it actually screened
    p$avoid_union <- avoid_union
    p <- p + marker_tech(schemes = chemistries, task = task)
    if (!is.null(context$costs)) p <- p + marker_tech(costs = context$costs)
    if (!is.null(traps)) {
      p <- p + marker_traps(traps) + marker_trap_policy(policy)
    }
    # an avoid set a requested chemistry cannot read is recorded, not aborted:
    # the system reports the scheme in `avoid_unread` (ADR 0229 gap 2)
    p$skip_avoid_unsupported <- TRUE
    # the final whole-primer screen is batched across the system's markers, so
    # each KASP design skips its own pass and the system runs one (item 3)
    p$defer_specificity <- TRUE
    list(
      plan = p, run = rlang::exec(marker_solve, p, !!!dots, cache = cache),
      avoid_skipped = av$skipped
    )
  })
  plan <- runs[[1L]]$plan

  # one report row per non-reference allele, found by its own target key: the
  # solve report also carries the region candidates, and the alleles are a
  # subset of them, not the only targets (ADR 0230)
  alt_key <- target_key(targets)
  rep <- dplyr::bind_rows(lapply(seq_along(runs), function(i) {
    r <- runs[[i]]$run$report
    hit <- match(alt_key[[i]], target_key(r))
    if (is.na(hit)) {
      abort_msg(gettextf(
        "The design for allele %s is missing from its own solve report.",
        alt_rows$allele[[i]]
      ))
    }
    r[hit, , drop = FALSE]
  }))

  designs <- rep$marker
  names(designs) <- rep$label
  ok <- vapply(designs, function(m) !is.null(m), logical(1))
  # one whole-primer screen for the whole system, not one per allele.  The
  # backend is the one the designs used: `cores` is what a single design turned
  # into a BPPARAM, and the batch must not fall back to a serial query.
  bp <- dots$BPPARAM %||% marker_bpparam(dots$cores %||% getOption("tidymarkers.cores", 1L))
  designs <- system_specificity(designs, genome, BPPARAM = bp)

  # the shared REF arm and COM: the first allele the ladder solved is the anchor
  anchor <- if (any(ok)) designs[ok][[1L]] else NULL
  ref_arm <- if (is.null(anchor)) NA_character_ else anchor$assay$as_ref[[1L]]
  com <- if (is.null(anchor)) NA_character_ else anchor$assay$com[[1L]]

  windows <- system_windows(genome, al, anchor)
  matrix <- if (is.null(anchor)) {
    matrix(
      NA_integer_,
      nrow = length(windows$seq), ncol = 0L,
      dimnames = list(names(windows$seq), character())
    )
  } else {
    system_allele_matrix(windows, designs[ok], ref_arm)
  }
  pool <- c(
    `REF` = ref_arm,
    stats::setNames(
      vapply(designs[ok], function(m) m$assay$as_alt[[1L]], character(1)),
      paste0("ALT_", names(designs[ok]))
    ),
    COM = com
  )
  pool <- pool[!is.na(pool) & nzchar(pool)]
  pool <- pool[!duplicated(pool)]
  compatibility <- if (length(pool)) {
    primer_set_compatibility(pool)
  } else {
    tibble::tibble(
      a = character(), b = character(), kind = character(),
      run = integer(), dg = numeric(), pass = logical()
    )
  }

  # one row per allele, reference included: the reference is covered by the
  # shared REF arm by construction, so it has no ALT design of its own
  at <- match(al$allele, rep$label)
  sys_ok <- ifelse(al$role == "ref", !is.null(anchor), ok[at])
  sys_scheme <- rep(NA_character_, nrow(al))
  sys_scheme[al$role == "ref"] <- if (is.null(anchor)) NA_character_ else anchor$scheme
  sys_scheme[al$role == "alt"] <- rep$scheme[at[al$role == "alt"]]
  system <- tibble::tibble(
    allele = al$allele,
    role = al$role,
    chrom = al$chrom,
    pos = al$pos,
    ref = al$ref,
    alt = al$alt,
    scheme = sys_scheme,
    ok = sys_ok,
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

  # every other region candidate that was solved, named so a caller can see the
  # search did not stop at the allele sites (ADR 0230); the allele targets are
  # already reported above, so they are removed by key
  region_results <- NULL
  if (!is.null(context$region)) {
    rr <- dplyr::bind_rows(lapply(runs, function(r) r$run$report))
    rr <- rr[!target_key(rr) %in% alt_key, , drop = FALSE]
    rr <- rr[!duplicated(target_key(rr)), , drop = FALSE]
    region_results <- tibble::tibble(
      label = rr$label, chrom = rr$chrom, pos = rr$pos,
      ref = rr$ref, alt = rr$alt, scheme = rr$scheme,
      ok = rr$ok, tried = rr$tried
    )
  }

  # the schemes that were reached but whose objective cannot read the avoid set
  avoid_unread <- unique(unlist(lapply(runs, function(r) {
    a <- r$run$attempts
    if (!nrow(a)) {
      return(character())
    }
    as.character(a$scheme[a$cause %in% avoid_unread_cause()])
  }), use.names = FALSE))
  avoid_skipped <- dplyr::bind_rows(lapply(seq_along(runs), function(i) {
    s <- runs[[i]]$avoid_skipped
    if (!nrow(s)) {
      return(NULL)
    }
    s$target <- alt_rows$allele[[i]]
    s
  }))
  if (is.null(avoid_skipped) || !nrow(avoid_skipped)) {
    avoid_skipped <- tibble::tibble(
      target = character(), haplotype = character(), chrom = character(),
      pos = integer(), ref = character(), alt = character(), source = character()
    )
  }

  # the system's chain is the plan's chain over every allele, plus the
  # design-time inputs the anchor marker recorded
  chain <- plan_chain_of(plan)
  chain$targets <- list(n = nrow(al), labels = as.character(al$allele))
  anchor_chain <- if (is.null(anchor)) list() else anchor$chain %||% list()
  chain <- c(chain, anchor_chain[intersect(names(anchor_chain), DESIGN_CHAIN_ENTRIES)])
  structure(
    list(
      system = system, markers = designs,
      arms = if (is.null(anchor)) {
        tibble::tibble(
          primer = character(), role = character(), allele = character(),
          tm = numeric(), gc = numeric(), strand = character()
        )
      } else {
        system_arms(designs[ok], ref_arm, com, ref_row$allele[[1L]])
      },
      ref_arm = ref_arm, com = com, shared_com = shared_com,
      allele_matrix = matrix, compatibility = compatibility,
      uncovered = system$allele[!system$ok],
      region_results = region_results,
      avoid_unread = avoid_unread,
      avoid_skipped = avoid_skipped,
      region = context$region,
      chain = chain,
      provenance = list(
        schemes = unique(rep$scheme[ok]),
        limits = if (is.null(anchor)) NULL else anchor$limits,
        avoid_source = if (is.null(context_avoid)) "alleles" else "alleles + context",
        trap_engine = if (is.null(traps)) "none" else "homolog_trap_hits",
        trap_method = if (is.null(traps)) "none" else "vmatchPattern",
        traps = traps
      ),
      plan = plan,
      attempts = dplyr::bind_rows(lapply(runs, function(r) r$run$attempts))
    ),
    class = c("marker_system", "list")
  )
}

#' One whole-primer genome screen for every deferred marker (internal)
#'
#' A KASP design normally runs `specificity_of()` on its own three seed
#' primers.  In a multi-allele system that is one genome pass per allele for a
#' post-hoc evidence table; the system defers the pass and runs it once over
#' every marker's primers.  A marker whose design was not deferred (a
#' non-KASP chemistry, or a caller who set the knob) keeps its own table.
#' @keywords internal
#' @noRd
system_specificity <- function(designs, genome, BPPARAM = NULL) {
  deferred <- which(vapply(designs, function(m) {
    !is.null(m) && is.null(m$specificity) && !is.null(m$assay) &&
      !is.null(m$snp) && !is.null(m$template)
  }, logical(1)))
  if (!length(deferred)) {
    return(designs)
  }
  seed_for <- function(m) {
    best <- m$assay[1L, ]
    voff <- as.integer(m$as_variant_offset %||% 0L)
    ref_len <- nchar(as.character(m$snp$ref[[1L]]))
    anchor <- as_anchor(m$template$snp_i, ref_len, best$strand, voff)
    c(
      AS_ref = make_as_primer(
        m$template$seq, anchor, best$as_len, m$snp$ref,
        strand = best$strand, variant_offset = voff
      ),
      AS_alt = make_as_primer(
        m$template$seq, anchor, best$as_len, m$snp$alt,
        strand = best$strand, variant_offset = voff
      ),
      COM = as.character(best$com)
    )
  }
  primers <- unlist(lapply(deferred, function(i) {
    p <- seed_for(designs[[i]])
    stats::setNames(
      as.character(p),
      paste0(names(designs)[[i]], "|", names(p))
    )
  }), use.names = TRUE)
  batch <- tryCatch(
    specificity_of(primers, genome, BPPARAM = BPPARAM),
    error = function(e) NULL
  )
  # BLAST keeps the FASTA header up to its first `|`, so the returned `primer`
  # names can be the marker name alone.  The table is one row per input primer
  # in input order; slice it positionally (three arm rows per marker) rather
  # than trusting a name BLAST may have shortened.
  rows_per <- 3L
  if (is.null(batch) || nrow(batch) != length(deferred) * rows_per) {
    # the batch is a saving, not a new requirement: an engine that cannot run it
    # leaves each marker with the per-design screen the design would have run
    for (i in deferred) {
      designs[[i]]$specificity <- specificity_of(
        seed_for(designs[[i]]), genome,
        BPPARAM = BPPARAM
      )
    }
    return(designs)
  }
  for (k in seq_along(deferred)) {
    i <- deferred[[k]]
    sel <- batch[((k - 1L) * rows_per + 1L):(k * rows_per), , drop = FALSE]
    sel$primer <- names(seed_for(designs[[i]]))
    attr(sel, "scan") <- attr(batch, "scan")
    designs[[i]]$specificity <- sel
  }
  designs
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
  print(x$system[, c(
    "allele", "role", "chrom", "pos", "scheme", "ok", "verdict", "discrimination"
  )], ...)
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
  al$chrom <- as.character(al$chrom)
  al$allele <- as.character(al$allele)
  al$ref <- toupper(as.character(al$ref))
  al$alt <- toupper(as.character(al$alt))
  if (anyNA(al$allele) || any(!nzchar(al$allele))) {
    abort_msg("Every allele row needs a non-empty `allele` name.")
  }
  if (anyDuplicated(al$allele)) {
    dup <- unique(al$allele[duplicated(al$allele)])
    abort_msg(gettextf("`allele` must be unique; duplicated: %s.", paste(dup, collapse = ", ")))
  }
  if (anyNA(al$chrom) || any(!nzchar(al$chrom))) {
    abort_msg("Every allele row needs a chromosome name.")
  }
  if (anyNA(al$ref) || anyNA(al$alt)) {
    abort_msg("`ref` and `alt` must be complete for every allele row.")
  }
  if (!"role" %in% names(al)) {
    al$role <- ifelse(al$alt == al$ref, "ref", "alt")
  }
  al$role <- as.character(al$role)
  if (anyNA(al$role) || any(!al$role %in% c("ref", "alt", "avoid"))) {
    abort_msg("`role` must be \"ref\", \"alt\" or \"avoid\" on every allele row.")
  }
  # several chromosomes are one system, not several loci: a homoeolog set
  # (4A/4B/4D) is exactly the case this entry exists for (ADR 0230).  Each row
  # carries its own chrom/pos/ref/alt; there is no shared locus coordinate.
  al
}

#' The plan-level avoid table the system hands to every candidate (internal)
#'
#' Every non-reference allele plus the context's avoid rows, in the variant
#' shape [marker_context()] validates.  The solver narrows it per target: only
#' the target's chromosome is an offset there, and the target's own allele is
#' dropped.  A context avoid table without `chrom` keeps its legacy shape and
#' is passed through.
#' @keywords internal
#' @noRd
system_avoid_union <- function(al, context_avoid = NULL) {
  vars <- al[al$alt != al$ref, , drop = FALSE]
  tb <- tibble::tibble(
    haplotype = as.character(vars$allele), freq = NA_real_,
    chrom = as.character(vars$chrom), pos = as.integer(vars$pos),
    ref = as.character(vars$ref), alt = as.character(vars$alt),
    source = "alleles"
  )
  if (!is.null(context_avoid) && nrow(context_avoid)) {
    ca <- tibble::as_tibble(context_avoid)
    ca$source <- "context"
    tb <- dplyr::bind_rows(tb, ca)
  }
  tb
}

#' The avoid set a target can actually read (internal)
#'
#' The objective applies a variant to the target's own template, so only rows
#' on the target's chromosome have an offset there.  Rows on another chromosome
#' are returned as `skipped` and the system reports them, instead of turning
#' their coordinates into a wrong offset on this template.
#' @keywords internal
#' @noRd
system_avoid <- function(al, target, context_avoid = NULL) {
  vars <- al[al$alt != al$ref, , drop = FALSE]
  same <- as.character(vars$chrom) == as.character(target$chrom[[1L]])
  self <- same & vars$pos == target$pos[[1L]] &
    vars$alt == target$alt[[1L]] & vars$ref == target$ref[[1L]]
  tb <- tibble::tibble(
    haplotype = as.character(vars$allele), freq = NA_real_,
    chrom = as.character(vars$chrom), pos = as.integer(vars$pos),
    ref = as.character(vars$ref), alt = as.character(vars$alt),
    source = "alleles"
  )
  out <- tb[same & !self, , drop = FALSE]
  skipped <- tb[!same, , drop = FALSE]
  if (!is.null(context_avoid) && nrow(context_avoid)) {
    ca <- tibble::as_tibble(context_avoid)
    ca$source <- "context"
    if (!"chrom" %in% names(ca)) {
      # the legacy shape is a table of offsets on the target's own template
      out <- dplyr::bind_rows(out, ca)
    } else {
      ca_same <- as.character(ca$chrom) == as.character(target$chrom[[1L]])
      skipped <- dplyr::bind_rows(skipped, ca[!ca_same, , drop = FALSE])
      out <- dplyr::bind_rows(out, ca[ca_same, , drop = FALSE])
    }
  }
  list(table = out, skipped = skipped)
}

#' Allele templates on each allele's own design window (internal)
#'
#' One window per allele: the genome interval around that row's own
#' `chrom`/`pos` with that row's `alt` substituted.  Reading each distinct
#' window once per call keeps a homoeolog set from re-reading the chromosome
#' per allele; a row on another chromosome gets its own window, not a base
#' offset into the anchor's.
#' @keywords internal
#' @noRd
system_windows <- function(genome, al, anchor = NULL) {
  flank <- if (is.null(anchor)) {
    150L
  } else {
    t <- anchor$template
    max(
      as.integer(t$snp_i) - 1L,
      nchar(as.character(t$seq)) - as.integer(t$snp_i)
    )
  }
  cache <- new.env(parent = emptyenv())
  snp_i <- integer(nrow(al))
  out <- vapply(seq_len(nrow(al)), function(i) {
    k <- paste(al$chrom[[i]], al$pos[[i]], sep = ":")
    tmpl <- if (exists(k, envir = cache, inherits = FALSE)) {
      get(k, envir = cache, inherits = FALSE)
    } else {
      t <- snp_template(genome, al$chrom[[i]], al$pos[[i]], flank)
      assign(k, t, envir = cache)
      t
    }
    s <- as.character(tmpl$seq)
    j <- tmpl$snp_i
    snp_i[[i]] <<- j
    ref <- al$ref[[i]]
    alt <- al$alt[[i]]
    if (!identical(alt, ref)) {
      left <- if (j > 1L) substr(s, 1L, j - 1L) else ""
      right_from <- j + nchar(ref)
      right <- if (right_from <= nchar(s)) substr(s, right_from, nchar(s)) else ""
      s <- paste0(left, alt, right)
    }
    s
  }, character(1))
  list(seq = stats::setNames(out, al$allele), snp_i = snp_i, pos = as.integer(al$pos))
}

#' Allele x arm product matrix
#'
#' The shipped AS primers carry a deliberate stabilising mismatch, so an exact
#' virtual PCR of them finds no product at all.  The matrix rebuilds the
#' template-matched AS primer for each arm (the same `make_as_primer()` the
#' design's own amplicon screen uses) on every allele's window, so the tile
#' answers "does this arm product on this allele" without the stabiliser
#' confusing the answer.  A 3'-terminal mismatch is still no product: the arm
#' is required to product on its own allele only.
#' @keywords internal
#' @noRd
system_allele_matrix <- function(windows, designs, ref_arm) {
  seqs <- Biostrings::DNAStringSet(windows$seq)
  arms <- c(
    REF = ref_arm,
    vapply(designs, function(m) m$assay$as_alt[[1L]], character(1))
  )
  out <- matrix(
    NA_integer_,
    nrow = length(windows$seq), ncol = length(arms),
    dimnames = list(names(windows$seq), names(arms))
  )
  # the reference arm shares the anchor's AS geometry (length, strand, offset);
  # every ALT arm uses its own design's geometry.  The allele base written into
  # the primer is the reference base for REF and that arm's allele for ALT.
  anchor <- designs[[1L]]
  geometry <- function(d, bases) {
    list(
      len = as.integer(d$assay$as_len[[1L]]),
      strand = as.character(d$assay$strand[[1L]]),
      voff = as.integer(d$as_variant_offset %||% 0L),
      bases = bases,
      ref_len = as.integer(nchar(as.character(d$snp$ref[[1L]]))),
      pos = as.integer(d$snp$pos[[1L]]),
      com = as.character(d$assay$com[[1L]])
    )
  }
  # a shared arm carries ONE allele base: the reference base for REF and that
  # arm's own alt for each ALT.  Applying the row's own alt to every arm made
  # the ALT arm match the reference window (it was built with the reference
  # base there), which is the opposite of discrimination.
  specs <- list(REF = geometry(
    anchor, rep(as.character(anchor$snp$ref[[1L]]), length(windows$seq))
  ))
  for (nm in names(designs)) {
    specs[[nm]] <- geometry(
      designs[[nm]],
      rep(as.character(designs[[nm]]$snp$alt[[1L]]), length(windows$seq))
    )
  }
  for (a in names(specs)) {
    sp <- specs[[a]]
    primers <- vapply(seq_along(windows$seq), function(i) {
      anchor_i <- as_anchor(windows$snp_i[[i]], sp$ref_len, sp$strand, sp$voff)
      make_as_primer(
        windows$seq[[i]], anchor_i, sp$len, sp$bases[[i]],
        strand = sp$strand, variant_offset = sp$voff
      )
    }, character(1))
    # the pool is one call per arm: the shared COM is scanned once, and each
    # arm's products land on the allele rows they came from.  An arm designed
    # at a different site is not applicable to this allele's window: a primer
    # anchored at the wrong position answers nothing, so the tile stays NA
    # rather than reporting a false negative (ADR 0230).
    for (i in seq_along(primers)) {
      if (!identical(as.integer(windows$pos[[i]]), sp$pos)) {
        next
      }
      # the AS primer binds its own strand: on a minus-strand design it is the
      # reverse primer of the virtual PCR, with the COM on the plus strand
      pair <- if (identical(sp$strand, "-")) {
        c(F = sp$com, R = primers[[i]])
      } else {
        c(F = primers[[i]], R = sp$com)
      }
      res <- suppressWarnings(in_silico_pcr(pair[["F"]], pair[["R"]], seqs[i]))
      if (nrow(res)) {
        out[i, a] <- res$width[[1L]]
      }
    }
  }
  out
}
