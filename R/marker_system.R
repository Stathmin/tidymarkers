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
#'   one per designed allele and chemistry, named `allele|scheme`), `arms` (one
#'   row per primer: `primer`, `role`, `allele`, `scheme`, `tm`, `gc`,
#'   `strand`), `system` (one row per allele and requested chemistry, with
#'   `ok`, `verdict` and the `cause` when a chemistry was refused), `ref_arm`
#'   and `com` (named by chemistry; `NA` for a chemistry without a KASP-style
#'   REF/COM), `shared_com` (named logical), `allele_matrix` (a named list of
#'   allele x arm matrices, one per chemistry: KASP cells are product widths,
#'   CAPS cells are digest signatures), `matrix_notes` (why a chemistry has no
#'   matrix), `compatibility` (the one-tube dimer table),
#'   `screen` (the one genome screen's counters: `genome_screens`,
#'   `blast_calls`, `unique_primers`, `duplicates`, `dropped` markers and
#'   `dropped_primers`),
#'   `uncovered` (alleles no requested chemistry designed), `region_results`
#'   (every other region candidate that was designed), `avoid_unread` (kept in
#'   the schema and always empty: every chemistry reads the layer, ADR 0234),
#'   `avoid_skipped` (allele rows on
#'   another chromosome, screened by traps and the allele matrix rather than by
#'   the objective), `chain`, `provenance` and `plan`.
#'
#'   The allele matrix is allele-level: it compares the plan's haplotypes only
#'   (exact, or within the design's mismatch allowance).  It says nothing about
#'   genome-wide specificity; the trap rows (for example an `AS_alt` hit on a
#'   homoeolog with one mismatch) still apply.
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

  # every requested chemistry is run on every allele: a target's ladder would
  # stop at the first winner, which is why a second requested chemistry used to
  # vanish (the system table had one scheme per allele, not one row per
  # allele x scheme).  `chemistries_for_task` keeps the refused ids so they can
  # be reported, instead of marker_tech() dropping them silently when one
  # compatible scheme survives.
  chem <- normalise_system_chemistries(chemistries, context)
  task_allowed <- marker_schemes_for(task)$scheme
  allowed <- intersect(chem, task_allowed)

  plan_for <- function(tgt, schemes, avoid_tbl, plan_task = task) {
    p <- marker_plan(genome, region = context$region) + marker_targets(tgt)
    if (!is.null(context$variants) || !is.null(context$haplotypes) || !is.null(context$depth)) {
      p <- p + marker_context(
        variants = context$variants, haplotypes = context$haplotypes,
        depth = context$depth
      )
    }
    if (nrow(avoid_tbl)) {
      p <- p + marker_context(avoid = avoid_tbl)
    }
    # the solver narrows this union per target (chromosome and self); the plan's
    # `avoid` field keeps the loop target's own table for provenance, and each
    # marker records the slice it actually screened
    p$avoid_union <- avoid_union
    p <- p + marker_tech(schemes = schemes, task = plan_task)
    if (!is.null(context$costs)) p <- p + marker_tech(costs = context$costs)
    if (!is.null(traps)) {
      p <- p + marker_traps(traps) + marker_trap_policy(policy)
    }
    # the final whole-primer screen is batched across the system's markers, so
    # each KASP design skips its own pass and the system runs one (item 3)
    p$defer_specificity <- TRUE
    p
  }

  # One plan per (allele, scheme), not one plan for the whole grid: a solve
  # stops at the cheapest scheme that designs a target and reports one marker
  # per target, so a single multi-scheme plan would return the first winner and
  # lose the other requested chemistries.  The system needs a marker per
  # (allele, chemistry), so the solver is asked once per pair; the shared cache
  # makes a repeated (target, scheme) a cache hit, not a second design.
  cache <- new.env(parent = emptyenv())
  runs <- list()
  for (i in seq_len(nrow(alt_rows))) {
    tgt <- targets[i, , drop = FALSE]
    av <- system_avoid(al, tgt, context_avoid)
    target_key_i <- target_key(tgt)
    for (sc in chem) {
      key <- paste(alt_rows$allele[[i]], sc, sep = "|")
      if (!sc %in% allowed) {
        runs[[length(runs) + 1L]] <- list(
          allele = alt_rows$allele[[i]], scheme = sc, key = key,
          target = target_key_i, plan = NULL, run = NULL,
          skip_cause = gettextf(
            "scheme `%s` does not answer the `%s` task", sc, task
          ),
          avoid_skipped = av$skipped
        )
        next
      }
      p <- plan_for(tgt, sc, av$table)
      # a per-locus budget that cuts the solve is a bounded answer, not a
      # crash: the row keeps the budget message and the chain says so
      # purrr wraps the condition, so the budget is recognised by its own
      # message; any other error still stops the design
      .s0 <- proc.time()[["elapsed"]]
      solved <- tryCatch(
        rlang::exec(marker_solve, p, !!!dots, cache = cache),
        error = function(e) e
      )
      perf_add(paste0("solve_", sc), proc.time()[["elapsed"]] - .s0, 1L)
      timed_out <- inherits(solved, "error") &&
        grepl("max_seconds_per_locus", conditionMessage(solved), fixed = TRUE)
      if (inherits(solved, "error") && !timed_out) {
        stop(solved)
      }
      runs[[length(runs) + 1L]] <- list(
        allele = alt_rows$allele[[i]], scheme = sc, key = key,
        target = target_key_i, plan = p,
        run = if (timed_out) NULL else solved,
        skip_cause = if (timed_out) conditionMessage(solved) else NA_character_,
        avoid_skipped = av$skipped
      )
    }
  }
  # the returned plan names the whole requested ladder.  marker_tech() still
  # narrows a task mismatch, so build the provenance plan from the schemes that
  # passed the task and let the system table report the refused ones.
  base_schemes <- if (length(allowed)) intersect(chem, allowed) else chem
  base_task <- if (length(allowed)) task else "any"
  base_avoid <- system_avoid(al, targets[1L, , drop = FALSE], context_avoid)$table
  plan <- plan_for(targets[1L, , drop = FALSE], base_schemes, base_avoid, base_task)
  plan$task <- task

  # one report row per (allele, scheme), found by its own target key: the solve
  # report also carries the region candidates, and the alleles are a subset of
  # them, not the only targets (ADR 0230).  A refused or skipped scheme still
  # gets a row with its cause, so no requested chemistry disappears.
  alt_key <- target_key(targets)
  designs_info <- dplyr::bind_rows(lapply(runs, function(r) {
    if (is.null(r$run)) {
      return(tibble::tibble(
        allele = r$allele, scheme = r$scheme, key = r$key,
        ok = FALSE, cause = r$skip_cause, verdict = "fail",
        discrimination = NA_real_, marker = list(NULL)
      ))
    }
    rr <- r$run$report
    hit <- match(r$target, target_key(rr))
    if (is.na(hit)) {
      abort_msg(gettextf(
        "The design for allele %s (%s) is missing from its own solve report.",
        r$allele, r$scheme
      ))
    }
    m <- rr$marker[[hit]]
    ok <- isTRUE(rr$ok[[hit]]) && !is.null(m)
    a <- r$run$attempts
    a <- a[a$label == r$allele & a$scheme == r$scheme, , drop = FALSE]
    cause <- if (ok) {
      NA_character_
    } else if (nrow(a) && !is.na(a$cause[[1L]])) {
      as.character(a$cause[[1L]])
    } else {
      gettext("the scheme returned no marker and gave no reason")
    }
    tibble::tibble(
      allele = r$allele, scheme = r$scheme, key = r$key,
      ok = ok, cause = cause, verdict = system_verdict(m, ok),
      discrimination = system_discrimination(m), marker = list(m)
    )
  }))

  markers <- designs_info$marker
  names(markers) <- designs_info$key
  # one whole-primer screen for the whole system, not one per allele.  The
  # backend is the one the designs used: `cores` is what a single design turned
  # into a BPPARAM, and the batch must not fall back to a serial query.
  bp <- dots$BPPARAM %||% marker_bpparam(dots$cores %||% getOption("tidymarkers.cores", 1L))
  screened <- screen_system(markers, genome, BPPARAM = bp)
  markers <- screened$markers
  # screen_system drops a rejected marker from its list, so assign by key:
  # positional assignment recycles one survivor onto every row (a KASP marker
  # then answers as another chemistry's).
  designs_info$design <- designs_info$marker
  designs <- designs_info$design
  names(designs) <- designs_info$key
  designs <- designs[!vapply(designs, is.null, logical(1))]
  designs_info$marker <- unname(markers[designs_info$key])
  # the screen attached site/product classes; refresh the verdict those criteria
  # decide (the caps acceptance loops below may still refuse a row later)
  for (i in seq_len(nrow(designs_info))) {
    if (!is.null(designs_info$marker[[i]])) {
      designs_info$verdict[[i]] <- system_verdict(designs_info$marker[[i]], TRUE)
    }
  }
  designs_info$designed <- designs_info$ok
  # a screened-out design keeps its row, its arms and (below) its matrix
  # column; it loses only `ok`, and its cause names the gate and the hit
  for (i in seq_len(nrow(designs_info))) {
    if (!designs_info$designed[[i]] || !is.null(designs_info$marker[[i]])) next
    r <- screened$rejected[[designs_info$key[[i]]]]
    hit <- if (is.null(r) || is.na(r$answer)) "" else gettextf(" (%s)", r$answer)
    designs_info$ok[[i]] <- FALSE
    designs_info$cause[[i]] <- if (is.null(r)) {
      gettext("marker_screened_out: the whole-primer screen dropped it")
    } else {
      gettextf(
        "marker_screened_out: %s answered %s%s", r$gate, r$status, hit
      )
    }
    designs_info$verdict[[i]] <- "fail"
  }

  # (C) one candidate per allele, chosen from the persisted tables: the signal
  # vectors must tell the alleles apart, then worst-case separation, then cost
  suite <- tryCatch(
    system_suite_choose(
      genome, al, markers, context$costs,
      as.integer(dots$flank %||% 250L), policy
    ),
    error = function(e) NULL
  )
  # the adverse set A the selection read: traps, the avoid set and the other
  # alleles, one row per (candidate, adverse) with the per-arm mismatch class
  # and the expected product where the screen measured one (ADR 0236 section 4)
  adverse <- dplyr::bind_rows(lapply(names(markers), function(nm) {
    m <- markers[[nm]]
    rows <- list()
    h <- m$trap_hits
    if (!is.null(h) && nrow(h)) {
      rows[[length(rows) + 1L]] <- tibble::tibble(
        candidate = nm, class = "trap", adverse = as.character(h$homolog_id),
        chrom = as.character(h$chrom),
        mismatches = as.integer(h$mismatches),
        product = as.integer(h$end - h$start + 1L),
        readout = NA_character_
      )
    }
    a <- m$avoid_hits
    if (!is.null(a) && nrow(a)) {
      rows[[length(rows) + 1L]] <- tibble::tibble(
        candidate = nm, class = "avoid", adverse = as.character(a$template),
        chrom = NA_character_, mismatches = NA_integer_, product = NA_integer_,
        readout = as.character(a$readout)
      )
    }
    o <- m$layer_haplotype_hits
    if (!is.null(o) && nrow(o)) {
      rows[[length(rows) + 1L]] <- tibble::tibble(
        candidate = nm, class = "allele", adverse = as.character(o$haplotype),
        chrom = NA_character_, mismatches = NA_integer_, product = NA_integer_,
        readout = as.character(o$readout)
      )
    }
    dplyr::bind_rows(rows)
  }))
  if (is.null(adverse) || !nrow(adverse)) {
    adverse <- tibble::tibble(
      candidate = character(), class = character(), adverse = character(),
      chrom = character(), mismatches = integer(), product = integer(),
      readout = character()
    )
  }
  # one matrix and one arm set per chemistry: a REF arm or COM from one
  # chemistry never appears in another chemistry's matrix
  scheme_info <- lapply(chem, function(sc) {
    system_scheme_info(genome, al, sc, designs_info, haplotypes = context$haplotypes)
  })
  names(scheme_info) <- chem
  ref_arm <- stats::setNames(
    vapply(chem, function(sc) scheme_info[[sc]]$ref_arm, character(1)), chem
  )
  com <- stats::setNames(
    vapply(chem, function(sc) scheme_info[[sc]]$com, character(1)), chem
  )
  shared_com <- stats::setNames(
    vapply(chem, function(sc) scheme_info[[sc]]$shared_com, logical(1)), chem
  )
  # the two exits are counted separately: a design the system refused and a
  # marker the screen dropped are different losses (T5)
  rejects <- system_rejection_counts(designs_info)

  # one block per accepted marker (T2): the marker's own REF and ALT at its
  # own site, plus the summary of which alleles it separates
  marker_blocks <- lapply(scheme_info, `[[`, "blocks")
  separation <- dplyr::bind_rows(lapply(scheme_info, `[[`, "separation"))
  # the old field name stays an alias of the blocks
  allele_matrix <- marker_blocks
  matrix_notes <- stats::setNames(
    vapply(chem, function(sc) scheme_info[[sc]]$note, character(1)), chem
  )
  # CAPS acceptance (T4): the pair must form on every allele in the plan and
  # its own fragment vector must differ from every other allele's
  for (sc in names(marker_blocks)) {
    for (i in seq_len(nrow(designs_info))) {
      if (!designs_info$designed[[i]] || designs_info$scheme[[i]] != sc) next
      if (!designs_info$ok[[i]]) next
      a <- designs_info$allele[[i]]
      acc <- caps_acceptance(marker_blocks[[sc]][[a]], a)
      if (isTRUE(acc$ok)) next
      designs_info$ok[[i]] <- FALSE
      designs_info$verdict[[i]] <- "fail"
      designs_info$cause[[i]] <- acc$cause
    }
  }
  # a designed marker that products nothing on its own allele cannot be used;
  # the measurement is the cause, and the row keeps it instead of reading ok
  for (sc in names(marker_blocks)) {
    for (i in seq_len(nrow(designs_info))) {
      if (!designs_info$designed[[i]] || designs_info$scheme[[i]] != sc) next
      if (!designs_info$ok[[i]]) next
      a <- designs_info$allele[[i]]
      block <- marker_blocks[[sc]][[a]]
      if (is.null(block) || !a %in% rownames(block)) next
      col <- if ("ALT" %in% colnames(block)) "ALT" else "PRODUCT"
      if (!is.na(block[a, col])) next
      designs_info$ok[[i]] <- FALSE
      designs_info$verdict[[i]] <- "fail"
      designs_info$cause[[i]] <- gettextf(
        "no_product: the %s pair gives no product on its own allele", sc
      )
    }
  }
  # T20: each accepted block records its worst class colour for the renderer
  for (sc in names(marker_blocks)) {
    for (nm in names(marker_blocks[[sc]])) {
      mk <- markers[[paste(nm, sc, sep = "|")]]
      if (!is.null(mk)) {
        attr(marker_blocks[[sc]][[nm]], "severity_colour") <- marker_severity_colour(mk)
      }
    }
  }
  arms <- dplyr::bind_rows(lapply(scheme_info, `[[`, "arms"))
  if (is.null(arms) || !nrow(arms)) arms <- empty_system_arms()
  pool <- arms[!is.na(arms$primer) & nzchar(arms$primer), , drop = FALSE]
  pool <- pool[!duplicated(pool$primer), , drop = FALSE]
  pool <- stats::setNames(
    pool$primer,
    paste(pool$scheme, pool$role, pool$allele, sep = ":")
  )
  compatibility <- if (length(pool)) {
    primer_set_compatibility(pool)
  } else {
    tibble::tibble(
      a = character(), b = character(), kind = character(),
      run = integer(), dg = numeric(), pass = logical()
    )
  }

  # one row per allele and requested chemistry, reference included: the
  # reference row says whether that chemistry produced an anchor arm at all
  sys_rows <- list()
  for (i in seq_len(nrow(al))) {
    for (sc in chem) {
      if (al$role[[i]] == "ref") {
        dr <- designs_info[designs_info$scheme == sc & designs_info$ok, , drop = FALSE]
        ok_ref <- nrow(dr) > 0L
        causes <- designs_info$cause[designs_info$scheme == sc]
        causes <- causes[!is.na(causes) & nzchar(causes)]
        cause <- if (ok_ref) {
          NA_character_
        } else if (length(causes)) {
          causes[[1L]]
        } else {
          gettextf("no non-reference allele was designed with `%s`", sc)
        }
        sys_rows[[length(sys_rows) + 1L]] <- tibble::tibble(
          allele = al$allele[[i]], role = al$role[[i]],
          chrom = al$chrom[[i]], pos = al$pos[[i]],
          ref = al$ref[[i]], alt = al$alt[[i]], scheme = sc,
          ok = ok_ref, verdict = if (ok_ref) "pass" else "fail",
          discrimination = NA_real_, cause = cause
        )
        next
      }
      j <- match(paste(al$allele[[i]], sc, sep = "|"), designs_info$key)
      if (is.na(j)) {
        abort_msg(gettextf(
          "The design row for allele %s (%s) is missing from the system table.",
          al$allele[[i]], sc
        ))
      }
      sys_rows[[length(sys_rows) + 1L]] <- tibble::tibble(
        allele = al$allele[[i]], role = al$role[[i]],
        chrom = al$chrom[[i]], pos = al$pos[[i]],
        ref = al$ref[[i]], alt = al$alt[[i]], scheme = sc,
        ok = designs_info$ok[[j]], verdict = designs_info$verdict[[j]],
        discrimination = designs_info$discrimination[[j]],
        cause = designs_info$cause[[j]]
      )
    }
  }
  system <- dplyr::bind_rows(sys_rows)

  # every other region candidate that was solved, named so a caller can see the
  # search did not stop at the allele sites (ADR 0230); the allele targets are
  # already reported above, so they are removed by key
  region_results <- NULL
  if (!is.null(context$region)) {
    rr <- dplyr::bind_rows(lapply(runs, function(r) {
      if (is.null(r$run)) NULL else r$run$report
    }))
    rr <- rr[!target_key(rr) %in% alt_key, , drop = FALSE]
    rr <- rr[!duplicated(paste(target_key(rr), rr$scheme)), , drop = FALSE]
    region_results <- tibble::tibble(
      label = rr$label, chrom = rr$chrom, pos = rr$pos,
      ref = rr$ref, alt = rr$alt, scheme = rr$scheme,
      ok = rr$ok, tried = rr$tried
    )
  }

  # `avoid_unread` stays in the schema and is always empty: every chemistry
  # reads the avoid set in its own readout (ADR 0234), so no scheme can be
  # refused for failing to read it
  avoid_unread <- character()
  avoid_skipped <- dplyr::bind_rows(lapply(seq_along(runs), function(i) {
    s <- runs[[i]]$avoid_skipped
    if (!nrow(s)) {
      return(NULL)
    }
    s$target <- runs[[i]]$allele
    s
  }))
  if (is.null(avoid_skipped) || !nrow(avoid_skipped)) {
    avoid_skipped <- tibble::tibble(
      target = character(), haplotype = character(), chrom = character(),
      pos = integer(), ref = character(), alt = character(), source = character()
    )
  }

  # the system's chain is the plan's chain over every allele, plus the
  # design-time inputs the first designed marker recorded
  chain <- plan_chain_of(plan)
  chain$targets <- list(n = nrow(al), labels = as.character(al$allele))
  designed <- which(!vapply(markers, is.null, logical(1)))
  anchor <- if (length(designed)) markers[[designed[[1L]]]] else NULL
  anchor_chain <- if (is.null(anchor)) list() else anchor$chain %||% list()
  chain <- c(chain, anchor_chain[intersect(names(anchor_chain), DESIGN_CHAIN_ENTRIES)])
  # a per-locus time budget that cut a search short is the same visible flag a
  # BLAST hit cap sets: the answer was bounded, not complete (ADR 0236 s.7)
  budget <- grep(
    "max_seconds_per_locus", designs_info$cause %||% character(),
    value = TRUE
  )
  chain$bounded <- list(cut = length(budget) > 0L, reasons = unique(budget))
  structure(
    list(
      system = system, markers = markers, designs = designs, suite = suite,
      adverse = adverse,
      rejected_designs = system_rejected_designs(designs_info),
      screen = c(screened$counters, rejects),
      arms = arms,
      ref_arm = ref_arm, com = com, shared_com = shared_com,
      marker_blocks = marker_blocks, allele_matrix = allele_matrix,
      separation = separation, matrix_notes = matrix_notes,
      compatibility = compatibility,
      uncovered = unique(al$allele[!vapply(
        al$allele,
        function(a) any(system$ok[system$allele == a]), logical(1)
      )]),
      region_results = region_results,
      avoid_unread = avoid_unread,
      avoid_skipped = avoid_skipped,
      region = context$region,
      chain = chain,
      provenance = list(
        schemes = unique(designs_info$scheme[designs_info$designed]),
        limits = if (is.null(anchor)) NULL else anchor$limits,
        avoid_source = if (is.null(context_avoid)) "alleles" else "alleles + context",
        trap_engine = if (is.null(traps)) "none" else "homolog_trap_hits",
        trap_method = if (is.null(traps)) "none" else "vmatchPattern",
        traps = traps,
        stamps = marker_provenance_stamps()
      ),
      plan = plan,
      attempts = dplyr::bind_rows(lapply(runs, function(r) {
        if (is.null(r$run)) NULL else r$run$attempts
      }))
    ),
    class = c("marker_system", "list")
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
  cat(
    "<marker_system>", nrow(x$system), "allele x chemistry row(s),",
    length(x$markers), "marker(s)\n"
  )
  print(x$system[, c(
    "allele", "role", "scheme", "ok", "verdict", "discrimination", "cause"
  )], ...)
  cat(
    "uncovered:",
    if (length(x$uncovered)) paste(x$uncovered, collapse = ", ") else "none", "\n"
  )
  cat("chain:", if (length(x$chain)) paste(names(x$chain), collapse = ", ") else "none", "\n")
  if (!is.null(x$screen)) {
    cat(
      "screen:", x$screen$genome_screens, "genome pass(es),",
      x$screen$unique_primers, "unique primer(s),", x$screen$dropped,
      "candidate(s) dropped by cheap gates\n"
    )
  }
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
  keys <- names(object$markers)
  marker_for <- function(row) {
    key <- paste(row$allele, row$scheme, sep = "|")
    m <- object$markers[[key]]
    if (!is.null(m)) {
      return(m)
    }
    if (row$role == "ref") {
      cand <- keys[sub("^.*\\|", "", keys) == row$scheme]
      if (length(cand)) {
        return(object$markers[[cand[[1L]]]])
      }
    }
    NULL
  }
  eval_for <- function(m) {
    if (is.null(m)) {
      return(NULL)
    }
    ev <- m$evaluation
    if (is.data.frame(ev)) {
      return(ev)
    }
    tryCatch(marker_design_checks(m), error = function(e) NULL)
  }
  out <- dplyr::bind_rows(lapply(seq_len(nrow(object$system)), function(i) {
    row <- object$system[i, ]
    ev <- eval_for(marker_for(row))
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
  blocks <- x$marker_blocks %||% x$allele_matrix
  rows <- list()
  for (sc in names(blocks)) {
    for (marker in names(blocks[[sc]])) {
      b <- blocks[[sc]][[marker]]
      if (is.null(b) || !nrow(b)) next
      val <- as.vector(b)
      # a CAPS block carries a digest signature ("129+143") beside the product
      # width; a bar chart needs the numeric part, the text travels as `label`
      rows[[length(rows) + 1L]] <- tibble::tibble(
        allele = rep(rownames(b), times = ncol(b)),
        arm = rep(colnames(b), each = nrow(b)),
        width = suppressWarnings(as.numeric(val)),
        label = as.character(val), scheme = sc, marker = marker
      )
    }
  }
  d <- dplyr::bind_rows(rows)
  if (!nrow(d)) {
    d <- tibble::tibble(
      allele = x$system$allele, arm = NA_character_, width = NA_real_,
      label = NA_character_, scheme = NA_character_, marker = NA_character_
    )
  }
  d$width[is.na(d$width)] <- 0
  ggplot2::ggplot(d, ggplot2::aes(x = .data$allele, y = .data$width, fill = .data$arm)) +
    ggplot2::geom_col(position = "dodge") +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$label),
      position = ggplot2::position_dodge(width = 0.9),
      vjust = -0.3, size = 2.6
    ) +
    ggplot2::facet_wrap(~ .data$scheme + .data$marker, scales = "free_y") +
    ggplot2::labs(
      x = NULL, y = "product (bp)", fill = "arm",
      # T20: every matrix plot names the class colour scale
      subtitle = severity_scale_caption(),
      # a budget that cut the design is a bounded answer: the plot says so
      # instead of letting the matrix read as complete (ADR 0236 s.7)
      caption = if (isTRUE(x$chain$bounded$cut)) {
        paste(
          "bounded: max_seconds_per_locus cut the search -",
          paste(unique(x$chain$bounded$reasons), collapse = "; ")
        )
      } else {
        NULL
      }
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

  allele_rows <- sys[!duplicated(sys$allele), , drop = FALSE]
  allele_status <- vapply(allele_rows$allele, function(a) {
    if (any(sys$ok[sys$allele == a])) "ok" else "violated"
  }, character(1))
  allele_id <- paste0("allele:", allele_rows$allele)
  add_node(
    name = allele_id, label = allele_rows$allele, stage = "alleles",
    kind = "allele", node_class = "allele", hard = FALSE,
    status = allele_status
  )
  for (scheme in unique(sys$scheme)) {
    hit_ok <- sys$ok[sys$scheme == scheme]
    chem_status <- if (length(hit_ok) && all(hit_ok)) "ok" else "violated"
    add_node(
      name = paste0("chemistry:", scheme), label = scheme,
      stage = "chemistries", kind = "chemistry", node_class = "chemistry",
      hard = FALSE, status = chem_status
    )
  }
  com_schemes <- names(x$shared_com)[!is.na(x$shared_com) & x$shared_com]
  for (scheme in com_schemes) {
    add_node(
      name = paste0("com:", scheme), label = paste("shared COM", scheme),
      stage = "com", kind = "merge", node_class = "com", hard = FALSE,
      status = "ok"
    )
  }

  ev_all <- dplyr::bind_rows(lapply(x$markers, function(m) {
    ev <- m$evaluation
    if (is.null(ev)) {
      tryCatch(marker_design_checks(m), error = function(e) NULL)
    } else {
      ev
    }
  }))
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

  allele_node <- function(a) allele_id[match(a, allele_rows$allele)]
  for (i in seq_len(nrow(sys))) {
    if (sys$role[[i]] == "ref") next
    if (!is.na(sys$scheme[[i]])) {
      add_edge(
        allele_node(sys$allele[[i]]),
        paste0("chemistry:", sys$scheme[[i]]), "targets"
      )
    }
  }
  for (i in seq_len(nrow(sys))) {
    key <- paste(sys$allele[[i]], sys$scheme[[i]], sep = "|")
    m <- x$markers[[key]]
    if (is.null(m) && sys$role[[i]] == "ref") {
      cand <- names(x$markers)[
        sub("^.*\\|", "", names(x$markers)) == sys$scheme[[i]]
      ]
      if (length(cand)) m <- x$markers[[cand[[1L]]]]
    }
    ev <- if (is.null(m)) {
      NULL
    } else if (is.data.frame(m$evaluation)) {
      m$evaluation
    } else {
      tryCatch(marker_design_checks(m), error = function(e) NULL)
    }
    for (criterion in unique(ev$criterion)) {
      add_edge(allele_node(sys$allele[[i]]), paste0("gate:", criterion), "targets")
    }
    add_edge(
      allele_node(sys$allele[[i]]), "gate:coverage",
      if (sys$allele[[i]] %in% x$uncovered) "uncovered" else "targets"
    )
  }
  if (length(com_schemes)) {
    for (scheme in com_schemes) {
      for (id in allele_id) add_edge(id, paste0("com:", scheme), "shares_com")
    }
  }
  blocked <- names(x$markers)[vapply(
    x$markers, function(m) !is.null(m$trap_note), logical(1)
  )]
  if (length(blocked) && is.data.frame(trap_tbl) && nrow(trap_tbl)) {
    blocked_alleles <- unique(sub("\\|.*$", "", blocked))
    for (i in seq_len(nrow(trap_tbl))) {
      for (allele in blocked_alleles) {
        add_edge(paste0("trap:", i), allele_node(allele), "blocked_by_trap")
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

#' The requested chemistries, resolved but not silently narrowed
#'
#' `marker_tech()` drops an explicitly requested scheme that does not answer the
#' task when at least one compatible scheme remains.  A system must report that
#' refusal as a row, so the system resolves the ids here and checks the task in
#' the loop instead.
#' @param chemistries the caller's allow-list, or `NULL`.
#' @param context the plan whose `schemes` are inherited when the argument is
#'   `NULL`.
#' @return a unique character vector of canonical scheme ids.
#' @keywords internal
#' @noRd
normalise_system_chemistries <- function(chemistries, context) {
  ids <- chemistries %||% context$schemes %||% per_locus_schemes()
  if (!length(ids)) {
    abort_msg("At least one chemistry must be requested.")
  }
  out <- vapply(
    as.character(ids),
    function(s) resolve_scheme(s)$scheme,
    character(1),
    USE.NAMES = FALSE
  )
  unique(out)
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
