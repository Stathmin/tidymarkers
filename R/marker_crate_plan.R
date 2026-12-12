# =============================================================================
#  marker_crate_plan.R  --  the terminal, plan-native crate entry point
# =============================================================================
#  A solved plan is the only design input.  This file accepts the plan (or its
#  solved run), exports it as one crate, and keeps the deprecated
#  data-and-policy call as a wrapper that builds a plan first.  The input
#  admission, candidate ranking and record helpers live in marker_crate.R.
# =============================================================================

#' Build one reproducible marker crate from a solved plan
#'
#' `marker_crate()` is the terminal, plan-native step: it takes a
#' [marker_plan()] (and optionally the [marker_solve()] result), writes the
#' panel artefact, the GWAS/dossier/selection sidecars, the specificity scan and
#' the RO-Crate record.  It does not design anything itself; the plan carries
#' the targets, their policy and the available chemistries.
#'
#' Target policy belongs in the plan: [marker_crate_policy()] takes
#' `allow_linked_targets`, `ld_min`, `maf_min` and the optional `dossier`, and
#' [marker_tech()] takes the allowed `schemes`.  The old data-and-policy
#' signature is a deprecated wrapper that builds a plan and warns; its defaults
#' are unchanged.
#'
#' @param plan a `marker_plan`, built with [marker_plan()], [marker_crate_policy()],
#'   [marker_targets()] (which carries the GWAS locus table) and [marker_tech()].
#' @param run optional `marker_solved` for this plan.  When supplied it is
#'   exported as-is; design arguments in `...` are then refused.
#' @param dir the crate directory to write.
#' @param created optional crate timestamp; see [marker_artefact()].
#' @param ... design knobs passed to [marker_solve()] when `run` is `NULL`, e.g.
#'   `flank` or `cores`.
#' @return the crate directory, a character vector of length one.
#' @examples
#' \dontrun{
#' plan <- marker_plan(marker_genome("soybean.fa", build = "Wm82.a4.v1")) +
#'   marker_crate_policy(dossier = "locus-dossier.tsv", ld_min = 0.8) +
#'   marker_targets("gwas-loci.tsv") +
#'   marker_targets("candidate-variants.tsv") +
#'   marker_tech(preset = "kasp")
#' marker_crate(plan, dir = "crate")
#' }
#' @family plan
#' @export
marker_crate <- function(plan, run = NULL, dir = tempfile("marker-crate"),
                         created = NULL, ...) {
  dots <- rlang::list2(...)
  if (!inherits(plan, "marker_plan")) {
    return(crate_legacy(plan, run, dir, created, dots))
  }
  forbidden <- c(
    "gwas", "dossier", "genome", "variants", "coordinates", "haplotypes",
    "phasing", "chemistries", "schemes", "preset", "exclude", "costs",
    "priors", "index", "maf_min", "ld_min",
    "specificity_scope", "specificity_report", "allow_linked_targets"
  )
  bad <- intersect(names(dots), forbidden)
  if (length(bad)) {
    abort_msg(gettextf(
      paste0(
        "`marker_crate()` only exports a solved plan; move %s to ",
        "marker_targets(), marker_crate_policy() or marker_tech()."
      ),
      paste0("`", bad, "`", collapse = ", ")
    ))
  }
  chain <- if (inherits(run, "marker_solved")) {
    run$chain %||% plan_chain_of(plan)
  } else {
    plan_chain_of(plan)
  }
  chain_require("marker_crate", chain)
  crate_plan_crate(plan, run, dir, created, dots)
}

#' Write a crate from a plan and its solved run
#'
#' The export half of [marker_crate()], for a caller that already solved the
#' plan.  The crate reads the plan's target policy and crate context; it never
#' re-runs a design.
#' @param plan a `marker_plan`.
#' @param run a `marker_solved` for `plan`.
#' @param dir the crate directory to write.
#' @return the crate directory, invisibly.
#' @family plan
#' @export
write_marker_crate <- function(plan, run, dir = tempfile("marker-crate")) {
  if (!inherits(plan, "marker_plan")) {
    abort_msg("`plan` must be a marker_plan (see marker_plan()).")
  }
  if (!inherits(run, "marker_solved")) {
    abort_msg("`run` must be a marker_solved (see marker_solve()).")
  }
  chain_require("write_marker_crate", run$chain %||% plan_chain_of(run$plan))
  crate_write(plan, run, dir)
}

# ---- the crate layer on marker_targets() ------------------------------------

# A GWAS table becomes the plan's crate context and its lead targets; a
# candidate table becomes the ranked pool the crate selects from.  Both are
# target *policy*, so they live on the target layer, not in marker_crate().
crate_target_layer <- function(plan, data, dossier = NULL) {
  if (is.null(plan$crate)) plan$crate <- list()
  probe <- if (is.character(data) && length(data) == 1L) {
    crate_input(data, "targets")$data
  } else {
    data
  }
  gwas_like <- all(
    c("locus", "population", "genome_build", "gwas_run") %in% names(probe)
  )
  if (!gwas_like) {
    if (is.null(plan$crate$gwas)) {
      abort_msg(paste0(
        "A candidate table needs the GWAS locus table first: ",
        "add marker_targets(data = gwas) before marker_targets(data = candidates)."
      ))
    }
    variants_in <- crate_input(data, "variants")
    plan$crate$variants_in <- variants_in
    plan$crate$variants <- crate_candidates_input(variants_in, plan$crate$gwas)
    return(plan)
  }
  gwas <- crate_gwas(probe)
  plan$crate$gwas <- gwas
  plan$crate$gwas_in <- crate_input(
    if (is.character(data)) data else gwas, "gwas"
  )
  plan$crate$build <- unique(gwas$genome_build)
  dossier <- dossier %||% plan$crate$dossier_arg
  if (!is.null(dossier)) plan <- crate_set_dossier(plan, dossier)
  lead <- tibble::tibble(
    label = as.character(gwas$locus),
    chrom = as.character(gwas$chrom),
    pos = as.integer(gwas$pos),
    ref = toupper(as.character(gwas$ref)),
    alt = toupper(as.character(gwas$alt)),
    alt2 = NA_character_, type = NA_character_, strand = "+"
  )
  plan$targets <- dplyr::bind_rows(plan$targets, lead)
  plan
}

# Attach dossier evidence to the GWAS context already on the plan.  The policy
# layer may run after the target layer, so this is also reachable from there.
crate_set_dossier <- function(plan, dossier) {
  dossier_in <- crate_input(dossier, "dossier")
  plan$crate$dossier_in <- dossier_in
  plan$crate$dossier <- crate_dossier(dossier_in$data, plan$crate$gwas)
  plan$crate$dossier_arg <- NULL
  plan
}

# ---- the deprecated data-and-policy call ------------------------------------

crate_legacy <- function(gwas, dossier, genome, created, dots) {
  # The old signature is positional: marker_crate(gwas, dossier, genome, ...).
  # In the new formals `dossier` lands in `run`, `genome` in `dir`, and a
  # fourth positional `variants` in `created`.
  if (is.null(dossier)) {
    abort_msg(
      "`marker_crate()` needs a plan (see marker_plan()); the data-and-policy signature is deprecated."
    )
  }
  unnamed <- which(!nzchar(names(dots) %||% character(length(dots))))
  hatch <- unnamed[vapply(
    dots[unnamed],
    function(x) inherits(x, "DNAStringSet") || inherits(x, "marker_genome"),
    logical(1)
  )]
  if (inherits(genome, "DNAStringSet") || inherits(genome, "marker_genome")) {
    genome_arg <- genome
    crate_dir <- dots$dir %||% tempfile("marker-crate")
  } else if (length(hatch)) {
    genome_arg <- dots[[hatch[[1L]]]]
    crate_dir <- genome
    if (is.null(crate_dir) || inherits(crate_dir, "marker_genome")) {
      crate_dir <- tempfile("marker-crate")
    }
    dots <- dots[-hatch]
  } else {
    genome_arg <- dots$genome
    crate_dir <- genome
    if (is.null(crate_dir)) crate_dir <- tempfile("marker-crate")
  }
  dots$dir <- NULL
  dots$genome <- NULL
  if (!inherits(genome_arg, "DNAStringSet") && !inherits(genome_arg, "marker_genome")) {
    abort_msg(
      "`genome` must be a DNAStringSet or a marker_genome (see marker_genome()); use marker_plan(genome)."
    )
  }
  if (!is.null(dots$created)) {
    created <- dots$created
    dots$created <- NULL
  }
  # The old fourth positional argument was `variants`; a timestamp is the only
  # value `created` ever held, so anything else is that positional argument.
  created_is_date <- is.character(created) && length(created) == 1L &&
    grepl("^\\d{4}-\\d{2}-\\d{2}", created)
  if (!is.null(created) && !created_is_date) {
    dots$variants <- dots$variants %||% created
    created <- NULL
  }
  lifecycle::deprecate_warn(
    "0.4.1", "tidymarkers::marker_crate()", "tidymarkers::marker_crate(plan)",
    details = paste(
      "Build a plan with marker_plan() + marker_targets() +",
      "marker_crate_policy() + marker_tech() and pass it to marker_crate(plan)."
    )
  )
  plan <- crate_legacy_plan(gwas, dossier, genome_arg, created, dots)
  dots <- dots[setdiff(names(dots), c(
    "variants", "coordinates", "haplotypes", "phasing", "chemistries", "index",
    "maf_min", "ld_min", "specificity_scope", "specificity_report",
    "allow_linked_targets"
  ))]
  crate_plan_crate(plan, NULL, crate_dir, created, dots)
}

crate_legacy_plan <- function(gwas, dossier, genome, created, dots) {
  # validate the legacy GWAS table up front so its own admission message
  # (`gwas ...`) survives the plan-grammar rewrite
  crate_gwas(if (is.character(gwas) && length(gwas) == 1L) crate_input(gwas, "gwas")$data else gwas)
  variants <- dots$variants
  chemistries <- dots$chemistries %||% "kasp"
  allow_linked_targets <- isTRUE(dots$allow_linked_targets)
  plan <- marker_plan(genome)
  plan <- plan + marker_crate_policy(
    allow_linked_targets = allow_linked_targets,
    ld_min = dots$ld_min, maf_min = dots$maf_min, dossier = dossier
  )
  plan <- plan + marker_targets(data = gwas)
  ctx <- plan$crate
  if (!is.null(variants)) {
    ctx$variants_in <- crate_input(variants, "variants")
    ctx$variants <- crate_candidates_input(ctx$variants_in, ctx$gwas)
  }
  if (!is.null(dots$haplotypes)) {
    plan <- plan + marker_context(haplotypes = dots$haplotypes)
  }
  plan <- plan + marker_tech(schemes = crate_chemistries(chemistries))
  ctx$coordinates <- dots$coordinates
  ctx$offsets <- crate_coordinates(dots$coordinates, ctx$gwas)
  ctx$phasing <- dots$phasing
  ctx$index <- dots$index
  ctx$specificity_scope <- dots$specificity_scope
  ctx$specificity_report <- dots$specificity_report
  ctx$created <- created
  plan$crate <- ctx
  plan
}

# ---- solve (or accept) the run, then export ---------------------------------

crate_plan_crate <- function(plan, run, dir, created, dots) {
  created <- artefact_created(created)
  if (is.null(plan$crate)) plan$crate <- list()
  plan$crate$created <- created
  if (!is.null(run)) {
    if (!inherits(run, "marker_solved")) {
      abort_msg("`run` must be a marker_solved (see marker_solve()).")
    }
    if (length(dots)) {
      abort_msg(gettextf(
        "`run` is already solved; design arguments cannot change it: %s.",
        paste0("`", names(dots), "`", collapse = ", ")
      ))
    }
    if (!is.null(plan$schemes)) {
      wanted <- plan_schemes(plan)
      if (!setequal(run$schemes, wanted)) {
        abort_msg(gettextf(
          "The supplied run used scheme(s) %s, but the plan allows %s; solve the plan or pass a matching run.",
          paste(run$schemes, collapse = ", "), paste(wanted, collapse = ", ")
        ))
      }
    }
    if (is.null(plan$crate$gwas) && nrow(plan$targets)) {
      if (!setequal(as.character(run$report$label), as.character(plan$targets$label))) {
        abort_msg(
          "The supplied run's targets do not match the plan; solve the plan with marker_solve(plan)."
        )
      }
    }
    return(crate_write(plan, run, dir))
  }
  crate_solve_and_write(plan, dir, created, dots)
}

crate_solve_and_write <- function(plan, dir, created, dots) {
  ctx <- plan$crate
  haplotypes <- panel_haplotypes(plan$haplotypes)
  schemes <- if (is.null(plan$schemes) && is.null(plan$costs)) {
    KASP_TECH_PRESETS$kasp
  } else if (is.null(plan$schemes)) {
    KASP_TECH_PRESETS$kasp
  } else {
    plan_schemes(plan)
  }
  if (!is.null(plan$exclude)) schemes <- setdiff(schemes, plan$exclude)
  if (!is.null(ctx$gwas)) {
    candidates <- crate_candidates(
      ctx$variants_in, ctx$gwas, haplotypes, plan$maf_min, plan$ld_min
    )
    selected <- candidates$selected
    selection <- candidates$table
    design_variants <- candidates$variants
    offsets <- ctx$offsets %||% NULL
    if (!is.null(offsets)) {
      selected <- crate_shift(selected, offsets, arg = "target")
      design_variants <- crate_shift(design_variants, offsets, arg = "candidate")
      if (!is.null(haplotypes)) {
        haplotypes <- crate_shift(haplotypes, offsets, arg = "haplotype")
      }
      if ("source_chrom" %in% names(offsets)) {
        selection$source_chrom <- offsets$source_chrom[
          match(selection$chrom, offsets$chrom)
        ]
      }
    }
    ctx$selection <- selection
    ctx$candidates <- candidates$variants
    ctx$candidates_in <- candidates$input
    ctx$build <- unique(ctx$gwas$genome_build)
    ctx$provenance <- crate_provenance(
      ctx$gwas_in, ctx$gwas, ctx$dossier_in, ctx$dossier, candidates$input
    )
  } else {
    selected <- plan$targets
    selection <- crate_selection_from_targets(selected)
    design_variants <- plan$variants
    offsets <- NULL
    ctx$provenance <- ctx$provenance %||% list()
  }
  design <- function(targets) {
    crate_solve_panel(
      plan, targets, ctx, design_variants, haplotypes, schemes, dots, created
    )
  }
  panel <- design(selected)
  reasons <- character()
  if (isTRUE(plan$allow_linked_targets) && !is.null(ctx$gwas)) {
    retry <- crate_retry_linked(
      panel, selected, selection, offsets, reasons, design
    )
    panel <- retry$panel
    selected <- retry$selected
    selection <- retry$selection
    reasons <- retry$reasons
  }
  selection <- crate_selection_trap_scope(selection, panel)
  ctx$selection <- selection
  ctx$linked_reasons <- reasons
  plan$crate <- ctx
  crate_write(plan, panel$solved, dir)
}

crate_solve_panel <- function(plan, targets, ctx, design_variants, haplotypes,
                              schemes, dots, created) {
  solve_plan <- plan
  tid <- if ("target_id" %in% names(targets)) {
    as.character(targets$target_id)
  } else {
    rep(NA_character_, nrow(targets))
  }
  blank <- is.na(tid) | !nzchar(tid)
  tid[blank] <- crate_target_key(targets)[blank]
  tg <- tibble::tibble(
    label = as.character(targets$label %||% targets$locus),
    target_id = tid,
    chrom = as.character(targets$chrom),
    pos = as.integer(targets$pos),
    ref = toupper(as.character(targets$ref)),
    alt = toupper(as.character(targets$alt))
  )
  if (!is.null(design_variants)) solve_plan$variants <- design_variants
  if (!is.null(haplotypes)) solve_plan$haplotypes <- haplotypes
  solve_plan$targets <- normalise_targets(tg)
  solve_plan$schemes <- schemes
  solve_plan$provenance <- ctx$provenance
  solve_plan$created <- created
  run <- rlang::exec(marker_solve, solve_plan, !!!dots, progress = FALSE)
  list(targets = panel_targets(run), solved = run)
}

crate_selection_from_targets <- function(targets) {
  tibble::tibble(
    locus = as.character(targets$label),
    target_id = crate_target_key(targets),
    chrom = as.character(targets$chrom),
    pos = as.integer(targets$pos),
    ref = toupper(as.character(targets$ref)),
    alt = toupper(as.character(targets$alt)),
    is_lead = TRUE,
    population = NA_character_,
    ld_r2 = 1,
    ld_source = "lead",
    maf = NA_real_,
    maf_source = "missing",
    rank = 1L,
    status = "selected",
    trap_scope = NA_character_
  )
}

# A caller-supplied run carries no crate selection table; every target in its
# report is the solved lead.
crate_selection_from_report <- function(report) {
  crate_selection_from_targets(tibble::tibble(
    label = report$label, chrom = report$chrom, pos = report$pos,
    ref = report$ref, alt = report$alt
  ))
}

# ---- the crate export -------------------------------------------------------

crate_write <- function(plan, run, dir) {
  ctx <- plan$crate %||% list()
  created <- artefact_created(ctx$created %||% run$plan$created)
  targets_tbl <- panel_targets(run)
  if (!any(targets_tbl$ok)) {
    abort_msg("The plan designed no marker, so there is nothing to put in the crate.")
  }
  one_pot <- panel_one_pot(targets_tbl)
  panel <- list(targets = targets_tbl, one_pot = one_pot, solved = run)
  report <- run$report
  build <- ctx$build
  if (is.null(build) || !length(build) || all(is.na(build))) {
    build <- index_genome_build(plan$genome)
  }
  build <- build[[1L]]
  gwas <- ctx$gwas %||% tibble::tibble(
    locus = as.character(report$label),
    chrom = as.character(report$chrom),
    pos = as.integer(report$pos),
    ref = toupper(as.character(report$ref)),
    alt = toupper(as.character(report$alt)),
    population = NA_character_,
    genome_build = rep(build, nrow(report)),
    gwas_run = "not_recorded"
  )
  dossier <- ctx$dossier %||% tibble::tibble(
    locus = character(), gene = character(), source = character(),
    source_version = character(), retrieved_at = character(),
    confidence = numeric()
  )
  selection <- ctx$selection %||% crate_selection_from_report(report)
  selected <- tibble::tibble(
    label = as.character(selection$locus[selection$status == "selected"]),
    chrom = as.character(selection$chrom[selection$status == "selected"]),
    pos = as.integer(selection$pos[selection$status == "selected"]),
    ref = toupper(as.character(selection$ref[selection$status == "selected"])),
    alt = toupper(as.character(selection$alt[selection$status == "selected"]))
  )
  gwas_in <- ctx$gwas_in %||% list(
    data = gwas, path = NA_character_, sha256 = hash_object(gwas),
    bytes = NA_integer_, name = "gwas"
  )
  dossier_in <- ctx$dossier_in %||% list(
    data = dossier, path = NA_character_, sha256 = hash_object(dossier),
    bytes = NA_integer_, name = "dossier"
  )
  provenance <- ctx$provenance %||% crate_provenance(
    gwas_in, gwas, dossier_in, dossier, ctx$candidates_in
  )
  run$plan$provenance <- provenance
  run$plan$created <- created
  run$plan$crate <- ctx

  patent_links <- patent_selection_links(
    selection, ctx$candidates %||% selection, plan$maf_min,
    reasons = ctx$linked_reasons %||% character()
  )
  dossier_tbl <- if (nrow(dossier)) {
    dplyr::left_join(dossier, patent_links, by = "locus")
  } else {
    dossier
  }
  artefact_dir <- fs::path(dir, "artefact")
  fs::dir_create(artefact_dir)
  refuse_links(artefact_dir, c(
    "gwas-loci.csv", "dossier.csv", "selection.csv", "specificity.csv",
    "patent-markers.csv", "marker-crate.json", "specificity-report.json"
  ))
  readr::write_csv(gwas, fs::path(artefact_dir, "gwas-loci.csv"))
  readr::write_csv(dossier_tbl, fs::path(artefact_dir, "dossier.csv"))
  readr::write_csv(selection, fs::path(artefact_dir, "selection.csv"))

  for (i in which(targets_tbl$ok)) {
    link <- patent_links[
      match(targets_tbl$target[[i]], patent_links$locus), ,
      drop = FALSE
    ]
    if (nrow(link)) {
      run$report$marker[[i]]$linked <- link
    }
  }
  patent <- tryCatch(
    marker_patent_markers(run),
    error = function(e) NULL
  )
  if (!is.null(patent)) {
    readr::write_csv(patent, fs::path(artefact_dir, "patent-markers.csv"))
  }
  stale_solved <- fs::path(artefact_dir, "solved.rds")
  if (fs::file_exists(stale_solved)) fs::file_delete(stale_solved)
  artefact <- marker_artefact(
    run,
    dir = artefact_dir, created = created, scenario = "J3"
  )

  index <- ctx$index %||% if (is.na(build)) {
    genome_index(plan$genome, strategy = "memory")
  } else {
    genome_index(plan$genome, strategy = "memory", build = build)
  }
  if (!is.na(build)) crate_check_index(index, build)
  specificity <- crate_specificity(panel, index)
  readr::write_csv(specificity, fs::path(artefact_dir, "specificity.csv"))
  report_file <- NULL
  if (!is.null(ctx$specificity_report)) {
    report_file <- "specificity-report.json"
    writeLines(
      jsonlite::toJSON(
        ctx$specificity_report,
        auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA
      ),
      fs::path(artefact_dir, report_file)
    )
  }
  record <- crate_record(
    artefact_dir, artefact, gwas_in, gwas, dossier_in, dossier_tbl,
    selection, selected, panel, specificity, build, index,
    plan$maf_min, plan$ld_min, created, ctx$offsets,
    haplotypes_supplied = !is.null(plan$haplotypes),
    phasing = ctx$phasing,
    patent = patent,
    specificity_scope = ctx$specificity_scope,
    specificity_report = report_file
  )
  writeLines(
    jsonlite::toJSON(
      record,
      auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA
    ),
    fs::path(artefact_dir, "marker-crate.json")
  )
  extra <- c(
    "gwas-loci.csv", "dossier.csv", "selection.csv", "specificity.csv",
    "marker-crate.json", report_file
  )
  if (!is.null(patent)) extra <- c(extra, "patent-markers.csv")
  extra <- extra[fs::file_exists(fs::path(artefact_dir, extra))]
  marker_export_rocrate(artefact, dir = dir, extra = extra)
  invisible(as.character(dir))
}
