# =============================================================================
#  marker_handoff.R  --  GWASILIY marker-crate handoff acceptance layer
# =============================================================================
#  The producer hands over a directory of contract tables and one
#  `gwas-locus-dossier-v1` JSON per field locus, plus the phased population
#  tables.  This layer admits that handoff as one unit, checks every global
#  gate and every locus REF against the genome, groups shared chrom:pos aliases
#  so each site is designed once, and runs the plan grammar (`marker_plan()` +
#  `marker_targets()` + `marker_crate_policy()` + `marker_context()` +
#  `marker_tech()` -> `marker_crate()`) once over the unique active targets.
#  The result maps each designed marker back to every original locus name and
#  lists every original locus, including blocked and failed ones, with a cause.
#  It never reads the phased VCF: measured LD/frequencies come from the
#  handoff/population tables.
# =============================================================================

HANDOFF_ACCEPT_SCHEMA <- "tidymarkers/handoff-acceptance@2"
HANDOFF_BUILD <- "Wm82.a4.v1"
HANDOFF_TAXID <- "3847"
HANDOFF_CROP <- "soybean"
HANDOFF_LD_MIN <- 0.9
HANDOFF_MAF_MIN <- 0.2
HANDOFF_CONTEXT_BP <- 50000L
HANDOFF_ANALYSIS_VERSION <- "haplotype-context-signature@2"

#' Accept a GWASILIY marker-crate handoff through the plan grammar
#'
#' Reads the producer directory by contract name: `marker_crate/` tables
#' (`gwas-loci.tsv`, `dossier.tsv`, `candidates.tsv`, `blocked-loci.tsv`,
#' `lead-frequencies.tsv`, `candidate-frequencies.tsv`), the exact
#' `g-kasp-export@1` KASP table, the `gwas-locus-dossier-v1` JSONs under
#' `exports/tidymarkers/dossiers/`, and the population directory
#' (`context-snps.tsv`, `population-haplotypes.csv`,
#' `population-provenance.json`).  The phased VCF is never opened.
#'
#' Global gates refuse the whole handoff: build `Wm82.a4.v1`, taxid `3847`,
#' crop `soybean`, the dossier schema and join, KASP/GWAS agreement, context
#' coverage, measured frequency/LD agreement with the sidecar tables, and
#' alias consistency.  A locus whose REF disagrees with the genome becomes an
#' explicit failed row with a cause; a locus named in `blocked-loci.tsv` stays
#' blocked with the producer's reason.  Shared `chrom:pos` aliases are designed
#' once and the selected marker is copied back to every original locus id.
#'
#' The crate policy is `allow_linked_targets = TRUE`, `ld_min = 0.9` and
#' `maf_min = 0.2`: a lead/candidate must carry measured LD >= 0.9 and MAF >=
#' 0.2 to be selected, and otherwise the locus fails with the selection cause.
#' Design is incremental and resumable: each unique active position is solved
#' in deterministic order with the plan grammar and `marker_solve()` using
#' deferred specificity, one progress line and one RDS checkpoint per position.
#' The chemistry ladder is selected by [marker_tech()] from `tech` (never
#' hard-coded to KASP): the co-dominant default is the sensible four-chemistry
#' set `kasp`, `caps`, `arms`, `hrm` (from [marker_schemes_for()]), tried in
#' [marker_costs()] order, so another list, exclusion or cost lets the solver
#' choose an alternative chemistry.  For
#' every unique active target a real Wm82.a4.v1 homolog trap set is built with
#' [competitive_homologs()] around the locus and passed through [marker_traps()]
#' and [marker_trap_policy()]; the trap set is cached with the design checkpoint
#' and a zero-copy set is recorded honestly as `trap_scope = "empty"`.  One
#' pooled `marker_screen_system()` pass then screens all designed primers and
#' candidates with the genome's BLAST+ database (or the in-memory Biostrings
#' path for a `DNAStringSet`); no bowtie index is used.  Per-locus output records
#' the chosen scheme, trap copies/hits/classes/policy/effect and off-target
#' exact/body/seed sites, in-silico PCR products, tolerant products and
#' evaluation verdict/severity/warnings.  Each original locus row is appended
#' and flushed to `out_dir/acceptance.csv` with a progress line as soon as its
#' outcome is known; a second call with the same `out_dir` or cache signature
#' reuses the checkpoints and skips already written rows.
#'
#' @param handoff path to the producer handoff directory
#'   (`results/handoff/marker-crate/run`).
#' @param population path to the population tables directory
#'   (`data/processed/tidymarkers`).
#' @param genome a `marker_genome` (with `chrom_map` mapping the FASTA
#'   accessions to numeric chromosome names `1`..`20`, `build = "Wm82.a4.v1"`,
#'   and a cached `blast_db` for the real genome; a bowtie index is stripped
#'   and refused as the screen engine) or a `DNAStringSet`.
#' @param out_dir output directory for `acceptance.csv`, `shared-positions.csv`,
#'   `summary.json` and `checkpoint/`; reused for resume.
#' @param created optional run timestamp (kept in the checkpoint metadata).
#' @param flank design flank passed to [marker_solve()].
#' @param tech optional list of [marker_tech()] options: `schemes` (scheme ids
#'   to allow; `NULL` selects the default co-dominant set `kasp`, `caps`,
#'   `arms`, `hrm` for `task = "codominant"`, or the whole
#'   [marker_schemes_for()] ladder for another task), `task` (`"codominant"`
#'   default, `"dominant"` or `"any"`), `exclude` (scheme ids to drop),
#'   `costs` (a named cost vector such as [marker_costs()]; default order is
#'   KASP 1, duplex 2, hrm 3, arms 4, caps 5, ...) and `priors` (a
#'   [marker_priors()] table) and `max_seconds_per_locus` (wall-clock budget
#'   per locus passed to [marker_solve()], default 20 seconds; `Inf` disables).
#'   The solver selects the cheapest allowed chemistry that designs and passes
#'   the screen; the chosen scheme is recorded per locus and counted in
#'   `counts$schemes`.
#' @param traps optional list of homolog-trap options: `policy` (`"reject"`
#'   default, `"penalise"` or `"report"`), `method` (`"auto"` default,
#'   `"blast"`, `"minimap2"` or `"kmer"`), `min_identity` (default 0.9) and
#'   `flank` (default 250 bases around the locus for the query region).  For
#'   every unique active target [competitive_homologs()] builds a target-scoped
#'   `homolog_set` cached with the design checkpoint and passed through
#'   [marker_traps()] and [marker_trap_policy()]; a zero-copy set is recorded
#'   as `trap_scope = "empty"`.
#' @return a `marker_handoff_acceptance` list: `acceptance` (one row per
#'   original locus id), `shared_positions`, `counts`, `inputs` (paths, sizes,
#'   SHA-256 and row counts), `designs` (per-group design outcomes and traps),
#'   `screen` (pooled screen engine, counters, per-group outcomes and
#'   off-target site classes), `handoff`, `population`, `build`, `out_dir`,
#'   `checkpoint_dir`, `policy` and `runtime_seconds`.
#' @examplesIf has_oligoarrayaux()
#' \dontrun{
#' genome <- marker_genome("wm82_a4.fa",
#'   chrom_map = chrom_map,
#'   build = "Wm82.a4.v1", blast_db = "wm82_a4.fa"
#' )
#' accepted <- marker_handoff_accept(
#'   "output/handoff/marker-crate/run", "data/processed/tidymarkers", genome
#' )
#' accepted$acceptance
#' }
#' @family plan
#' @export
marker_handoff_accept <- function(handoff, population, genome,
                                  out_dir = tempfile("handoff-accept"),
                                  created = NULL, flank = 150L,
                                  tech = list(), traps = list()) {
  handoff <- as.character(fs::path_abs(handoff))
  population <- as.character(fs::path_abs(population))
  if (!inherits(genome, "marker_genome") && !inherits(genome, "DNAStringSet")) {
    abort_msg("`genome` must be a marker_genome or a DNAStringSet.")
  }
  if (inherits(genome, "marker_genome") && !is.null(genome$build)) {
    if (!identical(as.character(genome$build), HANDOFF_BUILD)) {
      abort_msg(gettextf(
        "The genome answers build %s, not the handoff build %s.",
        as.character(genome$build), HANDOFF_BUILD
      ))
    }
  }
  if (!is.numeric(flank) || length(flank) != 1L) {
    abort_msg("`flank` must be one non-negative whole number.")
  }
  if (is.na(flank) || flank < 0 || flank != floor(flank)) {
    abort_msg("`flank` must be one non-negative whole number.")
  }
  if (!is.list(tech)) {
    abort_msg("`tech` must be a list of marker_tech() options.")
  }
  unknown_tech <- setdiff(names(tech), c(
    "schemes", "task", "exclude", "costs", "priors", "max_seconds_per_locus"
  ))
  if (length(unknown_tech)) {
    abort_msg(gettextf(
      "Unknown `tech` option(s): %s.", paste(unknown_tech, collapse = ", ")
    ))
  }
  if (!is.list(traps)) {
    abort_msg("`traps` must be a list of trap options.")
  }
  unknown_traps <- setdiff(names(traps), c(
    "policy", "method", "min_identity", "flank"
  ))
  if (length(unknown_traps)) {
    abort_msg(gettextf(
      "Unknown `traps` option(s): %s.", paste(unknown_traps, collapse = ", ")
    ))
  }
  task <- match.arg(
    tech$task %||% "codominant",
    c("codominant", "dominant", "any")
  )
  tech_schemes <- tech$schemes %||% NULL
  if (is.null(tech_schemes)) {
    allowed <- marker_schemes_for(task)$scheme
    tech_schemes <- if (identical(task, "codominant")) {
      intersect(c("kasp", "caps", "arms", "hrm"), allowed)
    } else {
      allowed
    }
  }
  trap_policy <- match.arg(
    traps$policy %||% "reject",
    c("reject", "penalise", "report")
  )
  trap_method <- match.arg(
    traps$method %||% "auto",
    c("auto", "blast", "minimap2", "kmer")
  )
  budget <- tech$max_seconds_per_locus %||% 20
  if (length(budget) != 1L || !is.numeric(budget) || is.na(budget) || budget <= 0) {
    abort_msg("`tech$max_seconds_per_locus` must be one positive number or Inf.")
  }
  trap_min_identity <- as.numeric(traps$min_identity %||% 0.9)
  trap_flank <- as.numeric(traps$flank %||% 250L)
  if (length(trap_min_identity) != 1L || is.na(trap_min_identity) || trap_min_identity < 0 || trap_min_identity > 1) {
    abort_msg("`traps$min_identity` must be one number in [0, 1].")
  }
  if (length(trap_flank) != 1L || is.na(trap_flank) || trap_flank < 0 || trap_flank != floor(trap_flank)) {
    abort_msg("`traps$flank` must be one non-negative whole number.")
  }
  settings <- list(
    flank = as.integer(flank),
    schemes = tech_schemes, task = task,
    exclude = tech$exclude %||% NULL, costs = tech$costs %||% NULL,
    priors = tech$priors %||% NULL,
    max_seconds_per_locus = as.numeric(budget),
    trap_policy = trap_policy, trap_method = trap_method,
    trap_min_identity = trap_min_identity,
    trap_flank = as.integer(trap_flank)
  )

  genome <- handoff_screen_genome(genome)
  t0 <- proc.time()[["elapsed"]]
  raw <- handoff_read_inputs(handoff, population)
  settings$context_window_bp <- as.integer(
    raw$provenance$population$context_window_bp %||% HANDOFF_CONTEXT_BP
  )
  if (is.na(settings$context_window_bp) || settings$context_window_bp <= 0L) {
    abort_msg("Population provenance `context_window_bp` must be one positive whole number.")
  }
  tables <- handoff_admit_tables(raw, handoff)
  groups <- handoff_groups(tables$gwas, tables$candidates, tables$blocked)
  refs <- handoff_check_refs(genome, groups)
  active <- handoff_active_groups(groups, refs, tables$blocked)
  if (!identical(tables$build, HANDOFF_BUILD)) {
    abort_msg(gettextf(
      "The handoff names build %s, expected %s.",
      paste(tables$build, collapse = ", "), HANDOFF_BUILD
    ))
  }

  out_dir <- as.character(out_dir)
  fs::dir_create(out_dir)
  check <- handoff_checkpoint_open(out_dir, raw, settings, created)
  designs <- handoff_design_all(
    active, genome, tables, check, settings
  )
  screen <- handoff_screen_all(designs, genome, check)
  acceptance <- handoff_acceptance_table(tables, groups, refs, designs, screen)
  handoff_write_acceptance(acceptance, check)
  shared <- handoff_shared_table(groups, acceptance)
  handoff_write_table(shared, file.path(out_dir, "shared-positions.csv"))
  ctx_out <- handoff_context_outputs(designs, groups)
  handoff_write_table(ctx_out$context_variants, file.path(out_dir, "context-variants.csv"))
  handoff_write_table(ctx_out$haplotype_groups, file.path(out_dir, "haplotype-groups.csv"))
  handoff_write_table(
    ctx_out$haplotype_group_samples,
    file.path(out_dir, "haplotype-group-samples.csv")
  )
  counts <- handoff_counts(
    tables, groups, active, acceptance, designs, screen
  )
  inputs <- handoff_inputs(raw)
  runtime <- round(as.numeric(proc.time()[["elapsed"]] - t0), 2)
  structure(
    list(
      schema = HANDOFF_ACCEPT_SCHEMA,
      handoff = handoff,
      population = population,
      build = HANDOFF_BUILD,
      acceptance = acceptance,
      shared_positions = shared,
      counts = counts,
      inputs = inputs,
      designs = handoff_designs_table(designs),
      context_variants = ctx_out$context_variants,
      haplotype_groups = ctx_out$haplotype_groups,
      haplotype_group_samples = ctx_out$haplotype_group_samples,
      screen = screen,
      out_dir = out_dir,
      checkpoint_dir = check$dir,
      cache_dir = check$cache_dir,
      policy = list(
        ld_min = HANDOFF_LD_MIN, maf_min = HANDOFF_MAF_MIN,
        allow_linked_targets = TRUE, task = settings$task,
        schemes = settings$schemes, exclude = settings$exclude,
        costs = settings$costs, priors = settings$priors,
        max_seconds_per_locus = settings$max_seconds_per_locus,
        trap_policy = settings$trap_policy, trap_method = settings$trap_method,
        trap_min_identity = settings$trap_min_identity,
        trap_flank = settings$trap_flank
      ),
      runtime_seconds = runtime
    ),
    class = c("marker_handoff_acceptance", "list")
  )
}

# ---- shared positions, REF check and active set -----------------------------

handoff_groups <- function(gwas, cand, blocked) {
  key <- paste(gwas$chrom, gwas$pos, sep = ":")
  order_keys <- unique(key)
  groups <- lapply(order_keys, function(k) {
    at <- which(key == k)
    loci <- gwas$locus[at]
    if (length(unique(gwas$ref[at])) != 1L || length(unique(gwas$alt[at])) != 1L) {
      abort_msg(gettextf(
        "Shared position %s names conflicting REF/ALT alleles across its loci.", k
      ))
    }
    handoff_alias_candidates(cand, loci, k)
    if (any(loci %in% blocked$locus) && length(loci) > 1L) {
      abort_msg(gettextf(
        "Blocked locus shares position %s with another locus; the block is ambiguous.", k
      ))
    }
    list(
      key = k,
      chrom = gwas$chrom[[at[[1L]]]],
      pos = gwas$pos[[at[[1L]]]],
      ref = gwas$ref[[at[[1L]]]],
      alt = gwas$alt[[at[[1L]]]],
      representative = loci[[1L]],
      loci = loci
    )
  })
  tibble::tibble(
    key = vapply(groups, `[[`, character(1), "key"),
    chrom = vapply(groups, `[[`, character(1), "chrom"),
    pos = vapply(groups, `[[`, integer(1), "pos"),
    ref = vapply(groups, `[[`, character(1), "ref"),
    alt = vapply(groups, `[[`, character(1), "alt"),
    representative = vapply(groups, `[[`, character(1), "representative"),
    loci = lapply(groups, `[[`, "loci")
  )
}

handoff_alias_candidates <- function(cand, loci, key) {
  if (length(loci) < 2L) {
    return(invisible(TRUE))
  }
  sig <- function(locus) {
    at <- which(cand$locus == locus)
    rows <- cand[at, c("chrom", "pos", "ref", "alt", "maf", "ld_r2"), drop = FALSE]
    if (!nrow(rows)) {
      return(character())
    }
    sort(paste(rows$chrom, rows$pos, rows$ref, rows$alt, rows$maf, rows$ld_r2, sep = "|"))
  }
  first <- sig(loci[[1L]])
  same <- vapply(loci[-1L], function(l) identical(sig(l), first), logical(1))
  if (!all(same)) {
    abort_msg(gettextf(
      "Shared position %s has loci whose candidate tables disagree.", key
    ))
  }
  invisible(TRUE)
}

handoff_check_refs <- function(genome, groups) {
  observed <- vapply(seq_len(nrow(groups)), function(i) {
    tryCatch(
      toupper(as.character(genome_seq(
        genome, groups$chrom[[i]], groups$pos[[i]], groups$pos[[i]]
      ))),
      error = function(e) NA_character_
    )
  }, character(1))
  ok <- !is.na(observed) & observed == toupper(groups$ref)
  cause <- ifelse(
    ok, NA_character_,
    ifelse(
      is.na(observed),
      paste0(
        "ref_mismatch: chromosome ", groups$chrom, " or position ",
        groups$pos, " could not be read from the genome"
      ),
      paste0("ref_mismatch: genome base ", observed, " != REF ", groups$ref)
    )
  )
  list(observed = observed, ok = ok, cause = cause)
}

handoff_active_groups <- function(groups, refs, blocked) {
  blocked_loci <- blocked$locus
  keep <- refs$ok & !(groups$representative %in% blocked_loci)
  groups[keep, , drop = FALSE]
}

# ---- plan-native design, pooled screen and incremental acceptance -----------

# The acceptance layer screens with BLAST+ (or the in-memory Biostrings path
# for a DNAStringSet), never with a per-marker bowtie index.
handoff_screen_genome <- function(genome) {
  if (!inherits(genome, "marker_genome")) {
    return(genome)
  }
  if (is.null(genome$blast_db) || !nzchar(as.character(genome$blast_db))) {
    abort_msg(paste0(
      "The handoff acceptance layer screens with one pooled BLAST+ pass; ",
      "give `genome` a `blast_db=` database (a bowtie index is not used)."
    ))
  }
  if (!blast_db_present(as.character(genome$blast_db))) {
    abort_msg(gettextf(
      "The BLAST database {.path {genome$blast_db}} is not built; run marker_blast_index(genome)."
    ))
  }
  # strip any attached bowtie/FM slot so no per-marker bowtie scan can run
  genome$bowtie_index <- NULL
  genome$fm_index <- NULL
  genome
}

handoff_cache_root <- function() {
  file.path(marker_cache_dir(), "soy-handoff")
}

handoff_atomic_save_rds <- function(x, path) {
  fs::dir_create(dirname(path))
  declared_path(path)
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  declared_path(tmp)
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) {
    if (fs::file_exists(tmp)) fs::file_delete(tmp)
    abort_msg(gettextf("Could not atomically write {.path {path}}."))
  }
  invisible(path)
}

handoff_atomic_write_lines <- function(lines, path) {
  fs::dir_create(dirname(path))
  declared_path(path)
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  declared_path(tmp)
  writeLines(lines, tmp)
  if (!file.rename(tmp, path)) {
    if (fs::file_exists(tmp)) fs::file_delete(tmp)
    abort_msg(gettextf("Could not atomically write {.path {path}}."))
  }
  invisible(path)
}

handoff_checkpoint_open <- function(out_dir, raw, settings, created) {
  inputs_sig <- vapply(raw$inputs, function(x) as.character(x$sha256), character(1))
  signature <- hash_object(list(
    handoff = raw$paths, population = raw$provenance_path,
    inputs_sha256 = inputs_sig, flank = settings$flank, created = created,
    schema = HANDOFF_ACCEPT_SCHEMA,
    analysis = HANDOFF_ANALYSIS_VERSION,
    settings = settings[c(
      "schemes", "task", "exclude", "costs", "priors",
      "max_seconds_per_locus", "context_window_bp", "trap_policy",
      "trap_method", "trap_min_identity", "trap_flank"
    )],
    build = HANDOFF_BUILD
  ))
  cache_dir <- as.character(fs::path_abs(file.path(
    handoff_cache_root(), signature
  )))
  meta_file <- file.path(cache_dir, "meta.rds")
  cache_acceptance <- file.path(cache_dir, "acceptance.csv")
  out_acceptance <- file.path(out_dir, "acceptance.csv")
  resume_loci <- character()
  resume <- FALSE
  if (fs::file_exists(meta_file)) {
    old <- tryCatch(readRDS(meta_file), error = function(e) NULL)
    if (is.list(old) && identical(old$signature, signature)) {
      resume <- TRUE
      if (fs::file_exists(cache_acceptance)) {
        old_rows <- tryCatch(
          utils::read.csv(
            cache_acceptance,
            colClasses = "character", check.names = FALSE
          ),
          error = function(e) NULL
        )
        if (!is.null(old_rows) && "locus" %in% names(old_rows)) {
          resume_loci <- as.character(old_rows$locus)
        }
      }
    }
  }
  if (!resume) {
    if (fs::dir_exists(cache_dir)) fs::dir_delete(cache_dir)
    fs::dir_create(file.path(cache_dir, "checkpoint"))
    handoff_atomic_save_rds(
      list(
        signature = signature, created = created, flank = settings$flank,
        settings = settings
      ),
      meta_file
    )
    if (fs::file_exists(out_acceptance)) fs::file_delete(out_acceptance)
  } else {
    fs::dir_create(cache_dir)
    fs::dir_create(file.path(cache_dir, "checkpoint"))
    if (fs::file_exists(cache_acceptance)) {
      handoff_atomic_write_lines(readLines(cache_acceptance, warn = FALSE), out_acceptance)
    }
  }
  list(
    dir = file.path(out_dir, "checkpoint"),
    cache_dir = cache_dir,
    design_dir = file.path(cache_dir, "checkpoint"),
    screen_file = file.path(cache_dir, "screen.rds"),
    acceptance_cache = cache_acceptance,
    acceptance_out = out_acceptance,
    resume = resume, resume_loci = resume_loci, signature = signature
  )
}

handoff_design_file <- function(check, rep) {
  file.path(
    check$design_dir,
    paste0("locus-", gsub("[^A-Za-z0-9]+", "_", rep), "_", substr(hash_object(rep), 1L, 8L), ".rds")
  )
}

handoff_design_all <- function(active, genome, tables, check, settings) {
  cache <- new.env(parent = emptyenv())
  designs <- list()
  n <- nrow(active)
  reused <- 0L
  for (i in seq_len(n)) {
    rep <- active$representative[[i]]
    key <- active$key[[i]]
    path <- handoff_design_file(check, rep)
    cached <- if (fs::file_exists(path)) {
      tryCatch(readRDS(path), error = function(e) NULL)
    } else {
      NULL
    }
    if (is.list(cached) && identical(cached$rep, rep) && identical(cached$key, key)) {
      designs[[rep]] <- cached
      reused <- reused + 1L
      message(sprintf(
        "[design %d/%d] %s status=%s cached=true",
        i, n, rep, if (isTRUE(cached$ok)) "designed" else "failed"
      ))
      next
    }
    traps_obj <- handoff_traps_for(
      check, rep, key, active$chrom[[i]], active$pos[[i]],
      genome, settings, i, n
    )
    if (!isTRUE(traps_obj$ok)) {
      res <- list(
        rep = rep, key = key, ok = FALSE, attempts = 0L,
        cause = traps_obj$cause, scheme = NA_character_, marker = NULL,
        marker_source = NA_character_, selection = NULL,
        trap_meta = handoff_trap_summary(traps_obj, settings$trap_policy), trap_hits = NULL,
        trap_hits_n = 0L, trap_scope = NA_character_, trap_note = NA_character_
      )
    } else {
      message(sprintf("[design %d/%d] %s ...", i, n, rep))
      flush.console()
      res <- handoff_design_locus(
        rep, key, genome, tables, settings$flank, cache, i, n,
        settings, traps_obj
      )
    }
    handoff_atomic_save_rds(res, path)
    designs[[rep]] <- res
    message(sprintf(
      "[design %d/%d] %s status=%s attempts=%d cause=%s",
      i, n, rep, if (isTRUE(res$ok)) "designed" else "failed",
      as.integer(res$attempts %||% 0L), handoff_cause_text(res$cause)
    ))
  }
  attr(designs, "reused") <- reused
  designs
}

handoff_locus_subset <- function(tables, rep) {
  list(
    gwas = tables$gwas_raw[tables$gwas_raw$locus == rep, , drop = FALSE],
    candidates = tables$candidates_raw[tables$candidates_raw$locus == rep, , drop = FALSE],
    dossier = tables$dossier_raw[tables$dossier_raw$locus == rep, , drop = FALSE]
  )
}

handoff_tech_layer <- function(settings) {
  marker_tech(
    schemes = settings$schemes, costs = settings$costs,
    exclude = settings$exclude, priors = settings$priors, task = settings$task
  )
}

handoff_trap_sets <- function(traps_obj, rep) {
  stats::setNames(list(traps_obj$traps), rep)
}

handoff_plan_for <- function(genome, sub, tables, settings, rep, traps_obj) {
  lead <- handoff_row_tibble(sub$gwas)
  ctx <- handoff_context_compress_for(
    tables, rep, lead, settings$context_window_bp
  )
  plan <- marker_plan(genome) +
    marker_screen_policy(defer = TRUE) +
    marker_crate_policy(
      allow_linked_targets = TRUE,
      ld_min = HANDOFF_LD_MIN,
      maf_min = HANDOFF_MAF_MIN,
      dossier = sub$dossier
    ) +
    marker_targets(sub$gwas) +
    marker_targets(sub$candidates) +
    marker_context(
      variants = ctx$variants,
      haplotypes = ctx$long
    ) +
    handoff_tech_layer(settings) +
    marker_traps(traps = handoff_trap_sets(traps_obj, rep), max_mismatch = 1L) +
    marker_trap_policy(settings$trap_policy)
  attr(plan, "handoff_context") <- ctx
  plan
}

handoff_attempt_plan <- function(genome, rep, row, tables, settings, traps_obj) {
  ctx <- handoff_context_compress_for(
    tables, rep, row, settings$context_window_bp
  )
  plan <- marker_plan(genome) +
    marker_screen_policy(defer = TRUE) +
    marker_targets(data = tibble::tibble(
      label = rep, chrom = row$chrom, pos = row$pos,
      ref = row$ref, alt = row$alt
    )) +
    marker_context(
      variants = ctx$variants,
      haplotypes = ctx$long
    ) +
    handoff_tech_layer(settings) +
    marker_traps(traps = handoff_trap_sets(traps_obj, rep), max_mismatch = 1L) +
    marker_trap_policy(settings$trap_policy)
  attr(plan, "handoff_context") <- ctx
  plan
}

handoff_trap_file <- function(check, rep) {
  file.path(
    check$design_dir,
    paste0(
      "traps-", gsub("[^A-Za-z0-9]+", "_", rep), "_",
      substr(hash_object(rep), 1L, 8L), ".rds"
    )
  )
}

handoff_trap_method <- function(genome, method) {
  if (!identical(method, "auto")) {
    return(method)
  }
  if (inherits(genome, "marker_genome") && !is.null(genome$blast_db) && nzchar(as.character(genome$blast_db))) {
    return("blast")
  }
  if (inherits(genome, "marker_genome") && !is.null(genome$path) && nzchar(Sys.which("minimap2"))) {
    return("minimap2")
  }
  "kmer"
}

handoff_traps_for <- function(check, rep, key, chrom, pos, genome, settings,
                              i, n) {
  path <- handoff_trap_file(check, rep)
  if (fs::file_exists(path)) {
    cached <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.list(cached) && identical(cached$rep, rep) && identical(cached$key, key) && isTRUE(cached$ok)) {
      cached$reused <- TRUE
      message(sprintf(
        "[traps %d/%d] %s copies=%d method=%s cached=true",
        i, n, rep, as.integer(cached$n), as.character(cached$method)
      ))
      return(cached)
    }
  }
  method <- handoff_trap_method(genome, settings$trap_method)
  len <- tryCatch(genome_length(genome, chrom), error = function(e) NA_real_)
  if (is.na(len)) {
    return(list(
      rep = rep, key = key, ok = FALSE, n = 0L, method = method,
      min_identity = settings$trap_min_identity, reused = FALSE,
      target = NULL, traps = NULL,
      cause = paste0(
        "homolog_trap_failed: chromosome ", chrom,
        " is not in the genome"
      )
    ))
  }
  pos <- check_coord(pos, "pos")
  flank_pad <- settings$trap_flank
  start <- max(1L, pos - flank_pad)
  end <- min(as.integer(len), pos + flank_pad)
  target <- tibble::tibble(chrom = chrom, start = start, end = end)
  message(sprintf(
    "[traps %d/%d] %s region=%s:%d-%d method=%s min_identity=%s ...",
    i, n, rep, chrom, start, end, method,
    format(settings$trap_min_identity, trim = TRUE)
  ))
  flush.console()
  traps <- tryCatch(
    competitive_homologs(
      target, genome,
      min_identity = settings$trap_min_identity,
      method = method
    ),
    error = function(e) e
  )
  if (inherits(traps, "error")) {
    return(list(
      rep = rep, key = key, ok = FALSE, n = 0L, method = method,
      min_identity = settings$trap_min_identity, reused = FALSE,
      target = target, traps = NULL,
      cause = paste0("homolog_trap_failed: ", conditionMessage(traps))
    ))
  }
  out <- list(
    rep = rep, key = key, ok = TRUE, n = as.integer(nrow(traps)),
    method = attr(traps, "method") %||% method,
    min_identity = settings$trap_min_identity, reused = FALSE,
    target = target, traps = traps
  )
  handoff_atomic_save_rds(out, path)
  message(sprintf(
    "[traps %d/%d] %s copies=%d method=%s",
    i, n, rep, out$n, as.character(out$method)
  ))
  out
}

handoff_trap_summary <- function(traps_obj, policy = NA_character_) {
  list(
    ok = isTRUE(traps_obj$ok), n = as.integer(traps_obj$n %||% 0L),
    method = as.character(traps_obj$method %||% NA_character_),
    min_identity = as.numeric(traps_obj$min_identity %||% NA_real_),
    reused = isTRUE(traps_obj$reused),
    target = if (is.null(traps_obj$target)) {
      NA_character_
    } else {
      paste0(
        traps_obj$target$chrom[[1L]], ":", traps_obj$target$start[[1L]], "-",
        traps_obj$target$end[[1L]]
      )
    },
    cause = as.character(traps_obj$cause %||% NA_character_),
    policy = as.character(policy)
  )
}

handoff_design_locus <- function(rep, key, genome, tables, flank,
                                 cache, i, n, settings, traps_obj) {
  sub <- handoff_locus_subset(tables, rep)
  trap_meta <- handoff_trap_summary(traps_obj, settings$trap_policy)
  plan <- handoff_plan_for(genome, sub, tables, settings, rep, traps_obj)
  base_ctx <- handoff_context_summary(attr(plan, "handoff_context"))
  sel <- tryCatch(
    marker_crate_candidates(plan),
    error = function(e) list(error = conditionMessage(e))
  )
  if (!is.null(sel$error)) {
    return(list(
      rep = rep, key = key, ok = FALSE, attempts = 0L,
      cause = sel$error, scheme = NA_character_, marker = NULL,
      marker_source = NA_character_, selection = NULL,
      trap_meta = trap_meta, trap_hits = NULL, trap_hits_n = 0L,
      trap_scope = NA_character_, trap_note = NA_character_,
      context = base_ctx
    ))
  }
  ranked <- sel$table[!is.na(sel$table$rank), , drop = FALSE]
  ranked <- ranked[order(ranked$rank), , drop = FALSE]
  allow_linked <- isTRUE(plan$allow_linked_targets)
  if (!allow_linked) ranked <- ranked[1L, , drop = FALSE]
  attempts <- 0L
  last_cause <- "the design returned no marker"
  last_marker <- NULL
  last_trap_hits_n <- 0L
  last_trap_scope <- NA_character_
  for (k in seq_len(nrow(ranked))) {
    row <- ranked[k, , drop = FALSE]
    attempts <- attempts + 1L
    message(sprintf(
      "[design %d/%d] %s attempt %d/%d %s:%d %s>%s (%s)",
      i, n, rep, k, nrow(ranked), row$chrom, row$pos, row$ref, row$alt,
      if (isTRUE(as.logical(row$is_lead))) "lead" else "linked"
    ))
    attempt_plan <- handoff_attempt_plan(
      genome, rep, row, tables, settings, traps_obj
    )
    ctx_used <- attr(attempt_plan, "handoff_context")
    run <- tryCatch(
      marker_solve(
        attempt_plan,
        cache = cache, progress = FALSE, flank = settings$flank,
        max_seconds_per_locus = settings$max_seconds_per_locus
      ),
      error = function(e) list(error = conditionMessage(e))
    )
    if (!is.null(run$error)) {
      last_cause <- run$error
      next
    }
    ok <- isTRUE(run$report$ok[[1L]]) && !is.null(run$report$marker[[1L]])
    if (ok) {
      m <- run$report$marker[[1L]]
      m <- handoff_attach_context(
        m, ctx_used$raw_haps, ctx_used$map, ctx_used$snp,
        ctx_used$variants, ctx_used$window
      )
      ctx_out <- handoff_context_summary(list(
        window = ctx_used$window, variants = ctx_used$variants,
        groups = m$haplotype_context_groups,
        display = m$haplotype_context_display,
        frequency_sum = m$haplotype_context_frequency_sum,
        measured = m$haplotype_context_measured,
        sample_map = ctx_used$map,
        comp = ctx_used$comp
      ))
      return(list(
        rep = rep, key = key, ok = TRUE, attempts = attempts,
        cause = NA_character_,
        scheme = as.character(run$report$scheme[[1L]] %||% marker_scheme_of(m)),
        marker = m,
        marker_source = if (isTRUE(as.logical(row$is_lead))) "lead" else "linked",
        selection = row,
        trap_meta = trap_meta,
        trap_hits = m$trap_hits %||% NULL,
        trap_hits_n = if (is.data.frame(m$trap_hits)) nrow(m$trap_hits) else 0L,
        trap_scope = m$trap_scope %||% NA_character_,
        trap_note = m$trap_note %||% NA_character_,
        context = ctx_out
      ))
    }
    if (!is.null(run$report$marker[[1L]])) {
      last_marker <- run$report$marker[[1L]]
    }
    if ("trap_hits_n" %in% names(run$report)) {
      last_trap_hits_n <- max(
        last_trap_hits_n,
        as.integer(run$report$trap_hits_n[[1L]] %||% 0L)
      )
    }
    if ("trap_scope" %in% names(run$report)) {
      last_trap_scope <- as.character(run$report$trap_scope[[1L]] %||% NA_character_)
    }
    a <- run$attempts
    ctext <- unique(a$cause[!is.na(a$cause) & nzchar(a$cause)])
    if (length(ctext)) last_cause <- paste(ctext, collapse = "; ")
  }
  list(
    rep = rep, key = key, ok = FALSE, attempts = attempts,
    cause = last_cause, scheme = NA_character_, marker = NULL,
    marker_source = NA_character_, selection = ranked[1L, , drop = FALSE],
    context = base_ctx,
    trap_meta = trap_meta,
    trap_hits = if (is.null(last_marker)) NULL else last_marker$trap_hits %||% NULL,
    trap_hits_n = if (!is.null(last_marker) && is.data.frame(last_marker$trap_hits)) {
      max(last_trap_hits_n, nrow(last_marker$trap_hits))
    } else {
      last_trap_hits_n
    },
    trap_scope = if (!is.null(last_marker)) last_marker$trap_scope %||% last_trap_scope else last_trap_scope,
    trap_note = if (is.null(last_marker)) last_cause else last_marker$trap_note %||% last_cause
  )
}

handoff_eval_status <- function(ev) {
  if (is.data.frame(ev) && nrow(ev) && "status" %in% names(ev)) {
    return(as.character(ev$status))
  }
  if (is.data.frame(ev) && nrow(ev) && "pass" %in% names(ev)) {
    p <- ev$pass
    return(ifelse(is.na(p), "unknown", ifelse(p %in% TRUE, "pass", "fail")))
  }
  rep("unknown", if (is.data.frame(ev)) nrow(ev) else 0L)
}

handoff_eval_severity <- function(ev) {
  if (!is.data.frame(ev) || !nrow(ev)) {
    return(character())
  }
  if ("severity" %in% names(ev)) {
    sev <- as.character(ev$severity)
    miss <- is.na(sev) | !nzchar(sev)
    if (any(!miss)) {
      base <- if ("criterion" %in% names(ev)) {
        vapply(as.character(ev$criterion), criterion_severity, character(1))
      } else {
        rep("blocking", nrow(ev))
      }
      sev[miss] <- base[miss]
      return(sev)
    }
  }
  if ("criterion" %in% names(ev)) {
    return(vapply(as.character(ev$criterion), criterion_severity, character(1)))
  }
  rep("blocking", nrow(ev))
}

handoff_eval_metrics <- function(m) {
  verdict <- tryCatch(evaluation_verdict(m), error = function(e) "unknown")
  ev <- m$evaluation
  st <- handoff_eval_status(ev)
  sev <- handoff_eval_severity(ev)
  warnings <- if (length(st)) {
    as.integer(sum(!is.na(sev) & !is.na(st) & sev == "warning" & st %in% c("fail", "unknown")))
  } else {
    0L
  }
  blocking_fails <- if (length(st)) {
    as.integer(sum(!is.na(sev) & !is.na(st) & sev == "blocking" & st == "fail"))
  } else {
    0L
  }
  severity <- switch(verdict,
    usable = "none",
    warn = "warning",
    doomed = "blocking",
    unknown = "unknown",
    NA_character_
  )
  list(
    assay_verdict = as.character(verdict),
    evaluation_severity = as.character(severity),
    evaluation_warnings = warnings,
    evaluation_blocking_fails = blocking_fails
  )
}

handoff_offtarget_metrics <- function(m) {
  oc <- m$off_target_classes
  count_class <- function(cl) {
    if (is.null(oc) || !length(oc)) {
      return(0L)
    }
    as.integer(sum(vapply(oc, function(x) {
      if (is.list(x) && !is.null(x[[cl]])) as.integer(x[[cl]]) else 0L
    }, integer(1), USE.NAMES = FALSE)))
  }
  products <- m$products
  prod_rows <- if (is.list(products)) {
    vapply(products, function(d) {
      if (is.null(d) || !is.data.frame(d)) 0L else nrow(d)
    }, integer(1))
  } else {
    integer()
  }
  pc <- if (is.list(products)) {
    unlist(lapply(products, function(d) {
      if (is.data.frame(d) && "product_class" %in% names(d)) {
        as.character(d$product_class)
      } else {
        character()
      }
    }), use.names = FALSE)
  } else {
    character()
  }
  list(
    off_target_exact_sites = count_class("exact"),
    off_target_body_sites = count_class("body"),
    off_target_seed_sites = count_class("seed"),
    in_silico_products = as.integer(sum(prod_rows)),
    tolerant_in_silico_products = as.integer(sum(!is.na(pc) & pc == "tolerant")),
    exact_in_silico_products = as.integer(sum(!is.na(pc) & pc == "exact"))
  )
}

handoff_trap_hit_metrics <- function(des, m) {
  th <- if (!is.null(m)) m$trap_hits else des$trap_hits
  n_note <- as.integer(des$trap_hits_n %||% 0L)
  n_hits <- if (is.data.frame(th)) max(n_note, nrow(th)) else n_note
  note <- as.character((if (!is.null(m)) m$trap_note else des$trap_note) %||% NA_character_)
  cause <- as.character(des$cause %||% NA_character_)
  n_exact <- 0L
  n_mismatch <- 0L
  n_gapped <- 0L
  if (is.data.frame(th) && nrow(th)) {
    cls <- as.character(th$class)
    n_exact <- as.integer(sum(!is.na(cls) & cls == "exact"))
    n_mismatch <- as.integer(sum(!is.na(cls) & cls == "mismatch"))
    n_gapped <- as.integer(sum(!is.na(cls) & cls == "gapped"))
  } else {
    text <- paste(c(note, cause), collapse = "; ")
    if (nzchar(text) && !is.na(text)) {
      n_exact <- lengths(regmatches(text, gregexpr("\\(0 mismatches?\\)", text)))
      n_mismatch <- lengths(regmatches(text, gregexpr("\\(1 mismatch(?:es)?\\)", text)))
      n_gapped <- lengths(regmatches(text, gregexpr("\\(gapped\\)", text)))
      n_hits <- max(n_hits, n_exact + n_mismatch + n_gapped)
    }
  }
  policy <- if (!is.null(m) && !is.null(m$trap_policy)) {
    as.character(m$trap_policy)
  } else {
    as.character(des$trap_meta$policy %||% NA_character_)
  }
  scope <- if (!is.null(m)) m$trap_scope %||% des$trap_scope else des$trap_scope
  if (is.null(scope) || is.na(scope)) scope <- NA_character_
  trap_cause <- is.character(cause) && length(cause) && !is.na(cause) &&
    grepl("homolog trap", cause, fixed = TRUE)
  effect <- if (trap_cause) {
    "rejected"
  } else if (n_hits > 0L) {
    if (identical(policy, "reject")) {
      "rejected"
    } else if (identical(policy, "penalise")) {
      "warned"
    } else if (identical(policy, "report")) {
      "reported"
    } else {
      "hit"
    }
  } else if (identical(scope, "empty")) {
    "empty"
  } else if (identical(scope, "target") || identical(scope, "plan")) {
    "clear"
  } else if (!is.na(des$trap_meta$cause %||% NA_character_)) {
    "failed"
  } else {
    "unchecked"
  }
  list(
    traps_total = as.integer(des$trap_meta$n %||% 0L),
    trap_method = as.character(des$trap_meta$method %||% NA_character_),
    trap_min_identity = as.numeric(des$trap_meta$min_identity %||% NA_real_),
    trap_scope = as.character(scope),
    trap_policy = policy,
    trap_hits = as.integer(n_hits),
    trap_hits_exact = as.integer(n_exact),
    trap_hits_mismatch = as.integer(n_mismatch),
    trap_hits_gapped = as.integer(n_gapped),
    trap_effect = effect,
    trap_note = note
  )
}

handoff_screen_all <- function(designs, genome, check) {
  if (check$resume && fs::file_exists(check$screen_file)) {
    cached <- tryCatch(readRDS(check$screen_file), error = function(e) NULL)
    if (is.list(cached) && isTRUE(cached$ok)) {
      cached$reused <- TRUE
      message(sprintf(
        "[screen] cached engine=%s markers=%d",
        as.character(cached$engine %||% "none"),
        length(cached$groups)
      ))
      return(cached)
    }
  }
  good <- designs[vapply(designs, function(x) isTRUE(x$ok), logical(1))]
  engine <- screen_engine(genome)$engine
  if (!length(good)) {
    out <- list(
      ok = TRUE, engine = engine,
      counters = list(
        genome_screens = 0L, blast_calls = 0L, unique_primers = 0L,
        duplicates = 0L, dropped = 0L, dropped_primers = 0L
      ),
      groups = list(), specificity = tibble::tibble(
        locus = character(), primer = character(), seed = character(),
        hits = integer(), engine = character(), build = character()
      ), offs = tibble::tibble(
        locus = character(), primer = character(), exact = integer(),
        body = integer(), seed = integer()
      ), reused = FALSE
    )
    handoff_atomic_save_rds(out, check$screen_file)
    message("[screen] no designed markers; skipped pooled screen")
    return(out)
  }
  markers <- lapply(good, `[[`, "marker")
  names(markers) <- names(good)
  message(sprintf(
    "[screen] pooled screen of %d marker(s) with engine=%s ...",
    length(markers), engine
  ))
  flush.console()
  screened <- marker_screen_system(markers, genome, BPPARAM = NULL)
  groups <- list()
  spec_rows <- list()
  off_rows <- list()
  for (rep in names(markers)) {
    m <- screened$markers[[rep]]
    if (is.null(m)) {
      rej <- screened$rejected[[rep]]
      cause <- if (is.null(rej)) {
        "screened out: the pooled whole-primer screen dropped the marker"
      } else {
        paste0(
          "screened out: ", rej$gate, " ", rej$status,
          if (!is.null(rej$answer) && !is.na(rej$answer)) paste0(" (", rej$answer, ")") else ""
        )
      }
      groups[[rep]] <- list(ok = FALSE, verdict = "doomed", cause = cause)
      next
    }
    ev <- handoff_eval_metrics(m)
    verdict <- ev$assay_verdict
    usable <- identical(crate_usable(m), "usable")
    rk <- tryCatch(marker_risk(m), error = function(e) NULL)
    ro <- tryCatch(marker_readout(m), error = function(e) NULL)
    off <- handoff_offtarget_metrics(m)
    oc <- m$off_target_classes
    if (is.list(oc) && length(oc)) {
      for (primer in names(oc)) {
        cl <- oc[[primer]]
        off_rows[[length(off_rows) + 1L]] <- tibble::tibble(
          locus = rep, primer = primer,
          exact = as.integer(cl$exact %||% 0L),
          body = as.integer(cl$body %||% 0L),
          seed = as.integer(cl$seed %||% 0L)
        )
      }
    }
    groups[[rep]] <- c(
      list(
        ok = usable, verdict = verdict,
        cause = if (usable) NA_character_ else paste0("assay verdict: ", verdict),
        risk = if (is.null(rk)) NA_character_ else as.character(rk$risk[[1L]]),
        disc_risk = if (is.null(rk)) NA_character_ else as.character(rk$disc_risk[[1L]]),
        readout_simulated = if (is.null(ro)) NA else isTRUE(ro$simulated)
      ),
      ev[setdiff(names(ev), "assay_verdict")],
      off
    )
    sp <- m$specificity
    if (is.data.frame(sp) && nrow(sp)) {
      sp <- tibble::as_tibble(sp)
      hit_cols <- intersect(c("primer", "seed", "hits", "engine"), names(sp))
      if (length(hit_cols)) {
        out <- sp[, hit_cols, drop = FALSE]
        out$locus <- rep
        out$target <- rep
        out$build <- HANDOFF_BUILD
        spec_rows[[length(spec_rows) + 1L]] <- out
      }
    }
  }
  spec <- if (length(spec_rows)) {
    dplyr::bind_rows(spec_rows)
  } else {
    tibble::tibble(
      locus = character(), target = character(), primer = character(),
      seed = character(), hits = integer(), engine = character(), build = character()
    )
  }
  offs <- if (length(off_rows)) {
    dplyr::bind_rows(off_rows)
  } else {
    tibble::tibble(
      locus = character(), primer = character(), exact = integer(),
      body = integer(), seed = integer()
    )
  }
  out <- list(
    ok = TRUE, engine = screened$engine %||% engine,
    counters = screened$counters,
    groups = groups,
    specificity = spec,
    offs = offs,
    reused = FALSE
  )
  handoff_atomic_save_rds(out, check$screen_file)
  message(sprintf(
    "[screen] done engine=%s markers=%d accepted=%d rejected=%d screens=%d blast_calls=%d unique_primers=%d",
    engine, length(markers),
    sum(vapply(groups, function(x) isTRUE(x$ok), logical(1))),
    sum(!vapply(groups, function(x) isTRUE(x$ok), logical(1))),
    as.integer(screened$counters$genome_screens %||% 0L),
    as.integer(screened$counters$blast_calls %||% 0L),
    as.integer(screened$counters$unique_primers %||% 0L)
  ))
  out
}
