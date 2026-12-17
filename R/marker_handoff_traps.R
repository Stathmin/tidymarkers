# =============================================================================
#  marker_handoff_traps.R  --  pooled homolog-trap search for the handoff
# =============================================================================
#  One BLAST+/minimap2 query covers every unique active target window; the raw
#  parsed hits and target-scoped homolog sets are cached together under the
#  checkpoint directory so a resume never repeats the query.

HANDOFF_TRAP_POOL_VERSION <- "pooled-homologs@1"

handoff_trap_file <- function(check, rep) {
  file.path(
    check$design_dir,
    paste0(
      "traps-", gsub("[^A-Za-z0-9]+", "_", rep), "_",
      substr(hash_object(rep), 1L, 8L), ".rds"
    )
  )
}

handoff_trap_pool_file <- function(check) {
  file.path(check$design_dir, "traps-pooled.rds")
}

handoff_trap_method <- function(genome, method) {
  if (!identical(method, "auto")) {
    return(method)
  }
  blast_db <- if (inherits(genome, "marker_genome")) genome$blast_db else NULL
  if (!is.null(blast_db) && nzchar(as.character(blast_db))) {
    return("blast")
  }
  path <- if (inherits(genome, "marker_genome")) genome$path else NULL
  if (!is.null(path) && nzchar(Sys.which("minimap2"))) {
    return("minimap2")
  }
  "kmer"
}

handoff_traps_pooled <- function(check, active, genome, settings) {
  method <- handoff_trap_method(genome, settings$trap_method)
  reps <- as.character(active$representative)
  n <- length(reps)
  query_rows <- list()
  windows <- list()
  failed <- list()
  for (i in seq_len(n)) {
    rep <- reps[[i]]
    key <- as.character(active$key[[i]])
    chrom <- as.character(active$chrom[[i]])
    pos <- tryCatch(check_coord(active$pos[[i]], "pos"), error = function(e) NA_integer_)
    len <- if (is.na(pos)) {
      NA_real_
    } else {
      tryCatch(genome_length(genome, chrom), error = function(e) NA_real_)
    }
    if (is.na(pos) || is.na(len)) {
      failed[[rep]] <- list(
        rep = rep, key = key, ok = FALSE, n = 0L, method = method,
        min_identity = settings$trap_min_identity, reused = FALSE,
        target = NULL, traps = NULL,
        cause = sprintf(
          "homolog_trap_failed: chromosome %s or position %s is not in the genome",
          chrom, active$pos[[i]]
        )
      )
      next
    }
    start <- max(1L, pos - as.integer(settings$trap_flank))
    end <- min(as.integer(len), pos + as.integer(settings$trap_flank))
    target <- tibble::tibble(chrom = chrom, start = start, end = end)
    windows[[rep]] <- target
    query_rows[[length(query_rows) + 1L]] <- tibble::tibble(
      target_id = rep, chrom = chrom, start = start, end = end
    )
  }
  targets_df <- if (length(query_rows)) dplyr::bind_rows(query_rows) else NULL
  signature <- hash_object(list(
    version = HANDOFF_TRAP_POOL_VERSION,
    targets = lapply(seq_len(nrow(targets_df %||% data.frame())), function(i) {
      list(
        target_id = targets_df$target_id[[i]], chrom = targets_df$chrom[[i]],
        start = targets_df$start[[i]], end = targets_df$end[[i]]
      )
    }),
    method = method, min_identity = settings$trap_min_identity,
    flank = as.integer(settings$trap_flank), max_homologs = 50L,
    build = HANDOFF_BUILD
  ))
  path <- handoff_trap_pool_file(check)
  pool <- NULL
  reused <- FALSE
  if (fs::file_exists(path)) {
    cached <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.list(cached) && identical(cached$signature, signature) && isTRUE(cached$ok)) {
      pool <- cached
      reused <- TRUE
      message(sprintf(
        "[traps] pooled query of %d target window(s) method=%s cached=true",
        length(pool$sets), as.character(pool$method)
      ))
    }
  }
  if (is.null(pool)) {
    if (is.null(targets_df)) {
      pool <- list(
        ok = TRUE, signature = signature, sets = list(),
        raw_hits = homolog_empty_fit(), method = method,
        requested_method = settings$trap_method,
        min_identity = settings$trap_min_identity,
        max_homologs = 50L, targets = NULL, n_queries = 0L,
        counters = list(
          queries = 0L, blast_calls = 0L,
          minimap2_calls = 0L, kmer_calls = 0L
        ),
        reused = FALSE
      )
    } else {
      message(sprintf(
        "[traps] pooled query of %d target window(s) method=%s min_identity=%s ...",
        nrow(targets_df), method,
        format(settings$trap_min_identity, trim = TRUE)
      ))
      utils::flush.console()
      res <- tryCatch(
        competitive_homologs_pool(
          targets_df, genome,
          max_homologs = 50L,
          min_identity = settings$trap_min_identity, method = method
        ),
        error = function(e) e
      )
      if (inherits(res, "error")) {
        pool <- list(
          ok = FALSE, signature = signature, sets = list(),
          raw_hits = homolog_empty_fit(), method = method,
          requested_method = settings$trap_method,
          min_identity = settings$trap_min_identity,
          max_homologs = 50L, targets = targets_df, n_queries = nrow(targets_df),
          counters = list(queries = nrow(targets_df)),
          cause = conditionMessage(res), reused = FALSE
        )
      } else {
        pool <- c(
          res,
          list(
            ok = TRUE, signature = signature,
            requested_method = settings$trap_method, reused = FALSE
          )
        )
      }
      handoff_atomic_save_rds(pool, path)
    }
    message(sprintf(
      "[traps] pooled done targets=%d hits=%d method=%s",
      as.integer(pool$n_queries %||% 0L), nrow(pool$raw_hits %||% homolog_empty_fit()),
      as.character(pool$method)
    ))
  }
  loci <- stats::setNames(vector("list", n), reps)
  for (i in seq_len(n)) {
    rep <- reps[[i]]
    key <- as.character(active$key[[i]])
    if (!is.null(failed[[rep]])) {
      loci[[rep]] <- failed[[rep]]
      next
    }
    if (!isTRUE(pool$ok)) {
      obj <- list(
        rep = rep, key = key, ok = FALSE, n = 0L, method = pool$method,
        min_identity = settings$trap_min_identity, reused = reused,
        target = windows[[rep]], traps = NULL,
        cause = paste0("homolog_trap_failed: ", pool$cause %||% "pooled search failed")
      )
    } else {
      traps <- pool$sets[[rep]]
      if (is.null(traps)) {
        traps <- empty_homologs()
        attr(traps, "method") <- pool$method
        attr(traps, "target") <- windows[[rep]]
        class(traps) <- c("homolog_set", class(traps))
      }
      obj <- list(
        rep = rep, key = key, ok = TRUE, n = as.integer(nrow(traps)),
        method = as.character(pool$method %||% method),
        min_identity = settings$trap_min_identity, reused = reused,
        target = windows[[rep]], traps = traps
      )
    }
    one_path <- handoff_trap_file(check, rep)
    if (!fs::file_exists(one_path)) {
      handoff_atomic_save_rds(obj, one_path)
    }
    loci[[rep]] <- obj
    message(sprintf(
      "[traps %d/%d] %s copies=%d method=%s%s",
      i, n, rep, obj$n, as.character(obj$method),
      if (isTRUE(obj$reused)) " cached=true" else ""
    ))
  }
  list(
    loci = loci, pooled = pool, reused = reused, path = path,
    signature = signature
  )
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
