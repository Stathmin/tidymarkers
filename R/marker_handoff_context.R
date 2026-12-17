# =============================================================================
#  marker_handoff_context.R  --  per-locus context variants and signatures
# =============================================================================
#  Split out of marker_handoff.R so each file stays within the package limit.
#  Builds the real per-locus context variant table and compresses haplotypes by
#  context signature with summed frequencies and sample membership.

handoff_row_tibble <- function(row) {
  r <- tibble::as_tibble(row)
  tibble::tibble(
    chrom = as.character(r$chrom[[1L]]),
    pos = as.integer(r$pos[[1L]]),
    ref = toupper(as.character(r$ref[[1L]])),
    alt = toupper(as.character(r$alt[[1L]]))
  )
}

handoff_context_variants <- function(tables, rep, row, window_bp) {
  row <- handoff_row_tibble(row)
  chrom <- row$chrom[[1L]]
  pos <- row$pos[[1L]]
  ctx <- tables$context[as.character(tables$context$chrom) == chrom, , drop = FALSE]
  v <- tibble::as_tibble(ctx)
  v$chrom <- as.character(v$chrom)
  v$pos <- as.integer(v$pos)
  v$ref <- toupper(as.character(v$ref))
  v$alt <- toupper(as.character(v$alt))
  v$pop_freq <- as.numeric(v$pop_freq)
  v$maf <- NA_real_
  v$ld_r2 <- NA_real_
  v$is_target <- v$pos == pos & v$ref == row$ref & v$alt == row$alt
  v$is_candidate <- FALSE
  lead <- tables$lead_frequencies[tables$lead_frequencies$locus == rep, , drop = FALSE]
  if (nrow(lead)) {
    li <- match(
      paste(chrom, pos, row$ref, row$alt, sep = "\r"),
      paste(v$chrom, v$pos, v$ref, v$alt, sep = "\r")
    )
    if (!is.na(li)) {
      v$maf[[li]] <- as.numeric(lead$maf[[1L]])
      v$ld_r2[[li]] <- 1
    }
  }
  cf <- tables$candidate_frequencies[
    tables$candidate_frequencies$locus == rep, ,
    drop = FALSE
  ]
  if (nrow(cf)) {
    ck <- paste(
      as.character(cf$chrom), as.integer(cf$pos),
      toupper(as.character(cf$ref)), toupper(as.character(cf$alt)),
      sep = "\r"
    )
    vk <- paste(v$chrom, v$pos, v$ref, v$alt, sep = "\r")
    mi <- match(ck, vk)
    for (j in which(!is.na(mi))) {
      at <- mi[[j]]
      v$maf[[at]] <- as.numeric(cf$maf[[j]])
      v$ld_r2[[at]] <- as.numeric(cf$ld_r2[[j]])
      v$is_candidate[[at]] <- TRUE
    }
  }
  v$linked <- v$is_candidate & !v$is_target
  v$variant_class <- if ("variant_class" %in% names(v)) {
    as.character(v$variant_class)
  } else {
    haplotype_variant_class(v$ref, v$alt)
  }
  if (!"ref_len" %in% names(v)) v$ref_len <- nchar(v$ref)
  if (!"alt_len" %in% names(v)) v$alt_len <- nchar(v$alt)
  if (!"length_delta" %in% names(v)) v$length_delta <- v$alt_len - v$ref_len
  v$consequence <- ifelse(
    v$is_target, "target",
    ifelse(v$linked, "linked_candidate", ifelse(v$is_candidate, "candidate", "context"))
  )
  v$in_window <- v$pos >= pos - window_bp & v$pos <= pos + window_bp
  v$distance_bp <- v$pos - pos
  v[order(v$pos, v$ref, v$alt), , drop = FALSE]
}

handoff_context_compress_for <- function(tables, rep, row, window_bp) {
  snp <- handoff_row_tibble(row)
  chrom <- snp$chrom[[1L]]
  raw_haps <- tables$haplotypes[
    as.character(tables$haplotypes$chrom) == chrom, ,
    drop = FALSE
  ]
  map <- tables$sample_haplotypes[
    as.character(tables$sample_haplotypes$chrom) == chrom, ,
    drop = FALSE
  ]
  win <- c(max(1L, snp$pos[[1L]] - window_bp), snp$pos[[1L]] + window_bp)
  comp <- haplotype_context_compress(
    raw_haps, snp,
    window = win, sample_map = map, hits = NULL,
    max_groups = 8L
  )
  long <- haplotype_context_long(comp, raw_haps, snp)
  list(
    comp = comp, long = long, raw_haps = raw_haps, map = map,
    snp = snp, window = comp$window,
    variants = handoff_context_variants(tables, rep, snp, window_bp)
  )
}

handoff_context_summary <- function(ctx) {
  if (is.null(ctx)) {
    return(list())
  }
  comp <- ctx$comp %||% NULL
  groups <- ctx$groups %||% if (!is.null(comp)) comp$groups else NULL
  display <- ctx$display %||% if (!is.null(comp)) comp$display else groups
  signature_map <- if (is.data.frame(groups) && nrow(groups)) {
    haplotype_signature_map(groups)
  } else {
    haplotype_signature_map(NULL)
  }
  list(
    window = ctx$window,
    variants = ctx$variants,
    groups = groups,
    display = display,
    signature_map = ctx$signature_map %||% signature_map,
    frequency_sum = if (!is.null(ctx$comp)) comp$frequency_sum else ctx$frequency_sum,
    measured = if (!is.null(ctx$comp)) comp$measured else ctx$measured,
    sample_map = ctx$sample_map %||% NULL,
    n_input_haplotypes = if (!is.null(ctx$comp)) length(comp$input_haplotypes) else NA_integer_,
    n_input_sample_haplotypes = if (!is.null(ctx$comp)) comp$input_sample_haplotypes else NA_integer_
  )
}

handoff_evaluation_table <- function(m) {
  if (is.data.frame(m$evaluation) && nrow(m$evaluation)) {
    return(m$evaluation)
  }
  tryCatch(marker_design_checks(m), error = function(e) NULL)
}

handoff_discrimination_fields <- function(m) {
  ev <- handoff_evaluation_table(m)
  empty <- list(
    discrimination_criterion = NA_character_,
    discrimination_observed = NA_real_,
    discrimination_limit = NA_character_,
    discrimination_status = NA_character_,
    discrimination_detail = NA_character_
  )
  if (!is.data.frame(ev) || !nrow(ev)) {
    return(empty)
  }
  crit <- as.character(ev$criterion)
  idx <- which(crit == "family_hrm_resolvable")
  if (!length(idx)) {
    idx <- grep("discriminat", crit, ignore.case = TRUE)
  }
  if (!length(idx)) {
    return(empty)
  }
  row <- ev[idx[[1L]], , drop = FALSE]
  list(
    discrimination_criterion = as.character(row$criterion[[1L]]),
    discrimination_observed = suppressWarnings(as.numeric(row$observed[[1L]])),
    discrimination_limit = as.character(row$limit[[1L]] %||% NA_character_),
    discrimination_status = as.character(row$status[[1L]] %||% row$pass[[1L]] %||% NA_character_),
    discrimination_detail = as.character(row$detail[[1L]] %||% NA_character_)
  )
}

handoff_hrm_gate <- function(m, disc = handoff_discrimination_fields(m)) {
  scheme <- tryCatch(marker_scheme_of(m), error = function(e) NULL)
  if (is.null(scheme)) scheme <- as.character(m$scheme %||% NA_character_)
  if (!identical(scheme, "hrm")) {
    return(list(ok = TRUE, cause = NA_character_))
  }
  pass <- identical(disc$discrimination_criterion, "family_hrm_resolvable") &&
    identical(disc$discrimination_status, "pass")
  if (pass) {
    return(list(ok = TRUE, cause = NA_character_))
  }
  detail <- disc$discrimination_detail %||% disc$discrimination_status %||% "no HRM resolvability row"
  list(
    ok = FALSE,
    cause = paste0(
      "hrm_discrimination_not_established: ", detail,
      " (HRM melt readout simulated = FALSE; requires family_hrm_resolvable pass)"
    )
  )
}

handoff_screen_decision <- function(m, settings) {
  ev_verdict <- tryCatch(crate_usable(m), error = function(e) "unknown")
  disc <- handoff_discrimination_fields(m)
  hrm <- handoff_hrm_gate(m, disc)
  meta <- marker_primer_context(m)
  trap_hit_n <- if (is.data.frame(m$trap_hits)) nrow(m$trap_hits) else 0L
  trap_warn <- identical(settings$trap_policy, "penalise") &&
    trap_hit_n > 0L && identical(m$verdict, "warn")
  accepted <- identical(ev_verdict, "usable")
  cause <- if (!accepted) paste0("assay verdict: ", ev_verdict) else NA_character_
  if (identical(m$verdict, "fail")) {
    accepted <- FALSE
    cause <- as.character(m$trap_note %||% m$layer_note %||% "assay verdict: fail")
  }
  if (!isTRUE(hrm$ok)) {
    accepted <- FALSE
    cause <- hrm$cause
  }
  list(
    ok = accepted, verdict = ev_verdict, cause = cause,
    trap_warn = trap_warn, hrm = hrm, meta = meta, disc = disc
  )
}

handoff_mismatch_empty <- function() {
  list(
    as_mismatch_pair = NA_character_,
    as_mismatch_observed = NA_character_,
    as_mismatch_class = NA_character_,
    as_mismatch_status = NA_character_,
    as_mismatch_detail = NA_character_,
    as_mismatch_physical_pair = NA_character_,
    as_mismatch_primer_3p = NA_character_,
    as_mismatch_template_3p = NA_character_,
    as_mismatch_strand = NA_character_,
    as_mismatch_orientation = NA_character_,
    as_mismatch_kwok_class = NA_character_,
    as_mismatch_model_score = NA_real_,
    as_mismatch_model_ratio = NA_real_,
    as_mismatch_model_class = NA_character_,
    as_mismatch_model_risk = NA_character_,
    as_mismatch_model_match_eff = NA_real_,
    as_mismatch_model_mismatch_eff = NA_real_,
    as_mismatch_model_source = NA_character_,
    as_mismatch_model_version = NA_character_,
    as_mismatch_model_context = NA_character_,
    as_mismatch_model_reason = NA_character_,
    as_mismatch_primer_context_len = NA_integer_,
    as_mismatch_primer_context_tm = NA_real_,
    as_mismatch_primer_context_gc = NA_real_,
    as_mismatch_primer_context_3p = NA_character_,
    as_mismatch_empirical_context = NA_character_,
    as_mismatch_design_context = NA_character_,
    as_mismatch_ayyadevara_context = NA_character_,
    as_mismatch_empirical_sources = NA_character_
  )
}

handoff_mismatch_from_obs <- function(obs) {
  list(
    as_mismatch_pair = obs$pair,
    as_mismatch_observed = obs$observed_text,
    as_mismatch_class = obs$severity,
    as_mismatch_status = if (is.na(obs$severity)) "unknown" else NA_character_,
    as_mismatch_detail = obs$detail,
    as_mismatch_physical_pair = obs$physical_pair,
    as_mismatch_primer_3p = obs$primer_3p,
    as_mismatch_template_3p = obs$template_3p,
    as_mismatch_strand = obs$strand,
    as_mismatch_orientation = obs$orientation,
    as_mismatch_kwok_class = obs$kwok_class,
    as_mismatch_model_score = obs$model_score,
    as_mismatch_model_ratio = obs$model_ratio,
    as_mismatch_model_class = obs$model_class,
    as_mismatch_model_risk = obs$model_risk,
    as_mismatch_model_match_eff = obs$model_match_eff,
    as_mismatch_model_mismatch_eff = obs$model_mismatch_eff,
    as_mismatch_model_source = obs$model_source,
    as_mismatch_model_version = obs$model_version,
    as_mismatch_model_context = obs$model_context,
    as_mismatch_model_reason = obs$model_reason,
    as_mismatch_primer_context_len = obs$primer_context_len,
    as_mismatch_primer_context_tm = obs$primer_context_tm,
    as_mismatch_primer_context_gc = obs$primer_context_gc,
    as_mismatch_primer_context_3p = obs$primer_context_3p,
    as_mismatch_empirical_context = obs$empirical_context,
    as_mismatch_design_context = obs$design_context,
    as_mismatch_ayyadevara_context = obs$ayyadevara_context,
    as_mismatch_empirical_sources = obs$empirical_sources
  )
}

handoff_mismatch_fields <- function(m) {
  empty <- handoff_mismatch_empty()
  if (is.null(m)) {
    return(empty)
  }
  ev <- handoff_evaluation_table(m)
  snp <- m$snp
  strand <- tryCatch(
    m$strand %||% (if (!is.null(m$assay)) m$assay$strand[[1L]] else NULL) %||% "+",
    error = function(e) "+"
  )
  obs <- NULL
  if (!is.null(snp) && nrow(snp)) {
    obs <- tryCatch(
      marker_mismatch_observation(snp$ref[[1L]], unlist(snp$alt)[[1L]], strand = strand),
      error = function(e) NULL
    )
  }
  if (is.data.frame(ev) && nrow(ev) && "criterion" %in% names(ev)) {
    idx <- which(as.character(ev$criterion) == "AS 3' mismatch base pair")
    if (length(idx)) {
      row <- ev[idx[[1L]], , drop = FALSE]
      out <- empty
      out$as_mismatch_pair <- if ("observed_text" %in% names(row)) {
        sub(" .*$", "", as.character(row$observed_text[[1L]] %||% NA_character_))
      } else {
        NA_character_
      }
      out$as_mismatch_observed <- if ("observed_text" %in% names(row)) {
        as.character(row$observed_text[[1L]] %||% NA_character_)
      } else {
        NA_character_
      }
      out$as_mismatch_status <- as.character(row$status[[1L]] %||% NA_character_)
      out$as_mismatch_detail <- as.character(row$detail[[1L]] %||% NA_character_)
      if ("kwok_class" %in% names(row)) {
        out$as_mismatch_class <- as.character(row$kwok_class[[1L]] %||% NA_character_)
        out$as_mismatch_kwok_class <- out$as_mismatch_class
      } else if (!is.null(obs)) {
        out$as_mismatch_class <- obs$severity
        out$as_mismatch_kwok_class <- obs$severity
      }
      col_map <- list(
        as_mismatch_physical_pair = "physical_pair",
        as_mismatch_primer_3p = "primer_3p",
        as_mismatch_template_3p = "template_3p",
        as_mismatch_strand = "strand",
        as_mismatch_orientation = "orientation",
        as_mismatch_model_score = "model_score",
        as_mismatch_model_ratio = "model_ratio",
        as_mismatch_model_class = "model_class",
        as_mismatch_model_risk = "model_risk",
        as_mismatch_model_match_eff = "model_match_eff",
        as_mismatch_model_mismatch_eff = "model_mismatch_eff",
        as_mismatch_model_source = "model_source",
        as_mismatch_model_version = "model_version",
        as_mismatch_model_context = "model_context",
        as_mismatch_model_reason = "model_reason",
        as_mismatch_primer_context_len = "primer_context_len",
        as_mismatch_primer_context_tm = "primer_context_tm",
        as_mismatch_primer_context_gc = "primer_context_gc",
        as_mismatch_primer_context_3p = "primer_context_3p",
        as_mismatch_empirical_context = "empirical_context",
        as_mismatch_design_context = "design_context",
        as_mismatch_ayyadevara_context = "ayyadevara_context",
        as_mismatch_empirical_sources = "empirical_sources"
      )
      got_new <- FALSE
      for (nm in names(col_map)) {
        src <- col_map[[nm]]
        if (src %in% names(row)) {
          out[[nm]] <- row[[src]][[1L]]
          got_new <- TRUE
        }
      }
      if (!got_new && !is.null(obs)) {
        fb <- handoff_mismatch_from_obs(obs)
        for (nm in setdiff(names(fb), c(
          "as_mismatch_pair", "as_mismatch_observed", "as_mismatch_status",
          "as_mismatch_detail"
        ))) {
          out[[nm]] <- fb[[nm]]
        }
      }
      if (is.na(out$as_mismatch_physical_pair) && !is.null(obs)) {
        fb <- handoff_mismatch_from_obs(obs)
        for (nm in names(col_map)) {
          if (is.na(out[[nm]]) && !is.null(fb[[nm]])) out[[nm]] <- fb[[nm]]
        }
      }
      if (!is.na(out$as_mismatch_pair) && nzchar(out$as_mismatch_pair)) {
        out$as_mismatch_subject <- out$as_mismatch_pair
      }
      return(out)
    }
  }
  if (!is.null(obs)) {
    return(handoff_mismatch_from_obs(obs))
  }
  empty
}
