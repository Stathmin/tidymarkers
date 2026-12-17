# =============================================================================
#  marker_handoff_output.R  --  acceptance table, outputs and summary counts
# =============================================================================
#  Split out of marker_handoff.R so each file stays within the package limit.
#  Every original locus id is written once; shared aliases keep the same marker.

handoff_context_fields <- function(ctx) {
  if (is.null(ctx)) {
    return(list())
  }
  v <- ctx$variants
  groups <- ctx$groups
  display <- ctx$display
  win <- ctx$window
  vw <- if (is.data.frame(v) && nrow(v)) v[v$in_window %in% TRUE, , drop = FALSE] else NULL
  sites <- if (!is.null(vw) && nrow(vw)) {
    paste(
      paste0(vw$pos, ":", vw$ref, ">", vw$alt, "[", vw$consequence, "]"),
      collapse = ";"
    )
  } else {
    ""
  }
  consequences <- if (!is.null(vw) && nrow(vw)) {
    paste(unique(as.character(vw$consequence)), collapse = ";")
  } else {
    ""
  }
  groups_n <- if (is.data.frame(groups)) nrow(groups) else NA_integer_
  display_n <- if (is.data.frame(display)) nrow(display) else NA_integer_
  disp <- if (is.data.frame(display) && nrow(display)) display else groups
  sigs <- if (is.data.frame(disp) && nrow(disp)) {
    paste(as.character(disp$signature), collapse = " | ")
  } else {
    ""
  }
  has_groups <- is.data.frame(groups) && nrow(groups) > 0L
  sample_count <- if (has_groups && "member_samples" %in% names(groups)) {
    length(unique(unlist(groups$member_samples, use.names = FALSE)))
  } else {
    NA_integer_
  }
  list(
    context_window_start = if (length(win) >= 1L) as.integer(win[[1L]]) else NA_integer_,
    context_window_end = if (length(win) >= 2L) as.integer(win[[2L]]) else NA_integer_,
    context_variants_chrom = if (is.data.frame(v)) nrow(v) else NA_integer_,
    context_variants_window = if (!is.null(vw)) nrow(vw) else NA_integer_,
    context_snps_window = sites,
    variant_consequences = consequences,
    context_signature_count = groups_n,
    context_signatures = sigs,
    haplotype_groups_total = groups_n,
    haplotype_groups_displayed = display_n,
    haplotype_frequency_sum = if (!is.null(ctx$frequency_sum)) {
      as.numeric(ctx$frequency_sum)
    } else {
      NA_real_
    },
    haplotype_measured = if (!is.null(ctx$measured)) isTRUE(ctx$measured) else NA,
    haplotype_input_haplotypes = as.integer(ctx$n_input_haplotypes %||% NA_integer_),
    haplotype_input_sample_haplotypes = as.integer(ctx$n_input_sample_haplotypes %||% NA_integer_),
    haplotype_samples = as.integer(sample_count)
  )
}

handoff_context_outputs <- function(designs, groups) {
  cv <- list()
  gr <- list()
  sm <- list()
  for (rep in names(designs)) {
    d <- designs[[rep]]
    ctx <- d$context
    if (is.null(ctx)) next
    at <- match(rep, groups$representative)
    loci <- if (!is.na(at)) groups$loci[[at]] else rep
    v <- ctx$variants
    if (is.data.frame(v) && nrow(v)) {
      for (locus in loci) {
        cv[[length(cv) + 1L]] <- dplyr::bind_cols(
          tibble::tibble(locus = locus, representative_locus = rep), v
        )
      }
    }
    g <- ctx$groups
    if (is.data.frame(g) && nrow(g)) {
      disp_ids <- if (is.data.frame(ctx$display)) as.character(ctx$display$group_id) else character()
      g <- haplotype_context_labels(g)
      sig_variants_text <- vapply(seq_len(nrow(g)), function(i) {
        vv <- g$signature_variants[[i]]
        if (!is.data.frame(vv) || !nrow(vv)) {
          return("")
        }
        paste(paste0(vv$pos, ":", vv$ref, ">", vv$alt, "[", vv$class, "]"), collapse = ";")
      }, character(1))
      g_out <- tibble::tibble(
        representative_locus = rep,
        chrom = as.character(g$chrom %||% rep(NA_character_, nrow(g))),
        group_id = as.character(g$group_id),
        signature_id = as.character(g$signature_id),
        signature = as.character(g$signature),
        signature_variants = sig_variants_text,
        representative_haplotype = as.character(g$representative),
        target_allele = as.character(g$target_allele),
        primer = as.character(g$primer),
        frequency = as.numeric(g$freq),
        n_haplotypes = as.integer(g$n_haplotypes),
        n_sample_haplotypes = as.integer(g$n_sample_haplotypes),
        n_samples = as.integer(g$n_samples),
        member_haplotypes = vapply(g$member_haplotypes, paste, character(1), collapse = ";"),
        member_samples = vapply(g$member_samples, paste, character(1), collapse = ";"),
        context_snps = as.character(g$context_snps),
        n_context_variants = as.integer(g$n_context_variants),
        primer_role = as.character(g$primer_role %||% rep(NA_character_, nrow(g))),
        flanking_primers = as.character(g$flanking_primers %||% rep(NA_character_, nrow(g))),
        readout_class = as.character(g$readout_class %||% rep(NA_character_, nrow(g))),
        readout_simulated = as.logical(g$readout_simulated %||% rep(NA, nrow(g))),
        remainder = as.logical(g$remainder),
        displayed = as.character(g$group_id) %in% disp_ids,
        window_start = if (length(ctx$window) >= 1L) as.integer(ctx$window[[1L]]) else NA_integer_,
        window_end = if (length(ctx$window) >= 2L) as.integer(ctx$window[[2L]]) else NA_integer_
      )
      for (locus in loci) {
        gr[[length(gr) + 1L]] <- dplyr::bind_cols(
          tibble::tibble(locus = locus), g_out
        )
      }
      map <- ctx$sample_map
      if (is.data.frame(map) && nrow(map)) {
        for (i in seq_len(nrow(g))) {
          members <- g$member_haplotypes[[i]]
          m <- map[map$haplotype %in% members, , drop = FALSE]
          if (!nrow(m)) next
          m$representative_locus <- rep
          m$group_id <- g$group_id[[i]]
          m$signature_id <- g$signature_id[[i]]
          m$signature <- g$signature[[i]]
          for (locus in loci) {
            sm[[length(sm) + 1L]] <- dplyr::bind_cols(
              tibble::tibble(locus = locus), m
            )
          }
        }
      }
    }
  }
  empty_cv <- tibble::tibble(
    locus = character(), representative_locus = character(),
    chrom = character(), pos = integer(), ref = character(), alt = character(),
    pop_freq = numeric(), maf = numeric(), ld_r2 = numeric(),
    is_target = logical(), is_candidate = logical(), linked = logical(),
    variant_class = character(), consequence = character(),
    in_window = logical(), distance_bp = integer()
  )
  empty_g <- tibble::tibble(
    locus = character(), representative_locus = character(), chrom = character(),
    group_id = character(), signature_id = character(), signature = character(),
    signature_variants = character(),
    representative_haplotype = character(), target_allele = character(),
    primer = character(), frequency = numeric(), n_haplotypes = integer(),
    n_sample_haplotypes = integer(), n_samples = integer(),
    member_haplotypes = character(), member_samples = character(),
    context_snps = character(), n_context_variants = integer(),
    primer_role = character(), flanking_primers = character(),
    readout_class = character(), readout_simulated = logical(),
    remainder = logical(), displayed = logical(), window_start = integer(),
    window_end = integer()
  )
  empty_sm <- tibble::tibble(
    locus = character(), representative_locus = character(), group_id = character(),
    signature_id = character(), signature = character(),
    sample = character(), haplotype_index = integer(),
    chrom = character(), haplotype = character()
  )
  list(
    context_variants = if (length(cv)) dplyr::bind_rows(cv) else empty_cv,
    haplotype_groups = if (length(gr)) dplyr::bind_rows(gr) else empty_g,
    haplotype_group_samples = if (length(sm)) dplyr::bind_rows(sm) else empty_sm
  )
}

handoff_cause_text <- function(cause) {
  if (is.null(cause) || is.na(cause) || !nzchar(as.character(cause))) {
    return("NA")
  }
  gsub("[
]+", " ", as.character(cause), perl = TRUE)
}

handoff_acceptance_table <- function(tables, groups, refs, designs, screen) {
  gwas <- tables$gwas
  trait <- stats::setNames(tables$dossiers$trait, tables$dossiers$locus)
  blocked_reason <- stats::setNames(tables$blocked$reason, tables$blocked$locus)
  rows <- lapply(seq_len(nrow(groups)), function(g) {
    group <- groups[g, , drop = FALSE]
    loci <- group$loci[[1L]]
    rep <- group$representative
    status <- "accepted"
    cause <- NA_character_
    des <- designs[[rep]]
    scr <- if (!is.null(screen$groups)) screen$groups[[rep]] else NULL
    fields <- list(
      marker_chrom = NA_character_, marker_pos = NA_integer_,
      marker_ref = NA_character_, marker_alt = NA_character_,
      marker_source = NA_character_, marker_scheme = NA_character_,
      ld_r2 = NA_real_, maf = NA_real_, maf_source = NA_character_,
      ld_source = NA_character_, assay_verdict = NA_character_,
      risk = NA_character_, disc_risk = NA_character_,
      readout_simulated = NA,
      traps_total = NA_integer_, trap_method = NA_character_,
      trap_min_identity = NA_real_, trap_scope = NA_character_,
      trap_policy = NA_character_, trap_hits = NA_integer_,
      trap_hits_exact = NA_integer_, trap_hits_mismatch = NA_integer_,
      trap_hits_gapped = NA_integer_, trap_effect = NA_character_,
      trap_note = NA_character_,
      off_target_exact_sites = NA_integer_, off_target_body_sites = NA_integer_,
      off_target_seed_sites = NA_integer_, in_silico_products = NA_integer_,
      tolerant_in_silico_products = NA_integer_,
      exact_in_silico_products = NA_integer_,
      evaluation_severity = NA_character_, evaluation_warnings = NA_integer_,
      evaluation_blocking_fails = NA_integer_,
      context_window_start = NA_integer_, context_window_end = NA_integer_,
      context_variants_chrom = NA_integer_, context_variants_window = NA_integer_,
      context_snps_window = NA_character_, variant_consequences = NA_character_,
      context_signature_count = NA_integer_, context_signatures = NA_character_,
      haplotype_groups_total = NA_integer_, haplotype_groups_displayed = NA_integer_,
      haplotype_frequency_sum = NA_real_, haplotype_measured = NA,
      haplotype_input_haplotypes = NA_integer_,
      haplotype_input_sample_haplotypes = NA_integer_,
      haplotype_samples = NA_integer_,
      trap_warn = NA,
      primer_role = NA_character_, flanking_primers = NA_character_,
      readout_class = NA_character_, readout_model = NA_character_,
      readout_note = NA_character_,
      discrimination_criterion = NA_character_,
      discrimination_observed = NA_real_, discrimination_limit = NA_character_,
      discrimination_status = NA_character_, discrimination_detail = NA_character_,
      feature_annotation_status = NA_character_, feature_genes = NA_character_,
      feature_nearest_gene = NA_character_,
      feature_nearest_gene_distance_bp = NA_integer_,
      feature_source = NA_character_, feature_build = NA_character_,
      feature_annotation_reason = NA_character_,
      association_status = NA_character_, association_trait = NA_character_,
      association_trait_label = NA_character_, effect = NA_real_,
      se = NA_real_, z = NA_real_, association_maf = NA_real_,
      p = NA_real_, q = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
      tier = NA_character_, direction_consistent = NA,
      association_index_snp = NA_character_, association_source = NA_character_,
      association_source_version = NA_character_,
      dossier_path = NA_character_, dossier_sha256 = NA_character_,
      dossier_schema = NA_character_, dossier_source = NA_character_,
      feature_class = NA_character_, protein_effect = NA_character_,
      protein_effect_status = NA_character_,
      protein_effect_consequence = NA_character_,
      protein_effect_ref_aa = NA_character_, protein_effect_alt_aa = NA_character_,
      protein_effect_ref_codon = NA_character_,
      protein_effect_alt_codon = NA_character_,
      protein_effect_codon_index = NA_integer_,
      protein_effect_gene = NA_character_, splice_region = NA,
      variant_class = NA_character_, annotation_feature_genes = NA_character_,
      overlapping_genes = NA_character_, nearest_gene = NA_character_,
      nearest_gene_distance_bp = NA_integer_, annotation_gene = NA_character_,
      annotation_gene_label = NA_character_, annotation_source = NA_character_,
      annotation_source_version = NA_character_,
      annotation_source_sha256 = NA_character_,
      consequence_label = NA_character_, association_header = NA_character_,
      as_mismatch_pair = NA_character_, as_mismatch_observed = NA_character_,
      as_mismatch_class = NA_character_, as_mismatch_status = NA_character_,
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
    if (!is.null(blocked_reason[rep]) && !is.na(blocked_reason[rep])) {
      status <- "blocked"
      cause <- unname(blocked_reason[rep])
    } else if (!isTRUE(refs$ok[[g]])) {
      status <- "failed"
      cause <- refs$cause[[g]]
    } else if (is.null(des) || !isTRUE(des$ok)) {
      status <- "failed"
      cause <- des$cause %||% "the locus was not designed"
    } else if (is.null(scr) || !isTRUE(scr$ok)) {
      status <- "failed"
      cause <- if (is.null(scr)) "not screened" else scr$cause
    } else {
      s <- des$selection
      fields <- list(
        marker_chrom = as.character(s$chrom),
        marker_pos = handoff_int_pos(s$pos, "selection"),
        marker_ref = as.character(s$ref),
        marker_alt = as.character(s$alt),
        marker_source = as.character(des$marker_source),
        marker_scheme = as.character(des$scheme),
        ld_r2 = as.numeric(s$ld_r2),
        maf = as.numeric(s$maf),
        maf_source = as.character(s$maf_source),
        ld_source = as.character(s$ld_source),
        assay_verdict = as.character(scr$verdict),
        risk = as.character(scr$risk %||% NA_character_),
        disc_risk = as.character(scr$disc_risk %||% NA_character_),
        readout_simulated = if (is.null(scr$readout_simulated)) NA else isTRUE(scr$readout_simulated),
        traps_total = NA_integer_, trap_method = NA_character_,
        trap_min_identity = NA_real_, trap_scope = NA_character_,
        trap_policy = NA_character_, trap_hits = NA_integer_,
        trap_hits_exact = NA_integer_, trap_hits_mismatch = NA_integer_,
        trap_hits_gapped = NA_integer_, trap_effect = NA_character_,
        trap_note = NA_character_,
        off_target_exact_sites = as.integer(scr$off_target_exact_sites %||% NA_integer_),
        off_target_body_sites = as.integer(scr$off_target_body_sites %||% NA_integer_),
        off_target_seed_sites = as.integer(scr$off_target_seed_sites %||% NA_integer_),
        in_silico_products = as.integer(scr$in_silico_products %||% NA_integer_),
        tolerant_in_silico_products = as.integer(scr$tolerant_in_silico_products %||% NA_integer_),
        exact_in_silico_products = as.integer(scr$exact_in_silico_products %||% NA_integer_),
        evaluation_severity = as.character(scr$evaluation_severity %||% NA_character_),
        evaluation_warnings = as.integer(scr$evaluation_warnings %||% NA_integer_),
        evaluation_blocking_fails = as.integer(scr$evaluation_blocking_fails %||% NA_integer_),
        context_window_start = NA_integer_, context_window_end = NA_integer_,
        context_variants_chrom = NA_integer_, context_variants_window = NA_integer_,
        context_snps_window = NA_character_, variant_consequences = NA_character_,
        context_signature_count = NA_integer_, context_signatures = NA_character_,
        haplotype_groups_total = NA_integer_, haplotype_groups_displayed = NA_integer_,
        haplotype_frequency_sum = NA_real_, haplotype_measured = NA,
        haplotype_input_haplotypes = NA_integer_,
        haplotype_input_sample_haplotypes = NA_integer_,
        haplotype_samples = NA_integer_,
        trap_warn = NA, primer_role = NA_character_,
        flanking_primers = NA_character_, readout_class = NA_character_,
        readout_model = NA_character_, readout_note = NA_character_,
        discrimination_criterion = NA_character_,
        discrimination_observed = NA_real_,
        discrimination_limit = NA_character_,
        discrimination_status = NA_character_,
        discrimination_detail = NA_character_,
        feature_annotation_status = NA_character_,
        feature_genes = NA_character_, feature_nearest_gene = NA_character_,
        feature_nearest_gene_distance_bp = NA_integer_,
        feature_source = NA_character_, feature_build = NA_character_,
        feature_annotation_reason = NA_character_,
        association_status = NA_character_, association_trait = NA_character_,
        association_trait_label = NA_character_, effect = NA_real_,
        se = NA_real_, z = NA_real_, association_maf = NA_real_,
        p = NA_real_, q = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
        tier = NA_character_, direction_consistent = NA,
        association_index_snp = NA_character_,
        association_source = NA_character_,
        association_source_version = NA_character_,
        dossier_path = NA_character_, dossier_sha256 = NA_character_,
        dossier_schema = NA_character_, dossier_source = NA_character_,
        feature_class = NA_character_, protein_effect = NA_character_,
        protein_effect_status = NA_character_,
        protein_effect_consequence = NA_character_,
        protein_effect_ref_aa = NA_character_,
        protein_effect_alt_aa = NA_character_,
        protein_effect_ref_codon = NA_character_,
        protein_effect_alt_codon = NA_character_,
        protein_effect_codon_index = NA_integer_,
        protein_effect_gene = NA_character_, splice_region = NA,
        variant_class = NA_character_, annotation_feature_genes = NA_character_,
        overlapping_genes = NA_character_, nearest_gene = NA_character_,
        nearest_gene_distance_bp = NA_integer_, annotation_gene = NA_character_,
        annotation_gene_label = NA_character_,
        annotation_source = NA_character_,
        annotation_source_version = NA_character_,
        annotation_source_sha256 = NA_character_,
        consequence_label = NA_character_, association_header = NA_character_,
        as_mismatch_pair = NA_character_, as_mismatch_observed = NA_character_,
        as_mismatch_class = NA_character_, as_mismatch_status = NA_character_,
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
    if (!is.null(des) && isTRUE(des$ok) && !is.null(des$selection) && (status != "accepted")) {
      s <- des$selection
      fields$marker_chrom <- as.character(s$chrom)
      fields$marker_pos <- handoff_int_pos(s$pos, "selection")
      fields$marker_ref <- as.character(s$ref)
      fields$marker_alt <- as.character(s$alt)
      fields$marker_source <- as.character(des$marker_source)
      fields$marker_scheme <- as.character(des$scheme)
      fields$ld_r2 <- as.numeric(s$ld_r2)
      fields$maf <- as.numeric(s$maf)
      fields$maf_source <- as.character(s$maf_source)
      fields$ld_source <- as.character(s$ld_source)
      if (!is.null(scr)) {
        fields$assay_verdict <- as.character(scr$verdict %||% NA_character_)
        fields$risk <- as.character(scr$risk %||% NA_character_)
        fields$disc_risk <- as.character(scr$disc_risk %||% NA_character_)
        fields$readout_simulated <- if (is.null(scr$readout_simulated)) NA else isTRUE(scr$readout_simulated)
        for (nm in c(
          "off_target_exact_sites", "off_target_body_sites",
          "off_target_seed_sites", "in_silico_products",
          "tolerant_in_silico_products", "exact_in_silico_products",
          "evaluation_severity", "evaluation_warnings",
          "evaluation_blocking_fails"
        )) {
          if (!is.null(scr[[nm]])) fields[[nm]] <- scr[[nm]]
        }
      }
    }
    if (identical(status, "accepted") && !is.null(scr)) {
      for (nm in c(
        "primer_role", "flanking_primers", "readout_class", "readout_model",
        "readout_note", "discrimination_criterion", "discrimination_observed",
        "discrimination_limit", "discrimination_status", "discrimination_detail",
        "trap_warn"
      )) {
        if (!is.null(scr[[nm]])) fields[[nm]] <- scr[[nm]]
      }
    }
    if (!is.null(des)) {
      tm <- handoff_trap_hit_metrics(des, if (isTRUE(des$ok)) des$marker else NULL)
      for (nm in names(tm)) fields[[nm]] <- tm[[nm]]
      if (!is.null(des$context)) {
        cf <- handoff_context_fields(des$context)
        for (nm in names(cf)) fields[[nm]] <- cf[[nm]]
      }
      fields$trap_warn <- isTRUE(tm$trap_effect == "warned") ||
        (identical(tm$trap_policy, "penalise") && isTRUE(tm$trap_hits > 0L))
      feats <- if (!is.null(des$marker)) {
        des$marker$feature_annotation
      } else {
        des$feature_annotation
      }
      ff <- soybean_annotation_fields(feats)
      for (nm in names(ff)) fields[[nm]] <- ff[[nm]]
      mf <- handoff_mismatch_fields(des$marker)
      for (nm in names(mf)) fields[[nm]] <- mf[[nm]]
    }
    if (!is.null(scr) && !identical(status, "accepted")) {
      for (nm in c(
        "primer_role", "flanking_primers", "readout_class", "readout_model",
        "readout_note", "discrimination_criterion", "discrimination_observed",
        "discrimination_limit", "discrimination_status", "discrimination_detail",
        "trap_warn"
      )) {
        if (!is.null(scr[[nm]])) fields[[nm]] <- scr[[nm]]
      }
    }
    n <- length(loci)
    assoc_by_locus <- lapply(loci, function(loc) {
      association_output_fields(handoff_dossier_association(tables$dossiers, loc))
    })
    pick_col <- function(nm) {
      vapply(assoc_by_locus, function(x) {
        v <- x[[nm]] %||% NA
        as.character(v)[[1L]]
      }, character(1))
    }
    pick_num <- function(nm) {
      vapply(assoc_by_locus, function(x) as.numeric(x[[nm]] %||% NA_real_), numeric(1))
    }
    pick_int <- function(nm) {
      vapply(assoc_by_locus, function(x) as.integer(x[[nm]] %||% NA_integer_), integer(1))
    }
    pick_lgl <- function(nm) {
      vapply(assoc_by_locus, function(x) {
        v <- x[[nm]] %||% NA
        as.logical(v)[[1L]]
      }, logical(1))
    }
    tibble::tibble(
      locus = loci,
      trait = unname(trait[loci]),
      chrom = rep(group$chrom, n),
      pos = rep(group$pos, n),
      ref = rep(group$ref, n),
      alt = rep(group$alt, n),
      shared_position = rep(length(loci) > 1L, n),
      aliases = rep(paste(loci, collapse = ";"), n),
      representative = rep(rep, n),
      status = rep(status, n),
      marker_chrom = rep(fields$marker_chrom, n),
      marker_pos = rep(fields$marker_pos, n),
      marker_ref = rep(fields$marker_ref, n),
      marker_alt = rep(fields$marker_alt, n),
      marker_source = rep(fields$marker_source, n),
      marker_scheme = rep(fields$marker_scheme, n),
      ld_r2 = rep(fields$ld_r2, n),
      maf = rep(fields$maf, n),
      maf_source = rep(fields$maf_source, n),
      ld_source = rep(fields$ld_source, n),
      assay_verdict = rep(fields$assay_verdict, n),
      risk = rep(fields$risk, n),
      disc_risk = rep(fields$disc_risk, n),
      readout_simulated = rep(fields$readout_simulated, n),
      traps_total = rep(fields$traps_total, n),
      trap_method = rep(fields$trap_method, n),
      trap_min_identity = rep(fields$trap_min_identity, n),
      trap_scope = rep(fields$trap_scope, n),
      trap_policy = rep(fields$trap_policy, n),
      trap_hits = rep(fields$trap_hits, n),
      trap_hits_exact = rep(fields$trap_hits_exact, n),
      trap_hits_mismatch = rep(fields$trap_hits_mismatch, n),
      trap_hits_gapped = rep(fields$trap_hits_gapped, n),
      trap_effect = rep(fields$trap_effect, n),
      trap_note = rep(fields$trap_note, n),
      off_target_exact_sites = rep(fields$off_target_exact_sites, n),
      off_target_body_sites = rep(fields$off_target_body_sites, n),
      off_target_seed_sites = rep(fields$off_target_seed_sites, n),
      in_silico_products = rep(fields$in_silico_products, n),
      tolerant_in_silico_products = rep(fields$tolerant_in_silico_products, n),
      exact_in_silico_products = rep(fields$exact_in_silico_products, n),
      evaluation_severity = rep(fields$evaluation_severity, n),
      evaluation_warnings = rep(fields$evaluation_warnings, n),
      evaluation_blocking_fails = rep(fields$evaluation_blocking_fails, n),
      context_window_start = rep(fields$context_window_start, n),
      context_window_end = rep(fields$context_window_end, n),
      context_variants_chrom = rep(fields$context_variants_chrom, n),
      context_variants_window = rep(fields$context_variants_window, n),
      context_snps_window = rep(fields$context_snps_window, n),
      variant_consequences = rep(fields$variant_consequences, n),
      context_signature_count = rep(fields$context_signature_count, n),
      context_signatures = rep(fields$context_signatures, n),
      haplotype_groups_total = rep(fields$haplotype_groups_total, n),
      haplotype_groups_displayed = rep(fields$haplotype_groups_displayed, n),
      haplotype_frequency_sum = rep(fields$haplotype_frequency_sum, n),
      haplotype_measured = rep(fields$haplotype_measured, n),
      haplotype_input_haplotypes = rep(fields$haplotype_input_haplotypes, n),
      haplotype_input_sample_haplotypes = rep(fields$haplotype_input_sample_haplotypes, n),
      haplotype_samples = rep(fields$haplotype_samples, n),
      trap_warn = rep(fields$trap_warn, n),
      primer_role = rep(fields$primer_role, n),
      flanking_primers = rep(fields$flanking_primers, n),
      readout_class = rep(fields$readout_class, n),
      readout_model = rep(fields$readout_model, n),
      readout_note = rep(fields$readout_note, n),
      discrimination_criterion = rep(fields$discrimination_criterion, n),
      discrimination_observed = rep(fields$discrimination_observed, n),
      discrimination_limit = rep(fields$discrimination_limit, n),
      discrimination_status = rep(fields$discrimination_status, n),
      discrimination_detail = rep(fields$discrimination_detail, n),
      feature_annotation_status = rep(fields$feature_annotation_status, n),
      feature_genes = rep(fields$feature_genes, n),
      feature_nearest_gene = rep(fields$feature_nearest_gene, n),
      feature_nearest_gene_distance_bp = rep(fields$feature_nearest_gene_distance_bp, n),
      feature_source = rep(fields$feature_source, n),
      feature_build = rep(fields$feature_build, n),
      feature_annotation_reason = rep(fields$feature_annotation_reason, n),
      association_status = pick_col("association_status"),
      association_trait = pick_col("association_trait"),
      association_trait_label = pick_col("association_trait_label"),
      effect = pick_num("effect"),
      se = pick_num("se"),
      z = pick_num("z"),
      association_maf = pick_num("association_maf"),
      p = pick_num("p"),
      q = pick_num("q"),
      ci_low = pick_num("ci_low"),
      ci_high = pick_num("ci_high"),
      tier = pick_col("tier"),
      direction_consistent = pick_lgl("direction_consistent"),
      association_index_snp = pick_col("association_index_snp"),
      association_source = pick_col("association_source"),
      association_source_version = pick_col("association_source_version"),
      dossier_path = pick_col("dossier_path"),
      dossier_sha256 = pick_col("dossier_sha256"),
      dossier_schema = pick_col("dossier_schema"),
      dossier_source = pick_col("dossier_source"),
      feature_class = pick_col("feature_class"),
      protein_effect = pick_col("protein_effect"),
      protein_effect_status = pick_col("protein_effect_status"),
      protein_effect_consequence = pick_col("protein_effect_consequence"),
      protein_effect_ref_aa = pick_col("protein_effect_ref_aa"),
      protein_effect_alt_aa = pick_col("protein_effect_alt_aa"),
      protein_effect_ref_codon = pick_col("protein_effect_ref_codon"),
      protein_effect_alt_codon = pick_col("protein_effect_alt_codon"),
      protein_effect_codon_index = pick_int("protein_effect_codon_index"),
      protein_effect_gene = pick_col("protein_effect_gene"),
      splice_region = pick_lgl("splice_region"),
      variant_class = pick_col("variant_class"),
      annotation_feature_genes = pick_col("annotation_feature_genes"),
      overlapping_genes = pick_col("overlapping_genes"),
      nearest_gene = pick_col("nearest_gene"),
      nearest_gene_distance_bp = pick_int("nearest_gene_distance_bp"),
      annotation_gene = pick_col("annotation_gene"),
      annotation_gene_label = pick_col("annotation_gene_label"),
      annotation_source = pick_col("annotation_source"),
      annotation_source_version = pick_col("annotation_source_version"),
      annotation_source_sha256 = pick_col("annotation_source_sha256"),
      consequence_label = pick_col("consequence_label"),
      association_header = pick_col("association_header"),
      as_mismatch_pair = rep(fields$as_mismatch_pair, n),
      as_mismatch_observed = rep(fields$as_mismatch_observed, n),
      as_mismatch_class = rep(fields$as_mismatch_class, n),
      as_mismatch_status = rep(fields$as_mismatch_status, n),
      as_mismatch_detail = rep(fields$as_mismatch_detail, n),
      as_mismatch_physical_pair = rep(fields$as_mismatch_physical_pair, n),
      as_mismatch_primer_3p = rep(fields$as_mismatch_primer_3p, n),
      as_mismatch_template_3p = rep(fields$as_mismatch_template_3p, n),
      as_mismatch_strand = rep(fields$as_mismatch_strand, n),
      as_mismatch_orientation = rep(fields$as_mismatch_orientation, n),
      as_mismatch_kwok_class = rep(fields$as_mismatch_kwok_class, n),
      as_mismatch_model_score = rep(fields$as_mismatch_model_score, n),
      as_mismatch_model_ratio = rep(fields$as_mismatch_model_ratio, n),
      as_mismatch_model_class = rep(fields$as_mismatch_model_class, n),
      as_mismatch_model_risk = rep(fields$as_mismatch_model_risk, n),
      as_mismatch_model_match_eff = rep(fields$as_mismatch_model_match_eff, n),
      as_mismatch_model_mismatch_eff = rep(fields$as_mismatch_model_mismatch_eff, n),
      as_mismatch_model_source = rep(fields$as_mismatch_model_source, n),
      as_mismatch_model_version = rep(fields$as_mismatch_model_version, n),
      as_mismatch_model_context = rep(fields$as_mismatch_model_context, n),
      as_mismatch_model_reason = rep(fields$as_mismatch_model_reason, n),
      as_mismatch_primer_context_len = rep(fields$as_mismatch_primer_context_len, n),
      as_mismatch_primer_context_tm = rep(fields$as_mismatch_primer_context_tm, n),
      as_mismatch_primer_context_gc = rep(fields$as_mismatch_primer_context_gc, n),
      as_mismatch_primer_context_3p = rep(fields$as_mismatch_primer_context_3p, n),
      as_mismatch_empirical_context = rep(fields$as_mismatch_empirical_context, n),
      as_mismatch_design_context = rep(fields$as_mismatch_design_context, n),
      as_mismatch_ayyadevara_context = rep(fields$as_mismatch_ayyadevara_context, n),
      as_mismatch_empirical_sources = rep(fields$as_mismatch_empirical_sources, n),
      cause = rep(cause, n)
    )
  })
  out <- dplyr::bind_rows(rows)
  out[match(gwas$locus, out$locus), , drop = FALSE]
}

handoff_cols <- function() {
  c(
    "locus", "trait", "chrom", "pos", "ref", "alt", "shared_position",
    "aliases", "representative", "status", "marker_chrom", "marker_pos",
    "marker_ref", "marker_alt", "marker_source", "marker_scheme", "ld_r2",
    "maf", "maf_source", "ld_source", "assay_verdict", "risk", "disc_risk",
    "readout_simulated",
    "traps_total", "trap_method", "trap_min_identity", "trap_scope",
    "trap_policy", "trap_hits", "trap_hits_exact", "trap_hits_mismatch",
    "trap_hits_gapped", "trap_effect", "trap_note",
    "off_target_exact_sites", "off_target_body_sites", "off_target_seed_sites",
    "in_silico_products", "tolerant_in_silico_products",
    "exact_in_silico_products", "evaluation_severity", "evaluation_warnings",
    "evaluation_blocking_fails",
    "context_window_start", "context_window_end", "context_variants_chrom",
    "context_variants_window", "context_snps_window", "variant_consequences",
    "context_signature_count", "context_signatures", "haplotype_groups_total",
    "haplotype_groups_displayed", "haplotype_frequency_sum",
    "haplotype_measured", "haplotype_input_haplotypes",
    "haplotype_input_sample_haplotypes", "haplotype_samples", "trap_warn",
    "primer_role", "flanking_primers", "readout_class", "readout_model",
    "readout_note", "discrimination_criterion", "discrimination_observed",
    "discrimination_limit", "discrimination_status", "discrimination_detail",
    "feature_annotation_status", "feature_genes", "feature_nearest_gene",
    "feature_nearest_gene_distance_bp", "feature_source", "feature_build",
    "feature_annotation_reason", "association_status", "association_trait",
    "association_trait_label", "effect", "se", "z", "association_maf",
    "p", "q", "ci_low", "ci_high", "tier", "direction_consistent",
    "association_index_snp", "association_source", "association_source_version",
    "dossier_path", "dossier_sha256", "dossier_schema", "dossier_source",
    "feature_class", "protein_effect", "protein_effect_status",
    "protein_effect_consequence", "protein_effect_ref_aa",
    "protein_effect_alt_aa", "protein_effect_ref_codon",
    "protein_effect_alt_codon", "protein_effect_codon_index",
    "protein_effect_gene", "splice_region", "variant_class",
    "annotation_feature_genes", "overlapping_genes", "nearest_gene", "nearest_gene_distance_bp",
    "annotation_gene", "annotation_gene_label", "annotation_source",
    "annotation_source_version", "annotation_source_sha256",
    "consequence_label", "association_header", "as_mismatch_pair",
    "as_mismatch_observed", "as_mismatch_class", "as_mismatch_status",
    "as_mismatch_detail",
    "as_mismatch_physical_pair", "as_mismatch_primer_3p",
    "as_mismatch_template_3p", "as_mismatch_strand", "as_mismatch_orientation",
    "as_mismatch_kwok_class", "as_mismatch_model_score", "as_mismatch_model_ratio",
    "as_mismatch_model_class", "as_mismatch_model_risk",
    "as_mismatch_model_match_eff", "as_mismatch_model_mismatch_eff",
    "as_mismatch_model_source", "as_mismatch_model_version",
    "as_mismatch_model_context", "as_mismatch_model_reason",
    "as_mismatch_primer_context_len", "as_mismatch_primer_context_tm",
    "as_mismatch_primer_context_gc", "as_mismatch_primer_context_3p",
    "as_mismatch_empirical_context", "as_mismatch_design_context",
    "as_mismatch_ayyadevara_context", "as_mismatch_empirical_sources",
    "cause"
  )
}

handoff_csv_value <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  q <- grepl('[",\r\n]', x)
  x[q] <- paste0('"', gsub('"', '""', x[q], fixed = TRUE), '"')
  x
}

handoff_csv_line <- function(row) {
  vals <- vapply(row, handoff_csv_value, character(1))
  paste(vals, collapse = ",")
}

handoff_write_acceptance <- function(acceptance, check) {
  paths <- c(check$acceptance_cache, check$acceptance_out)
  for (path in paths) {
    fs::dir_create(dirname(path))
    declared_path(path)
  }
  have <- if (length(check$resume_loci)) check$resume_loci else character()
  opened <- lapply(paths, function(path) {
    declared_path(path)
    exists_file <- fs::file_exists(path) && file.info(path)$size > 0
    header <- !exists_file
    con <- file(path, open = if (header) "w" else "a", encoding = "UTF-8")
    if (header) {
      writeLines(paste(handoff_cols(), collapse = ","), con)
      flush(con)
    }
    con
  })
  on.exit(lapply(opened, close), add = TRUE)
  n <- nrow(acceptance)
  for (i in seq_len(n)) {
    row <- acceptance[i, , drop = FALSE]
    locus <- as.character(row$locus[[1L]])
    if (locus %in% have) {
      message(sprintf(
        "[accept %d/%d] %s status=%s cached=true",
        i, n, locus, as.character(row$status[[1L]])
      ))
      next
    }
    line <- handoff_csv_line(row)
    for (con in opened) {
      writeLines(line, con)
      flush(con)
    }
    have <- c(have, locus)
    message(sprintf(
      "[accept %d/%d] %s status=%s cause=%s marker=%s",
      i, n, locus, as.character(row$status[[1L]]),
      handoff_cause_text(row$cause[[1L]]),
      if (is.na(row$marker_chrom[[1L]])) {
        "NA"
      } else {
        paste0(
          row$marker_chrom[[1L]], ":", row$marker_pos[[1L]], " ",
          row$marker_ref[[1L]], ">", row$marker_alt[[1L]]
        )
      }
    ))
  }
  invisible(paths)
}

handoff_designs_table <- function(designs) {
  if (!length(designs)) {
    return(tibble::tibble(
      representative = character(), ok = logical(), attempts = integer(),
      scheme = character(), marker_source = character(),
      traps_total = integer(), trap_method = character(),
      trap_min_identity = numeric(), trap_scope = character(),
      trap_policy = character(), trap_hits = integer(),
      trap_hits_exact = integer(), trap_hits_mismatch = integer(),
      trap_hits_gapped = integer(), trap_effect = character(),
      trap_note = character(), context_window_start = integer(),
      context_window_end = integer(), context_variants_chrom = integer(),
      context_variants_window = integer(), context_signature_count = integer(),
      haplotype_groups_total = integer(), haplotype_groups_displayed = integer(),
      haplotype_frequency_sum = numeric(), haplotype_samples = integer(),
      trap_warn = logical(), readout_class = character(),
      discrimination_criterion = character(), discrimination_status = character(),
      cause = character()
    ))
  }
  dplyr::bind_rows(lapply(designs, function(x) {
    tm <- handoff_trap_hit_metrics(x, if (isTRUE(x$ok)) x$marker else NULL)
    cf <- handoff_context_fields(x$context)
    gate_m <- if (isTRUE(x$ok) && !is.null(x$marker)) x$marker else NULL
    meta_m <- if (is.null(gate_m)) {
      list(readout_class = NA_character_)
    } else {
      marker_primer_context(gate_m)
    }
    disc_m <- if (is.null(gate_m)) {
      list(discrimination_criterion = NA_character_, discrimination_status = NA_character_)
    } else {
      handoff_discrimination_fields(gate_m)
    }
    tibble::tibble(
      representative = x$rep,
      ok = isTRUE(x$ok),
      attempts = as.integer(x$attempts %||% 0L),
      scheme = as.character(x$scheme %||% NA_character_),
      marker_source = as.character(x$marker_source %||% NA_character_),
      traps_total = as.integer(tm$traps_total),
      trap_method = as.character(tm$trap_method),
      trap_min_identity = as.numeric(tm$trap_min_identity),
      trap_scope = as.character(tm$trap_scope),
      trap_policy = as.character(tm$trap_policy),
      trap_hits = as.integer(tm$trap_hits),
      trap_hits_exact = as.integer(tm$trap_hits_exact),
      trap_hits_mismatch = as.integer(tm$trap_hits_mismatch),
      trap_hits_gapped = as.integer(tm$trap_hits_gapped),
      trap_effect = as.character(tm$trap_effect),
      trap_note = as.character(tm$trap_note),
      context_window_start = as.integer(cf$context_window_start %||% NA_integer_),
      context_window_end = as.integer(cf$context_window_end %||% NA_integer_),
      context_variants_chrom = as.integer(cf$context_variants_chrom %||% NA_integer_),
      context_variants_window = as.integer(cf$context_variants_window %||% NA_integer_),
      context_signature_count = as.integer(cf$context_signature_count %||% NA_integer_),
      haplotype_groups_total = as.integer(cf$haplotype_groups_total %||% NA_integer_),
      haplotype_groups_displayed = as.integer(cf$haplotype_groups_displayed %||% NA_integer_),
      haplotype_frequency_sum = as.numeric(cf$haplotype_frequency_sum %||% NA_real_),
      haplotype_samples = as.integer(cf$haplotype_samples %||% NA_integer_),
      trap_warn = isTRUE(tm$trap_effect == "warned") ||
        (identical(tm$trap_policy, "penalise") && isTRUE(tm$trap_hits > 0L)),
      readout_class = as.character(meta_m$readout_class),
      discrimination_criterion = as.character(disc_m$discrimination_criterion),
      discrimination_status = as.character(disc_m$discrimination_status),
      cause = as.character(x$cause %||% NA_character_)
    )
  }))
}

handoff_shared_table <- function(groups, acceptance) {
  shared <- groups[vapply(groups$loci, length, integer(1)) > 1L, , drop = FALSE]
  if (!nrow(shared)) {
    return(tibble::tibble(
      chrom = character(), pos = integer(), n_loci = integer(),
      representative = character(), loci = character(), status = character()
    ))
  }
  statuses <- vapply(seq_len(nrow(shared)), function(i) {
    at <- acceptance$status[acceptance$representative == shared$representative[[i]]]
    if (length(at)) at[[1L]] else NA_character_
  }, character(1))
  tibble::tibble(
    chrom = shared$chrom,
    pos = shared$pos,
    n_loci = vapply(shared$loci, length, integer(1)),
    representative = shared$representative,
    loci = vapply(shared$loci, paste, character(1), collapse = ";"),
    status = statuses
  )
}


handoff_write_table <- function(x, path) {
  fs::dir_create(dirname(path))
  declared_path(path)
  readr::write_csv(x, path, na = "")
  invisible(path)
}

handoff_counts <- function(tables, groups, active, acceptance, designs, screen) {
  status <- acceptance$status
  reused <- as.integer(attr(designs, "reused") %||% 0L)
  list(
    loci_total = nrow(acceptance),
    loci_accepted = sum(status == "accepted"),
    loci_failed = sum(status == "failed"),
    loci_blocked = sum(status == "blocked"),
    unique_positions = nrow(groups),
    shared_positions = sum(vapply(groups$loci, length, integer(1)) > 1L),
    shared_aliases = sum(vapply(groups$loci, length, integer(1))[vapply(groups$loci, length, integer(1)) > 1L]),
    targets_designed = nrow(active),
    targets_design_ok = sum(vapply(designs, function(x) isTRUE(x$ok), logical(1))),
    design_attempts = sum(vapply(designs, function(x) as.integer(x$attempts %||% 0L), integer(1))),
    designs_reused = reused,
    designs_run = nrow(active) - reused,
    screen_reused = isTRUE(screen$reused),
    screen_engine = as.character(screen$engine %||% NA_character_),
    screen_genome_screens = as.integer(screen$counters$genome_screens %||% 0L),
    screen_blast_calls = as.integer(screen$counters$blast_calls %||% 0L),
    screen_unique_primers = as.integer(screen$counters$unique_primers %||% 0L),
    candidates_rows = nrow(tables$candidates),
    dossier_rows = nrow(tables$dossier),
    kasp_rows = nrow(tables$kasp),
    context_variants = nrow(tables$context),
    context_window_bp = as.integer(tables$context_window_bp %||% NA_integer_),
    context_provenance_schema = as.character(tables$provenance_schema %||% NA_character_),
    context_variant_classes = if (nrow(tables$context) && "variant_class" %in% names(tables$context)) {
      as.list(table(as.character(tables$context$variant_class)))
    } else {
      list()
    },
    context_origins = if (nrow(tables$context) && "context_origin" %in% names(tables$context)) {
      as.list(table(as.character(tables$context$context_origin)))
    } else {
      list()
    },
    haplotype_rows = nrow(tables$haplotypes),
    schemes = handoff_scheme_counts(acceptance),
    schemes_accepted = handoff_scheme_counts(
      acceptance[acceptance$status == "accepted", , drop = FALSE]
    ),
    traps_total = sum(vapply(designs, function(x) {
      as.integer(x$trap_meta$n %||% 0L)
    }, integer(1))),
    targets_with_traps = sum(vapply(designs, function(x) {
      as.integer(x$trap_meta$n %||% 0L) > 0L
    }, logical(1))),
    trap_caches_reused = sum(vapply(designs, function(x) {
      isTRUE(x$trap_meta$reused)
    }, logical(1))),
    trap_hits = sum(vapply(designs, function(x) {
      handoff_trap_hit_metrics(x, if (isTRUE(x$ok)) x$marker else NULL)$trap_hits
    }, integer(1))),
    trap_rejected = sum(vapply(designs, function(x) {
      identical(
        handoff_trap_hit_metrics(x, if (isTRUE(x$ok)) x$marker else NULL)$trap_effect,
        "rejected"
      )
    }, logical(1))),
    trap_empty = sum(vapply(designs, function(x) {
      identical(
        handoff_trap_hit_metrics(x, if (isTRUE(x$ok)) x$marker else NULL)$trap_effect,
        "empty"
      )
    }, logical(1))),
    trap_missing = sum(vapply(designs, function(x) {
      is.na(x$trap_meta$method %||% NA_character_)
    }, logical(1))),
    off_target_exact_sites = handoff_sum_screen(screen, "off_target_exact_sites"),
    off_target_body_sites = handoff_sum_screen(screen, "off_target_body_sites"),
    off_target_seed_sites = handoff_sum_screen(screen, "off_target_seed_sites"),
    in_silico_products = handoff_sum_screen(screen, "in_silico_products"),
    tolerant_in_silico_products = handoff_sum_screen(screen, "tolerant_in_silico_products"),
    evaluation_warnings = handoff_sum_screen(screen, "evaluation_warnings"),
    evaluation_blocking_fails = handoff_sum_screen(screen, "evaluation_blocking_fails")
  )
}

handoff_scheme_counts <- function(acceptance) {
  s <- as.character(acceptance$marker_scheme)
  s <- s[!is.na(s) & nzchar(s)]
  if (!length(s)) {
    return(integer())
  }
  tab <- table(s)
  out <- as.integer(tab)
  names(out) <- names(tab)
  out
}

handoff_sum_screen <- function(screen, field) {
  groups <- screen$groups
  if (!length(groups)) {
    return(0L)
  }
  as.integer(sum(vapply(groups, function(x) {
    if (isTRUE(x$ok) && !is.null(x[[field]])) {
      as.integer(x[[field]])
    } else {
      0L
    }
  }, integer(1))))
}

handoff_inputs <- function(raw) {
  inputs <- lapply(names(raw$inputs), function(name) {
    x <- raw$inputs[[name]]
    list(
      role = name,
      path = x$path,
      sha256 = x$sha256,
      bytes = x$bytes,
      rows = nrow(x$data)
    )
  })
  inputs[[length(inputs) + 1L]] <- list(
    role = "population-provenance",
    path = raw$provenance_path,
    sha256 = hash_file(raw$provenance_path),
    bytes = as.integer(file.size(raw$provenance_path)),
    rows = NA_integer_
  )
  inputs[[length(inputs) + 1L]] <- list(
    role = "dossiers",
    path = raw$dossier_dir,
    sha256 = NA_character_,
    bytes = NA_integer_,
    rows = length(raw$dossier_files)
  )
  inputs
}
