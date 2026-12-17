# =============================================================================
#  marker_handoff_inputs.R  --  reading and admitting the GWASILIY handoff
# =============================================================================
#  Split out of marker_handoff.R so each file stays within the package limit.
#  Every reader uses the producer's contract names and validates them once.

# ---- reading and admitting the contract inputs ------------------------------

handoff_path <- function(dir, ...) {
  path <- fs::path(dir, ...)
  if (!handoff_path_exists(path)) {
    abort_msg("No handoff input at {.path {path}}.")
  }
  as.character(path)
}

handoff_read_inputs <- function(handoff, population) {
  nearby_candidates <- c(
    context = file.path(population, "nearby-variants.tsv"),
    haplotypes = file.path(population, "nearby-haplotypes.csv"),
    sample_haplotypes = file.path(population, "nearby-sample-haplotypes.tsv"),
    provenance = file.path(population, "nearby-provenance.json")
  )
  use_nearby <- all(vapply(nearby_candidates, handoff_path_exists, logical(1)))
  specs <- list(
    gwas = c(handoff, "marker_crate", "gwas-loci.tsv"),
    dossier = c(handoff, "marker_crate", "dossier.tsv"),
    candidates = c(handoff, "marker_crate", "candidates.tsv"),
    blocked = c(handoff, "marker_crate", "blocked-loci.tsv"),
    lead_frequencies = c(handoff, "marker_crate", "lead-frequencies.tsv"),
    candidate_frequencies = c(handoff, "marker_crate", "candidate-frequencies.tsv"),
    kasp = c(handoff, "exports", "tidymarkers", "kasp-candidates.tsv"),
    context = if (use_nearby) {
      c(population, "nearby-variants.tsv")
    } else {
      c(population, "context-snps.tsv")
    },
    haplotypes = if (use_nearby) {
      c(population, "nearby-haplotypes.csv")
    } else {
      c(population, "population-haplotypes.csv")
    },
    sample_haplotypes = if (use_nearby) {
      c(population, "nearby-sample-haplotypes.tsv")
    } else {
      c(population, "population-sample-haplotypes.tsv")
    }
  )
  if (use_nearby && handoff_path_exists(file.path(population, "context-snps.tsv"))) {
    specs$legacy_context <- c(population, "context-snps.tsv")
  }
  paths <- lapply(specs, function(parts) do.call(handoff_path, as.list(parts)))
  inputs <- lapply(names(paths), function(name) {
    crate_input(paths[[name]], name)
  })
  names(inputs) <- names(paths)
  prov_path <- if (use_nearby) {
    handoff_path(population, "nearby-provenance.json")
  } else {
    handoff_path(population, "population-provenance.json")
  }
  prov <- jsonlite::fromJSON(prov_path, simplifyVector = TRUE)
  dossier_dir <- handoff_path(handoff, "exports", "tidymarkers", "dossiers")
  dossier_files <- sort(list.files(dossier_dir, pattern = "\\.json$", full.names = TRUE))
  if (!length(dossier_files)) {
    abort_msg("The handoff dossier directory {.path {dossier_dir}} has no JSON files.")
  }
  list(
    inputs = inputs,
    paths = paths,
    provenance_path = prov_path,
    provenance = prov,
    nearby = use_nearby,
    dossier_dir = dossier_dir,
    dossier_files = dossier_files
  )
}

handoff_admit_tables <- function(raw, handoff) {
  gwas <- crate_gwas(raw$inputs$gwas$data)
  if (!identical(unique(gwas$genome_build), HANDOFF_BUILD)) {
    abort_msg(gettextf(
      "The handoff GWAS build is %s, expected %s.",
      paste(unique(gwas$genome_build), collapse = ", "), HANDOFF_BUILD
    ))
  }
  if (any(!nzchar(gwas$gwas_run))) {
    abort_msg("The handoff GWAS table has a blank `gwas_run`.")
  }
  dossier <- crate_dossier(raw$inputs$dossier$data, gwas)
  cand <- crate_candidates_input(raw$inputs$candidates, gwas)

  kasp <- panel_from_gwas(raw$inputs$kasp$data)
  kc <- kasp$candidates
  if (nrow(kc) != nrow(gwas)) {
    abort_msg(gettextf(
      "The KASP export has %d row(s); the GWAS table has %d locus/loci.",
      nrow(kc), nrow(gwas)
    ))
  }
  kkey <- paste(kc$locus, kc$chrom, kc$pos, kc$ref, kc$alt, sep = "\r")
  gkey <- paste(gwas$locus, gwas$chrom, gwas$pos, gwas$ref, gwas$alt, sep = "\r")
  if (!setequal(kkey, gkey) || anyDuplicated(kkey)) {
    abort_msg("The KASP export and the GWAS table disagree on locus, position or alleles.")
  }
  if (!all(kc$build == HANDOFF_BUILD)) {
    abort_msg(gettextf(
      "The KASP export names build(s) %s, expected %s.",
      paste(unique(kc$build), collapse = ", "), HANDOFF_BUILD
    ))
  }
  blocked <- handoff_blocked(raw$inputs$blocked$data, gwas)
  dossiers <- handoff_admit_dossiers(raw$dossier_files, gwas, kc)

  merge_legacy <- isTRUE(raw$nearby) && !is.null(raw$inputs$legacy_context)
  context_primary <- handoff_context(
    raw$inputs$context$data, gwas, cand,
    require_targets = !merge_legacy
  )
  haplotypes <- handoff_haplotypes(raw$inputs$haplotypes$data, context_primary)
  sample_haplotypes <- handoff_sample_haplotypes(
    raw$inputs$sample_haplotypes$data, haplotypes, raw$provenance
  )
  lead_freq <- handoff_lead_frequencies(raw$inputs$lead_frequencies$data, gwas)
  cand_freq <- handoff_candidate_frequencies(
    raw$inputs$candidate_frequencies$data, cand
  )
  handoff_admit_provenance(
    raw$provenance, gwas, context_primary, haplotypes, cand_freq
  )
  context <- context_primary
  if (merge_legacy) {
    legacy <- handoff_context(
      raw$inputs$legacy_context$data, gwas, cand,
      require_targets = FALSE
    )
    kp <- paste(context$chrom, context$pos, context$ref, context$alt, sep = "\r")
    kl <- paste(legacy$chrom, legacy$pos, legacy$ref, legacy$alt, sep = "\r")
    add <- legacy[!(kl %in% kp), , drop = FALSE]
    if (nrow(add)) {
      add$context_origin <- "legacy_king_context_snp_panel"
      context <- dplyr::bind_rows(context, add)
    }
    context$context_origin[is.na(context$context_origin)] <-
      "raw_all_merged_nearby"
  }
  need <- unique(rbind(
    tibble::tibble(chrom = gwas$chrom, pos = gwas$pos, ref = gwas$ref, alt = gwas$alt),
    tibble::tibble(chrom = cand$chrom, pos = cand$pos, ref = cand$ref, alt = cand$alt)
  ))
  nkey <- paste(need$chrom, need$pos, need$ref, need$alt, sep = "\r")
  mkey <- paste(context$chrom, context$pos, context$ref, context$alt, sep = "\r")
  missing <- setdiff(nkey, mkey)
  if (length(missing)) {
    abort_msg(gettextf(
      "The nearby raw context plus legacy context-snps.tsv is missing %d GWAS/candidate allele row(s); first: %s.",
      length(missing), sub("\r", ":", missing[[1L]], fixed = TRUE)
    ))
  }
  handoff_admit_record(handoff, gwas, dossier, cand, dossiers, blocked)
  list(
    gwas = gwas,
    gwas_raw = raw$inputs$gwas$data,
    dossier = dossier,
    dossier_raw = raw$inputs$dossier$data,
    candidates = cand,
    candidates_raw = raw$inputs$candidates$data,
    blocked = blocked,
    kasp = kc,
    dossiers = dossiers,
    context = context,
    haplotypes = haplotypes,
    sample_haplotypes = sample_haplotypes,
    lead_frequencies = lead_freq,
    candidate_frequencies = cand_freq,
    build = unique(gwas$genome_build),
    context_window_bp = as.integer(
      raw$provenance$source$context_bp %||%
        raw$provenance$population$context_window_bp %||% NA_integer_
    ),
    provenance_schema = as.character(raw$provenance$schema %||% NA_character_)
  )
}

handoff_blocked <- function(blocked, gwas) {
  need_cols(blocked, c("locus", "chrom", "pos", "reason"), arg = "blocked-loci")
  if (!nrow(blocked)) {
    return(tibble::tibble(locus = character(), reason = character()))
  }
  locus <- as.character(blocked$locus)
  chrom <- as.character(blocked$chrom)
  pos <- handoff_int_pos(blocked$pos, "blocked-loci")
  reason <- as.character(blocked$reason)
  if (anyNA(locus) || any(!nzchar(locus)) || anyNA(reason) || any(!nzchar(reason))) {
    abort_msg("Every blocked-loci row needs a `locus` and a non-blank `reason`.")
  }
  if (anyDuplicated(locus)) {
    abort_msg("`blocked-loci.tsv` repeats a locus.")
  }
  at <- match(locus, gwas$locus)
  if (anyNA(at)) {
    abort_msg(gettextf(
      "`blocked-loci.tsv` names locus/loci absent from the GWAS table: %s.",
      paste(locus[is.na(at)], collapse = ", ")
    ))
  }
  if (any(chrom != gwas$chrom[at]) || any(pos != gwas$pos[at])) {
    abort_msg("A blocked-loci row disagrees with the GWAS table on chrom/pos.")
  }
  tibble::tibble(locus = locus, reason = reason)
}

handoff_admit_dossiers <- function(files, gwas, kasp) {
  docs <- lapply(files, function(path) {
    tryCatch(
      jsonlite::fromJSON(path, simplifyVector = FALSE),
      error = function(e) {
        abort_msg("Cannot parse dossier {.path {path}}: {conditionMessage(e)}")
      }
    )
  })
  out <- lapply(seq_along(docs), function(i) {
    doc <- docs[[i]]
    if (!identical(doc$schema, "gwas-locus-dossier-v1")) {
      abort_msg(gettextf(
        "Dossier schema is %s, expected gwas-locus-dossier-v1.",
        as.character(doc$schema %||% "missing")
      ))
    }
    loc <- doc$locus
    if (!is.list(loc)) abort_msg("A dossier has no `locus` object.")
    need <- c(
      "locus_id", "trait", "chrom", "bp", "genome_build", "species_taxid",
      "crop_key", "index_snp"
    )
    for (field in need) {
      val <- loc[[field]]
      if (is.null(val) || length(val) != 1L || is.na(val) || !nzchar(as.character(val))) {
        abort_msg(gettextf("A dossier `locus` has no `%s`.", field))
      }
    }
    if (!identical(as.character(loc$genome_build), HANDOFF_BUILD)) {
      abort_msg(gettextf(
        "Dossier %s names build %s, expected %s.",
        as.character(loc$locus_id), as.character(loc$genome_build), HANDOFF_BUILD
      ))
    }
    if (!identical(as.character(loc$species_taxid), HANDOFF_TAXID)) {
      abort_msg(gettextf(
        "Dossier %s names taxid %s, expected %s.",
        as.character(loc$locus_id), as.character(loc$species_taxid), HANDOFF_TAXID
      ))
    }
    if (!identical(as.character(loc$crop_key), HANDOFF_CROP)) {
      abort_msg(gettextf(
        "Dossier %s names crop %s, expected %s.",
        as.character(loc$locus_id), as.character(loc$crop_key), HANDOFF_CROP
      ))
    }
    path <- files[[i]]
    assoc_fields <- association_extract_doc(
      doc, as.character(loc$locus_id), as.character(fs::path_abs(path)),
      hash_file(path),
      source_kind = "handoff_dossier_v1"
    )
    list(
      locus_id = as.character(loc$locus_id),
      trait = as.character(loc$trait),
      chrom = as.character(loc$chrom),
      bp = suppressWarnings(as.numeric(loc$bp)),
      ref = NULL, alt = NULL,
      index_snp = as.character(loc$index_snp),
      assoc = doc$associations,
      association = assoc_fields
    )
  })
  ids <- vapply(out, `[[`, character(1), "locus_id")
  if (anyDuplicated(ids)) abort_msg("Two dossier files name the same locus.")
  missing <- setdiff(gwas$locus, ids)
  if (length(missing)) {
    abort_msg(gettextf(
      "The dossier directory has no file for locus/loci: %s.",
      paste(missing, collapse = ", ")
    ))
  }
  extra <- setdiff(ids, gwas$locus)
  if (length(extra)) {
    abort_msg(gettextf(
      "The dossier directory names locus/loci absent from the GWAS table: %s.",
      paste(extra, collapse = ", ")
    ))
  }
  kasp_trait <- stats::setNames(kasp$trait, kasp$locus)
  for (doc in out) {
    i <- match(doc$locus_id, gwas$locus)
    if (doc$chrom != gwas$chrom[[i]] || doc$bp != gwas$pos[[i]]) {
      abort_msg(gettextf(
        "Dossier %s disagrees with the GWAS row on chrom/bp.", doc$locus_id
      ))
    }
    if (!identical(doc$trait, kasp_trait[[doc$locus_id]])) {
      abort_msg(gettextf(
        "Dossier %s trait %s disagrees with the KASP export trait %s.",
        doc$locus_id, doc$trait, kasp_trait[[doc$locus_id]]
      ))
    }
    alleles <- locus_index_alleles(doc$index_snp, gwas$pos[[i]])
    if (is.null(alleles) || alleles$ref != gwas$ref[[i]] || alleles$alt != gwas$alt[[i]]) {
      abort_msg(gettextf(
        "Dossier %s `index_snp` disagrees with the GWAS alleles.", doc$locus_id
      ))
    }
    assoc <- doc$assoc
    if (!is.list(assoc) || !length(assoc)) {
      abort_msg(gettextf("Dossier %s has no association.", doc$locus_id))
    }
    hit <- vapply(assoc, function(a) {
      identical(as.character(a$chrom %||% ""), gwas$chrom[[i]]) &&
        identical(suppressWarnings(as.numeric(a$bp %||% NA)), as.numeric(gwas$pos[[i]])) &&
        identical(toupper(as.character(a$ref %||% "")), gwas$ref[[i]]) &&
        identical(toupper(as.character(a$alt %||% "")), gwas$alt[[i]])
    }, logical(1))
    if (!any(hit)) {
      abort_msg(gettextf(
        "Dossier %s has no association matching the GWAS REF/ALT alleles.",
        doc$locus_id
      ))
    }
  }
  tibble::tibble(
    locus = ids,
    trait = vapply(out, `[[`, character(1), "trait"),
    file = basename(files),
    association = lapply(out, `[[`, "association")
  )
}

handoff_int_pos <- function(x, arg) {
  if (any(bad_position(x))) {
    abort_msg(gettextf("`%s` has a position that is not a positive whole number.", arg))
  }
  suppressWarnings(as.integer(as.character(x)))
}

handoff_num <- function(x, arg) {
  out <- suppressWarnings(as.numeric(as.character(x)))
  if (anyNA(out) || any(!is.finite(out))) {
    abort_msg(gettextf("`%s` has a value that is not a finite number.", arg))
  }
  out
}

handoff_context <- function(context, gwas, cand, require_targets = TRUE) {
  need_cols(context, c("chrom", "pos", "ref", "alt"), arg = "context-snps")
  out <- tibble::tibble(
    chrom = as.character(context$chrom),
    pos = handoff_int_pos(context$pos, "context-snps"),
    ref = toupper(as.character(context$ref)),
    alt = toupper(as.character(context$alt)),
    pop_freq = if ("pop_freq" %in% names(context)) {
      suppressWarnings(as.numeric(as.character(context$pop_freq)))
    } else {
      NA_real_
    }
  )
  extra <- setdiff(names(context), c("chrom", "pos", "ref", "alt", "pop_freq"))
  for (nm in extra) {
    out[[nm]] <- context[[nm]]
  }
  if (anyDuplicated(paste(out$chrom, out$pos, out$ref, out$alt, sep = "\r"))) {
    abort_msg("`context-snps.tsv` repeats a chrom:pos:ref:alt variant.")
  }
  ckey <- paste(out$chrom, out$pos, out$ref, out$alt, sep = "\r")
  need <- rbind(
    tibble::tibble(chrom = gwas$chrom, pos = gwas$pos, ref = gwas$ref, alt = gwas$alt),
    tibble::tibble(chrom = cand$chrom, pos = cand$pos, ref = cand$ref, alt = cand$alt)
  )
  need <- unique(need)
  nkey <- paste(need$chrom, need$pos, need$ref, need$alt, sep = "\r")
  missing <- setdiff(nkey, ckey)
  if (isTRUE(require_targets) && length(missing)) {
    abort_msg(gettextf(
      "`context-snps.tsv` is missing %d GWAS/candidate allele row(s); first: %s.",
      length(missing), sub("\r", ":", missing[[1L]], fixed = TRUE)
    ))
  }
  out
}

handoff_haplotypes <- function(haplotypes, context) {
  out <- normalise_haplotypes(haplotypes)
  ckey <- paste(context$chrom, context$pos, context$ref, context$alt, sep = "\r")
  hkey <- paste(out$chrom, out$pos, out$ref, out$alt, sep = "\r")
  unknown <- setdiff(unique(hkey), ckey)
  if (length(unknown)) {
    abort_msg(gettextf(
      "`population-haplotypes.csv` names %d variant(s) absent from context-snps.tsv; first: %s.",
      length(unknown), unknown[[1L]]
    ))
  }
  out
}

handoff_sample_haplotypes <- function(map, haplotypes, prov) {
  need_cols(
    map, c("sample", "haplotype_index", "chrom", "haplotype"),
    arg = "population-sample-haplotypes"
  )
  out <- tibble::tibble(
    sample = as.character(map$sample),
    haplotype_index = suppressWarnings(as.integer(map$haplotype_index)),
    chrom = as.character(map$chrom),
    haplotype = as.character(map$haplotype)
  )
  blank_id <- anyNA(out$sample) || any(!nzchar(out$sample)) || anyNA(out$chrom) ||
    any(!nzchar(out$chrom)) || anyNA(out$haplotype) || any(!nzchar(out$haplotype))
  if (blank_id) {
    abort_msg("`population-sample-haplotypes.tsv` has a blank sample, chrom or haplotype.")
  }
  if (anyNA(out$haplotype_index) || any(!out$haplotype_index %in% c(1L, 2L))) {
    abort_msg("`population-sample-haplotypes.tsv` has a haplotype_index outside 1/2.")
  }
  if (anyDuplicated(paste(out$sample, out$chrom, out$haplotype_index, sep = "\r")) > 0L) {
    abort_msg("`population-sample-haplotypes.tsv` repeats sample/chrom/haplotype_index.")
  }
  hkeys <- unique(paste(haplotypes$chrom, haplotypes$haplotype, sep = "\r"))
  mkeys <- unique(paste(out$chrom, out$haplotype, sep = "\r"))
  non_ref <- !grepl("_H0000$", out$haplotype)
  missing_pop <- setdiff(unique(paste(out$chrom[non_ref], out$haplotype[non_ref], sep = "\r")), hkeys)
  if (length(missing_pop)) {
    abort_msg(gettextf(
      "`population-sample-haplotypes.tsv` names haplotype(s) absent from population-haplotypes.csv: %s.",
      paste(utils::head(missing_pop, 3L), collapse = ", ")
    ))
  }
  missing_map <- setdiff(hkeys, mkeys)
  if (length(missing_map)) {
    abort_msg(gettextf(
      "`population-sample-haplotypes.tsv` omits haplotype(s) present in population-haplotypes.csv: %s.",
      paste(utils::head(missing_map, 3L), collapse = ", ")
    ))
  }
  chroms <- chromosome_levels(haplotypes$chrom)
  if (!setequal(unique(out$chrom), chroms)) {
    abort_msg("`population-sample-haplotypes.tsv` chromosomes disagree with the haplotype table.")
  }
  for (ch in chroms) {
    at <- out[out$chrom == ch, , drop = FALSE]
    by_sample <- table(at$sample)
    if (length(by_sample) && any(by_sample != 2L)) {
      abort_msg(gettextf(
        "Each sample must map to two haplotypes on chromosome %s.", ch
      ))
    }
    if (anyDuplicated(paste(at$sample, at$haplotype_index)) > 0L) {
      abort_msg(gettextf(
        "`population-sample-haplotypes.tsv` repeats a sample/haplotype_index on chromosome %s.", ch
      ))
    }
  }
  ns <- length(unique(out$sample))
  nearby_prov <- identical(
    prov$schema %||% "", "gwasiliy-tidymarkers-nearby-v1"
  )
  prov_samples <- if (nearby_prov) {
    prov$source$sample_count
  } else {
    prov$population$genotype_samples
  }
  if (!is.null(prov_samples) && ns != as.integer(prov_samples)) {
    abort_msg(gettextf(
      "`population-sample-haplotypes.tsv` has %d sample(s); provenance names %s.",
      ns, as.character(prov_samples)
    ))
  }
  haps_prov <- if (nearby_prov) NULL else prov$population$genotype_haplotypes
  if (!is.null(haps_prov) && as.integer(haps_prov) != 2L * ns) {
    abort_msg("Population provenance haplotypes disagree with the sample map.")
  }
  map_rows <- if (nearby_prov) {
    prov$selected$sample_haplotype_rows
  } else {
    prov$haplotypes$sample_map$rows
  }
  if (!is.null(map_rows) && as.integer(map_rows) != nrow(out)) {
    abort_msg("Population provenance sample-map rows disagree with the sample map table.")
  }
  map_samples <- if (nearby_prov) {
    prov$source$sample_count
  } else {
    prov$haplotypes$sample_map$samples
  }
  if (!is.null(map_samples) && as.integer(map_samples) != ns) {
    abort_msg("Population provenance sample-map samples disagree with the sample map table.")
  }
  freq_tbl <- unique(haplotypes[, c("chrom", "haplotype", "freq"), drop = FALSE])
  counts <- dplyr::count(out, .data$chrom, .data$haplotype, name = "n")
  totals <- dplyr::count(out, .data$chrom, name = "total")
  derived <- dplyr::left_join(counts, totals, by = "chrom")
  derived$freq_map <- derived$n / derived$total
  joined <- dplyr::inner_join(
    derived, freq_tbl,
    by = c("chrom", "haplotype")
  )
  seen <- !is.na(joined$freq)
  if (any(seen) && any(abs(joined$freq_map[seen] - joined$freq[seen]) > 1e-6)) {
    abort_msg("`population-sample-haplotypes.tsv` frequencies disagree with the haplotypes table.")
  }
  out
}

handoff_key <- function(x) {
  paste(x$locus, x$chrom, x$pos, x$ref, x$alt, sep = "\r")
}

handoff_check_sidecar_keys <- function(side, expected, arg) {
  if (nrow(side) != nrow(expected)) {
    abort_msg(gettextf(
      "`%s` has %d row(s); the contract table has %d.", arg, nrow(side), nrow(expected)
    ))
  }
  a <- handoff_key(expected)
  b <- handoff_key(side)
  if (!setequal(a, b) || anyDuplicated(b)) {
    abort_msg(gettextf(
      "`%s` does not match the contract table on locus/chrom/pos/ref/alt.", arg
    ))
  }
  match(a, b)
}

handoff_lead_frequencies <- function(lead, gwas) {
  need_cols(
    lead, c("locus", "chrom", "pos", "ref", "alt", "maf", "coordinate_build"),
    arg = "lead-frequencies"
  )
  out <- tibble::tibble(
    locus = as.character(lead$locus), chrom = as.character(lead$chrom),
    pos = handoff_int_pos(lead$pos, "lead-frequencies"),
    ref = toupper(as.character(lead$ref)), alt = toupper(as.character(lead$alt)),
    maf = handoff_num(lead$maf, "lead-frequencies"),
    coordinate_build = as.character(lead$coordinate_build)
  )
  if (!all(out$coordinate_build == HANDOFF_BUILD)) {
    abort_msg(gettextf(
      "`lead-frequencies.tsv` names build(s) %s, expected %s.",
      paste(unique(out$coordinate_build), collapse = ", "), HANDOFF_BUILD
    ))
  }
  at <- handoff_check_sidecar_keys(out, gwas, "lead-frequencies.tsv")
  if (any(abs(out$maf[at] - gwas$maf) > 1e-6)) {
    abort_msg("`lead-frequencies.tsv` MAF disagrees with the GWAS table.")
  }
  out
}

handoff_candidate_frequencies <- function(cfreq, cand) {
  need_cols(
    cfreq,
    c("locus", "chrom", "pos", "ref", "alt", "maf", "ld_r2", "coordinate_build"),
    arg = "candidate-frequencies"
  )
  out <- tibble::tibble(
    locus = as.character(cfreq$locus), chrom = as.character(cfreq$chrom),
    pos = handoff_int_pos(cfreq$pos, "candidate-frequencies"),
    ref = toupper(as.character(cfreq$ref)), alt = toupper(as.character(cfreq$alt)),
    maf = handoff_num(cfreq$maf, "candidate-frequencies"),
    ld_r2 = handoff_num(cfreq$ld_r2, "candidate-frequencies"),
    coordinate_build = as.character(cfreq$coordinate_build)
  )
  if (!all(out$coordinate_build == HANDOFF_BUILD)) {
    abort_msg(gettextf(
      "`candidate-frequencies.tsv` names build(s) %s, expected %s.",
      paste(unique(out$coordinate_build), collapse = ", "), HANDOFF_BUILD
    ))
  }
  at <- handoff_check_sidecar_keys(out, cand, "candidate-frequencies.tsv")
  if (any(abs(out$maf[at] - cand$maf) > 1e-6) || any(abs(out$ld_r2[at] - cand$ld_r2) > 1e-6)) {
    abort_msg("`candidate-frequencies.tsv` MAF/LD disagrees with `candidates.tsv`.")
  }
  out
}

handoff_admit_provenance <- function(prov, gwas, context, haplotypes, cand_freq) {
  schema <- as.character(prov$schema %||% "missing")
  nearby_prov <- identical(schema, "gwasiliy-tidymarkers-nearby-v1")
  if (!nearby_prov && !identical(schema, "gwasiliy-tidymarkers-population-v1")) {
    abort_msg(gettextf(
      paste0(
        "Population provenance schema is %s, expected ",
        "gwasiliy-tidymarkers-nearby-v1 or gwasiliy-tidymarkers-population-v1."
      ),
      schema
    ))
  }
  if (!identical(as.character(prov$coordinate_build), HANDOFF_BUILD)) {
    abort_msg(gettextf(
      "Population provenance names build %s, expected %s.",
      as.character(prov$coordinate_build %||% "missing"), HANDOFF_BUILD
    ))
  }
  gwas_positions <- length(unique(paste(gwas$chrom, gwas$pos)))
  if (nearby_prov) {
    if (is.null(prov$selected$variants)) {
      abort_msg("Nearby provenance is missing `selected.variants`.")
    }
    if (as.integer(prov$selected$variants) != nrow(context)) {
      abort_msg("Nearby provenance `selected.variants` disagrees with nearby-variants.tsv.")
    }
    tv <- prov$selected$target_variants
    if (!is.null(tv) && as.integer(tv) != gwas_positions) {
      abort_msg("Nearby provenance `selected.target_variants` disagrees with the GWAS positions.")
    }
    hr <- prov$selected$haplotype_rows
    if (!is.null(hr) && as.integer(hr) != nrow(haplotypes)) {
      abort_msg("Nearby provenance `selected.haplotype_rows` disagrees with the haplotype table.")
    }
    sc <- prov$source$sample_count
    if (!is.null(sc) && as.integer(sc) <= 0L) {
      abort_msg("Nearby provenance sample_count is not positive.")
    }
    cb <- prov$source$context_bp
    if (!is.null(cb) && as.integer(cb) <= 0L) {
      abort_msg("Nearby provenance context_bp is not positive.")
    }
    return(invisible(TRUE))
  }
  checks <- list(
    target_count = prov$population$target_count %||% nrow(gwas),
    selected_variants = prov$selected$variants %||% nrow(context),
    target_variants = prov$selected$target_variants %||% gwas_positions,
    hap_rows = prov$haplotypes$rows %||% nrow(haplotypes)
  )
  if (!is.null(prov$population$target_count) && checks$target_count != nrow(gwas)) {
    abort_msg("Population provenance `target_count` disagrees with the GWAS rows.")
  }
  if (!is.null(prov$selected$variants) && checks$selected_variants != nrow(context)) {
    abort_msg("Population provenance `selected.variants` disagrees with context-snps.tsv.")
  }
  if (!is.null(prov$selected$target_variants) && checks$target_variants != gwas_positions) {
    abort_msg("Population provenance `selected.target_variants` disagrees with the GWAS positions.")
  }
  if (!is.null(prov$haplotypes$rows) && checks$hap_rows != nrow(haplotypes)) {
    abort_msg("Population provenance `haplotypes.rows` disagrees with the haplotype table.")
  }
  samples <- prov$population$genotype_samples
  haps <- prov$population$genotype_haplotypes
  if (!is.null(samples) && !is.null(haps) && haps != 2L * samples) {
    abort_msg("Population provenance samples and haplotypes are not in a 1:2 ratio.")
  }
  sha <- prov$population$genotype_sha256
  if (!is.null(sha) && nzchar(sha) && "source_sha256" %in% names(cand_freq)) {
    src <- nzchar(as.character(cand_freq$source_sha256))
    if (!all(as.character(cand_freq$source_sha256[src]) == sha)) {
      abort_msg("Candidate frequencies name a genotype source SHA different from provenance.")
    }
  }
  invisible(TRUE)
}

handoff_admit_record <- function(handoff, gwas, dossier, cand, dossiers, blocked) {
  path <- fs::path(handoff, "export-record.json")
  if (!fs::file_exists(path)) {
    return(invisible(TRUE))
  }
  rec <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  counts <- rec$counts
  if (is.null(counts)) {
    return(invisible(TRUE))
  }
  actual <- list(
    gwas_loci = nrow(gwas),
    candidate_rows = nrow(cand),
    dossier_rows = nrow(dossier),
    dossier_loci = nrow(dossiers),
    blocked_loci = nrow(blocked),
    unique_lead_positions = length(unique(paste(gwas$chrom, gwas$pos)))
  )
  for (name in intersect(names(actual), names(counts))) {
    if (!isTRUE(all.equal(as.integer(counts[[name]]), as.integer(actual[[name]])))) {
      abort_msg(gettextf(
        "export-record.json `counts.%s` is %s, actual is %s.",
        name, as.character(counts[[name]]), as.character(actual[[name]])
      ))
    }
  }
  invisible(TRUE)
}
