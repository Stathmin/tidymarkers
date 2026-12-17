# =============================================================================
#  marker_handoff_association.R  --  real dossier association/annotation header
# =============================================================================
#  The handoff plots carry a one-line GWAS association + variant-consequence
#  header.  Values come verbatim from the Merovingen GWAS dossier (v2) or the
#  handoff dossier (v1); nothing is invented when a source field is missing.

HANDOFF_ASSOCIATION_SCHEMA <- "tidymarkers/association-header@1"

association_scalar_chr <- function(x) {
  if (is.null(x) || !length(x)) {
    return(NA_character_)
  }
  x <- as.character(x[[1L]])
  if (is.na(x) || !nzchar(x)) NA_character_ else x
}

association_scalar_num <- function(x) {
  if (is.null(x) || !length(x)) {
    return(NA_real_)
  }
  suppressWarnings(as.numeric(x[[1L]]))
}

association_scalar_int <- function(x) {
  v <- association_scalar_num(x)
  if (is.na(v) || !is.finite(v)) NA_integer_ else as.integer(round(v))
}

association_chr_vec <- function(x) {
  if (is.null(x) || !length(x)) {
    return(character())
  }
  v <- as.character(unlist(x, use.names = FALSE))
  v[!is.na(v) & nzchar(v)]
}

association_format_number <- function(x, digits = 3L, signed = FALSE) {
  if (length(x) != 1L || is.na(x) || !is.finite(x)) {
    return("NA")
  }
  if (x == 0) {
    return(if (signed) "+0" else "0")
  }
  ax <- abs(x)
  if (ax < 1e-3) {
    e <- floor(log10(ax))
    m <- x / 10^e
    m <- sign(m) * round(abs(m), digits - 1L)
    if (abs(m) >= 10) {
      m <- m / 10
      e <- e + 1L
    }
    s <- sprintf("%.*f", digits - 1L, m)
    if (signed && !startsWith(s, "-")) s <- paste0("+", s)
    return(paste0(s, "e", e))
  }
  dec <- max(0L, as.integer(digits - 1L - floor(log10(ax))))
  s <- sprintf(paste0("%.", dec, "f"), x)
  if (signed && !startsWith(s, "-")) s <- paste0("+", s)
  s
}

association_gene_label <- function(ann) {
  feature_genes <- association_chr_vec(ann$feature_genes)
  overlap <- association_chr_vec(ann$overlapping_genes)
  nearest <- association_scalar_chr(ann$nearest_gene)
  dist <- association_scalar_int(ann$nearest_gene_distance_bp)
  gene <- if (length(overlap)) {
    overlap[[1L]]
  } else if (length(feature_genes)) {
    feature_genes[[1L]]
  } else {
    nearest
  }
  if (is.na(gene)) {
    return(NA_character_)
  }
  if (!is.na(nearest) && identical(gene, nearest) && !is.na(dist) && dist > 0L) {
    return(paste0(gene, " +", dist, "bp"))
  }
  gene
}

association_consequence_label <- function(ann) {
  if (is.null(ann) || !length(ann)) {
    return("consequence unknown")
  }
  fc <- association_scalar_chr(ann$feature_class)
  pe <- association_scalar_chr(ann$protein_effect)
  peffs <- ann$protein_effects
  first <- if (is.list(peffs) && length(peffs) && is.list(peffs[[1L]])) {
    peffs[[1L]]
  } else {
    list()
  }
  ref_aa <- association_scalar_chr(first$ref_aa)
  alt_aa <- association_scalar_chr(first$alt_aa)
  consequence <- association_scalar_chr(first$consequence)
  splice <- isTRUE(ann$splice_region) ||
    any(grepl("splice", tolower(c(pe, consequence)), fixed = TRUE))
  if (splice) {
    return("splice")
  }
  if (!is.na(pe)) {
    low <- tolower(pe)
    aa_change <- if (!is.na(ref_aa) && !is.na(alt_aa)) {
      sprintf(" (%s>%s)", ref_aa, alt_aa)
    } else {
      ""
    }
    if (low == "missense") {
      return(paste0("missense", aa_change))
    }
    if (low == "synonymous") {
      return("synonymous")
    }
    if (low %in% c("stop_gained", "stop_lost", "start_lost", "frameshift")) {
      return(paste0(low, aa_change))
    }
    if (grepl("frameshift", low, fixed = TRUE)) {
      return(paste0(low, aa_change))
    }
    if (!is.na(fc) && !identical(tolower(fc), "cds")) {
      return(paste(fc, pe))
    }
    return(pe)
  }
  if (!is.na(fc)) {
    return(fc)
  }
  vc <- association_scalar_chr(ann$variant_class)
  if (!is.na(vc) && !identical(toupper(vc), "SNP")) {
    return(tolower(vc))
  }
  "consequence unknown"
}

association_header_text <- function(assoc) {
  if (is.null(assoc) || !length(assoc)) {
    return(NA_character_)
  }
  if (!isTRUE(assoc$found)) {
    loc <- association_scalar_chr(assoc$locus) %||% "unknown locus"
    return(paste0(
      loc, " | association unavailable (", assoc$reason %||% "dossier not found",
      ") | consequence unknown"
    ))
  }
  trait <- association_scalar_chr(assoc$trait)
  if (is.na(trait)) trait <- "trait unknown"
  effect <- association_scalar_num(assoc$effect)
  se <- association_scalar_num(assoc$se)
  z <- association_scalar_num(assoc$z)
  p <- association_scalar_num(assoc$p)
  q <- association_scalar_num(assoc$q)
  maf <- association_scalar_num(assoc$maf)
  ci_low <- association_scalar_num(assoc$ci_low)
  ci_high <- association_scalar_num(assoc$ci_high)
  tier <- association_scalar_chr(assoc$tier)
  parts <- trait
  if (!is.na(effect)) {
    eff <- paste0(
      "ALT effect ",
      association_format_number(effect, signed = TRUE)
    )
    extras <- c(
      if (!is.na(se)) paste0("SE ", association_format_number(se)),
      if (!is.na(z)) paste0("z ", association_format_number(z)),
      if (!is.na(ci_low) && !is.na(ci_high)) {
        paste0(
          "CI ", association_format_number(ci_low), "..",
          association_format_number(ci_high)
        )
      }
    )
    if (length(extras)) eff <- paste0(eff, " (", paste(extras, collapse = ", "), ")")
    parts <- c(parts, eff)
  } else if (all(is.na(c(p, q, maf, tier)))) {
    parts <- c(parts, "association fields unavailable in dossier")
  }
  if (!is.na(maf)) parts <- c(parts, paste0("MAF ", association_format_number(maf)))
  if (!is.na(p)) parts <- c(parts, paste0("p ", association_format_number(p)))
  if (!is.na(q)) parts <- c(parts, paste0("q ", association_format_number(q)))
  if (!is.na(tier)) parts <- c(parts, paste0("tier ", tier))
  cons <- association_scalar_chr(assoc$consequence_label)
  if (is.na(cons)) cons <- "consequence unknown"
  parts <- c(parts, cons)
  gene <- association_scalar_chr(assoc$annotation_gene_label)
  if (!is.na(gene)) parts <- c(parts, gene)
  paste(parts, collapse = " | ")
}

association_extract_annotation <- function(anns, locus = list()) {
  empty <- list(
    feature_class = NA_character_,
    protein_effect = NA_character_,
    protein_effect_status = NA_character_,
    protein_effect_consequence = NA_character_,
    protein_effect_ref_aa = NA_character_,
    protein_effect_alt_aa = NA_character_,
    protein_effect_ref_codon = NA_character_,
    protein_effect_alt_codon = NA_character_,
    protein_effect_codon_index = NA_integer_,
    protein_effect_gene = NA_character_,
    splice_region = NA,
    variant_class = NA_character_,
    feature_genes = NA_character_,
    overlapping_genes = NA_character_,
    nearest_gene = NA_character_,
    nearest_gene_distance_bp = NA_integer_,
    annotation_gene = NA_character_,
    annotation_gene_label = NA_character_,
    annotation_source = NA_character_,
    annotation_source_version = NA_character_,
    annotation_source_sha256 = NA_character_,
    consequence_label = "consequence unknown"
  )
  if (!is.list(anns) || !length(anns)) {
    return(empty)
  }
  pick <- which(vapply(anns, function(a) {
    identical(tolower(as.character(a$role %||% "")), "index")
  }, logical(1)))
  if (!length(pick)) pick <- seq_along(anns)
  bp <- association_scalar_int(locus$bp)
  chrom <- association_scalar_chr(locus$chrom)
  if (length(pick) > 1L && !is.na(bp)) {
    match_bp <- pick[vapply(anns[pick], function(a) {
      same <- identical(association_scalar_int(a$bp), bp)
      if (!same || is.na(chrom)) {
        same
      } else {
        identical(association_scalar_chr(a$chrom), chrom)
      }
    }, logical(1))]
    if (length(match_bp)) pick <- match_bp
  }
  ann <- anns[[pick[[1L]]]]
  peffs <- ann$protein_effects
  first <- if (is.list(peffs) && length(peffs) && is.list(peffs[[1L]])) {
    peffs[[1L]]
  } else {
    list()
  }
  fg <- association_chr_vec(ann$feature_genes)
  ov <- association_chr_vec(ann$overlapping_genes)
  gene_label <- association_gene_label(ann)
  gene_id <- association_scalar_chr(first$gene_id)
  if (is.na(gene_id)) gene_id <- gene_label
  out <- list(
    feature_class = association_scalar_chr(ann$feature_class),
    protein_effect = association_scalar_chr(ann$protein_effect),
    protein_effect_status = association_scalar_chr(ann$protein_effect_status),
    protein_effect_consequence = association_scalar_chr(first$consequence),
    protein_effect_ref_aa = association_scalar_chr(first$ref_aa),
    protein_effect_alt_aa = association_scalar_chr(first$alt_aa),
    protein_effect_ref_codon = association_scalar_chr(first$ref_codon),
    protein_effect_alt_codon = association_scalar_chr(first$alt_codon),
    protein_effect_codon_index = association_scalar_int(first$codon_index),
    protein_effect_gene = gene_id,
    splice_region = if (is.null(ann$splice_region)) NA else isTRUE(ann$splice_region),
    variant_class = association_scalar_chr(ann$variant_class),
    feature_genes = if (length(fg)) paste(fg, collapse = ";") else NA_character_,
    overlapping_genes = if (length(ov)) paste(ov, collapse = ";") else NA_character_,
    nearest_gene = association_scalar_chr(ann$nearest_gene),
    nearest_gene_distance_bp = association_scalar_int(ann$nearest_gene_distance_bp),
    annotation_gene = gene_id %||% gene_label,
    annotation_gene_label = gene_label,
    annotation_source = association_scalar_chr(ann$source),
    annotation_source_version = association_scalar_chr(ann$source_version),
    annotation_source_sha256 = association_scalar_chr(ann$source_sha256)
  )
  out$consequence_label <- association_consequence_label(c(out, list(
    protein_effects = peffs
  )))
  out
}

association_fields_na <- function(locus = NA_character_, reason = "dossier not found") {
  list(
    found = FALSE, locus = locus, reason = reason,
    trait = NA_character_, trait_label = NA_character_,
    effect = NA_real_, se = NA_real_, z = NA_real_,
    maf = NA_real_, p = NA_real_, q = NA_real_,
    ci_low = NA_real_, ci_high = NA_real_,
    tier = NA_character_, direction_consistent = NA,
    index_snp = NA_character_, association_source = NA_character_,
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
    variant_class = NA_character_, feature_genes = NA_character_,
    overlapping_genes = NA_character_, nearest_gene = NA_character_,
    nearest_gene_distance_bp = NA_integer_,
    annotation_gene = NA_character_, annotation_gene_label = NA_character_,
    annotation_source = NA_character_,
    annotation_source_version = NA_character_,
    annotation_source_sha256 = NA_character_,
    consequence_label = "consequence unknown",
    header = paste0(
      locus %||% "unknown locus",
      " | association unavailable (", reason, ") | consequence unknown"
    )
  )
}

association_extract_doc <- function(doc, locus_id, path, sha256,
                                    source_kind = "dossier") {
  if (!is.list(doc)) {
    return(association_fields_na(locus_id, "dossier not parseable"))
  }
  loc <- doc$locus %||% list()
  assoc <- doc$associations
  a <- list()
  if (is.list(assoc) && length(assoc)) {
    idx <- 1L
    if (length(assoc) > 1L) {
      loc_snp <- association_scalar_chr(loc$index_snp)
      hit <- which(vapply(assoc, function(x) {
        identical(association_scalar_chr(x$index_snp), loc_snp)
      }, logical(1)))
      if (length(hit)) idx <- hit[[1L]]
    }
    a <- assoc[[idx]]
  }
  le <- doc$locus_evidence %||% list()
  num_first <- function(key) {
    v <- association_scalar_num(a[[key]])
    if (is.na(v)) v <- association_scalar_num(le[[key]])
    v
  }
  trait <- association_scalar_chr(a$trait) %||% association_scalar_chr(loc$trait)
  if (is.na(trait)) trait <- association_scalar_chr(loc$trait)
  ann <- association_extract_annotation(doc$annotations, loc)
  out <- list(
    found = TRUE,
    locus = locus_id %||% association_scalar_chr(loc$locus_id),
    reason = NA_character_,
    trait = trait,
    trait_label = association_scalar_chr(loc$trait_label),
    effect = num_first("effect"),
    se = num_first("se"),
    z = num_first("z"),
    maf = num_first("maf"),
    p = num_first("p"),
    q = num_first("q"),
    ci_low = num_first("ci_low"),
    ci_high = num_first("ci_high"),
    tier = association_scalar_chr(a$tier) %||% association_scalar_chr(le$tier),
    direction_consistent = if (is.null(a$direction_consistent)) {
      NA
    } else {
      as.logical(a$direction_consistent[[1L]])
    },
    index_snp = association_scalar_chr(a$index_snp) %||%
      association_scalar_chr(loc$index_snp),
    association_source = association_scalar_chr(a$source),
    association_source_version = association_scalar_chr(a$source_version),
    dossier_path = path,
    dossier_sha256 = sha256,
    dossier_schema = association_scalar_chr(doc$schema),
    dossier_source = source_kind
  )
  for (nm in names(ann)) out[[nm]] <- ann[[nm]]
  out$header <- association_header_text(out)
  out
}

association_dossier_dirs <- function(dossier_dir = NULL) {
  dirs <- character()
  if (!is.null(dossier_dir) && nzchar(dossier_dir)) {
    dirs <- c(dirs, dossier_dir)
  }
  env <- Sys.getenv("TIDYMARKERS_SOY_DOSSIERS", "")
  if (nzchar(env)) dirs <- c(dirs, env)
  root_gwas <- Sys.getenv("TIDYMARKERS_SOY_ANNOTATION_ROOT", "/root/development/GWASILIY")
  dirs <- c(
    dirs,
    Sys.getenv(
      "TIDYMARKERS_DOSSIER_V2_DIR",
      "/root/development/Merovingen/data/dossiers/gwas/soya-field-2026-12-01"
    ),
    file.path(root_gwas, "results/handoff/marker-crate/run/exports/tidymarkers/dossiers")
  )
  unique(dirs[nzchar(dirs)])
}

association_read_file <- function(path, locus_id, source_kind) {
  doc <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) NULL
  )
  if (!is.list(doc)) {
    return(association_fields_na(locus_id, "dossier not parseable"))
  }
  id <- association_scalar_chr(doc$locus$locus_id)
  if (!is.na(id) && !identical(id, locus_id)) {
    aliases <- association_chr_vec(doc$locus$locus_id_aliases)
    if (!locus_id %in% aliases) {
      return(association_fields_na(locus_id, "dossier locus mismatch"))
    }
  }
  association_extract_doc(
    doc, locus_id, as.character(fs::path_abs(path)), hash_file(path),
    source_kind
  )
}

association_lookup <- function(locus_id, dossier_dir = NULL) {
  locus_id <- as.character(locus_id)[[1L]]
  slug <- paste0(gsub(":", "-", locus_id, fixed = TRUE), ".json")
  dirs <- association_dossier_dirs(dossier_dir)
  for (i in seq_along(dirs)) {
    dir <- dirs[[i]]
    if (!handoff_dir_exists(dir)) next
    path <- file.path(dir, slug)
    if (handoff_path_exists(path)) {
      kind <- if (grepl("Merovingen", dir, fixed = TRUE)) {
        "merovingen_dossier_v2"
      } else {
        "handoff_dossier_v1"
      }
      return(association_read_file(path, locus_id, kind))
    }
  }
  # a shared alias may only exist under its all: file in a partial directory;
  # accept that file only when its own alias list names this exact locus.
  alt_id <- if (startsWith(locus_id, "shared:")) {
    sub("^shared:", "all:", locus_id, fixed = TRUE)
  } else if (startsWith(locus_id, "all:")) {
    sub("^all:", "shared:", locus_id, fixed = TRUE)
  } else {
    NA_character_
  }
  if (!is.na(alt_id)) {
    alt_slug <- paste0(gsub(":", "-", alt_id, fixed = TRUE), ".json")
    for (i in seq_along(dirs)) {
      dir <- dirs[[i]]
      if (!handoff_dir_exists(dir)) next
      path <- file.path(dir, alt_slug)
      if (!handoff_path_exists(path)) next
      doc <- tryCatch(
        jsonlite::fromJSON(path, simplifyVector = FALSE),
        error = function(e) NULL
      )
      if (!is.list(doc)) next
      aliases <- association_chr_vec(doc$locus$locus_id_aliases)
      id <- association_scalar_chr(doc$locus$locus_id)
      if (locus_id %in% aliases || identical(id, locus_id)) {
        kind <- if (grepl("Merovingen", dir, fixed = TRUE)) {
          "merovingen_dossier_v2"
        } else {
          "handoff_dossier_v1"
        }
        return(association_extract_doc(
          doc, locus_id, as.character(fs::path_abs(path)), hash_file(path), kind
        ))
      }
    }
  }
  association_fields_na(locus_id, "dossier not found")
}

handoff_attach_association <- function(marker, assoc = NULL) {
  if (is.null(marker)) {
    return(marker)
  }
  if (is.null(assoc)) {
    assoc <- association_fields_na(
      marker$locus_id %||% marker$label %||% NA_character_,
      "association not supplied"
    )
  }
  marker$association <- assoc
  marker$association_header <- association_scalar_chr(assoc$header)
  marker
}

marker_association <- function(marker) {
  if (is.null(marker)) {
    return(NULL)
  }
  a <- if ("association" %in% names(marker)) marker[["association"]] else NULL
  if (!is.null(a)) {
    return(a)
  }
  assay <- if ("assay" %in% names(marker)) marker[["assay"]] else NULL
  if (!is.null(assay) && "association" %in% names(assay)) {
    return(assay[["association"]])
  }
  NULL
}

marker_association_header <- function(marker) {
  assoc <- marker_association(marker)
  if (is.null(assoc)) {
    return(NULL)
  }
  declared <- if ("association_header" %in% names(marker)) {
    marker[["association_header"]]
  } else {
    NULL
  }
  h <- association_scalar_chr(declared) %||%
    association_scalar_chr(assoc$header) %||%
    association_header_text(assoc)
  if (is.na(h)) NULL else h
}

association_output_fields <- function(assoc) {
  if (is.null(assoc)) {
    assoc <- association_fields_na(NA_character_, "association not supplied")
  }
  list(
    association_status = if (isTRUE(assoc$found)) "found" else "missing",
    association_trait = association_scalar_chr(assoc$trait),
    association_trait_label = association_scalar_chr(assoc$trait_label),
    effect = association_scalar_num(assoc$effect),
    se = association_scalar_num(assoc$se),
    z = association_scalar_num(assoc$z),
    association_maf = association_scalar_num(assoc$maf),
    p = association_scalar_num(assoc$p),
    q = association_scalar_num(assoc$q),
    ci_low = association_scalar_num(assoc$ci_low),
    ci_high = association_scalar_num(assoc$ci_high),
    tier = association_scalar_chr(assoc$tier),
    direction_consistent = if (length(assoc$direction_consistent)) {
      as.logical(assoc$direction_consistent[[1L]])
    } else {
      NA
    },
    association_index_snp = association_scalar_chr(assoc$index_snp),
    association_source = association_scalar_chr(assoc$association_source),
    association_source_version = association_scalar_chr(assoc$association_source_version),
    dossier_path = association_scalar_chr(assoc$dossier_path),
    dossier_sha256 = association_scalar_chr(assoc$dossier_sha256),
    dossier_schema = association_scalar_chr(assoc$dossier_schema),
    dossier_source = association_scalar_chr(assoc$dossier_source),
    feature_class = association_scalar_chr(assoc$feature_class),
    protein_effect = association_scalar_chr(assoc$protein_effect),
    protein_effect_status = association_scalar_chr(assoc$protein_effect_status),
    protein_effect_consequence = association_scalar_chr(assoc$protein_effect_consequence),
    protein_effect_ref_aa = association_scalar_chr(assoc$protein_effect_ref_aa),
    protein_effect_alt_aa = association_scalar_chr(assoc$protein_effect_alt_aa),
    protein_effect_ref_codon = association_scalar_chr(assoc$protein_effect_ref_codon),
    protein_effect_alt_codon = association_scalar_chr(assoc$protein_effect_alt_codon),
    protein_effect_codon_index = association_scalar_int(assoc$protein_effect_codon_index),
    protein_effect_gene = association_scalar_chr(assoc$protein_effect_gene),
    splice_region = if (length(assoc$splice_region)) {
      as.logical(assoc$splice_region[[1L]])
    } else {
      NA
    },
    variant_class = association_scalar_chr(assoc$variant_class),
    annotation_feature_genes = association_scalar_chr(assoc$feature_genes),
    overlapping_genes = association_scalar_chr(assoc$overlapping_genes),
    nearest_gene = association_scalar_chr(assoc$nearest_gene),
    nearest_gene_distance_bp = association_scalar_int(assoc$nearest_gene_distance_bp),
    annotation_gene = association_scalar_chr(assoc$annotation_gene),
    annotation_gene_label = association_scalar_chr(assoc$annotation_gene_label),
    annotation_source = association_scalar_chr(assoc$annotation_source),
    annotation_source_version = association_scalar_chr(assoc$annotation_source_version),
    annotation_source_sha256 = association_scalar_chr(assoc$annotation_source_sha256),
    consequence_label = association_scalar_chr(assoc$consequence_label),
    association_header = association_scalar_chr(assoc$header)
  )
}

handoff_dossier_association <- function(dossiers, locus) {
  if (is.data.frame(dossiers) && "association" %in% names(dossiers)) {
    at <- match(locus, dossiers$locus)
    if (!is.na(at)) {
      a <- dossiers$association[[at]]
      if (!is.null(a)) {
        return(a)
      }
    }
  }
  association_fields_na(as.character(locus), "dossier association missing")
}
