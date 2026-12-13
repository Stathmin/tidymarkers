h_oligo <- function(n = 20L, base = "ACGT") {
  paste(rep(strsplit(base, "")[[1L]], length.out = n), collapse = "")
}

h_complement <- function(base) {
  chartr("ACGT", "TGCA", base)
}

h_candidate <- function(scheme) {
  snp <- tibble::tibble(chrom = "Chr1", pos = 500L, ref = "A", alt = "G")
  window <- marker_amplicon_window(marker_scheme(scheme)$family)
  product <- as.integer(floor(mean(window)))
  start <- snp$pos - product %/% 2L
  amp <- tibble::tibble(start = start, end = start + product - 1L, product = product)
  p <- c(
    forward = h_oligo(20L, "ACGT"),
    reverse = h_oligo(20L, "TGCA")
  )
  m <- list(scheme = scheme, snp = snp, amplicon = amp, primers = as.list(p))
  m$selection <- list(relaxed = character(0), violated = character(0))

  if (scheme %in% c("kasp", "asq")) {
    offset <- if (identical(scheme, "asq")) 1L else 0L
    as_ref <- paste0(h_oligo(19L, "ACGT"), snp$ref)
    as_alt <- paste0(h_oligo(19L, "ACGT"), snp$alt)
    if (offset == 1L) {
      as_ref <- paste0(substr(as_ref, 1L, 19L), snp$ref, "C")
      as_alt <- paste0(substr(as_alt, 1L, 19L), snp$alt, "C")
    }
    m$template <- list(
      snp_i = snp$pos,
      seq = paste0(h_oligo(snp$pos - 1L, "ACGT"), snp$ref, "C", h_oligo(60L, "ACGT"))
    )
    m$as_variant_offset <- offset
    m$assay <- tibble::tibble(
      as_ref = as_ref, as_alt = as_alt, com = h_oligo(20L, "TGCA"),
      strand = "+", as_len = 20L, amplicon = product,
      as_n_3p = 0L,
      as_start = snp$pos - 19L, as_end = snp$pos,
      as_alt_start = snp$pos - 19L, as_alt_end = snp$pos,
      com_start = snp$pos + 21L, com_end = snp$pos + 40L
    )
    m$thermo <- tibble::tibble(
      name = c("AS_ref", "AS_alt", "COM"), tm = c(60, 60, 60)
    )
  }
  if (identical(scheme, "caps")) {
    m$enzyme <- "EcoRI"
    m$dcaps <- FALSE
    m$site <- tibble::tibble(start = snp$pos - 5L, end = snp$pos + 1L, enzyme = "EcoRI")
    m$fragments_ref <- c(200L, 300L)
    m$fragments_alt <- c(220L, 280L)
    m$gap <- 20L
    m$primers <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L
    )
  }
  if (identical(scheme, "arms")) {
    m$outer <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L, product = product
    )
    m$inner <- list(
      ref = list(
        primer = paste0(h_oligo(19L, "ACGT"), snp$ref),
        start = snp$pos - 19L, end = snp$pos, strand = "+"
      ),
      alt = list(
        primer = paste0(h_oligo(19L, "ACGT"), h_complement(snp$alt)),
        start = snp$pos + 1L, end = snp$pos + 20L, strand = "-"
      )
    )
    m$bands <- tibble::tibble(
      band = c("control", "REF", "ALT"), size = c(product, 200L, 180L)
    )
    m$amplicon <- tibble::tibble(start = start, end = start + product - 1L)
  }
  if (identical(scheme, "hrm")) {
    m$primers <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L, product = product
    )
    m$amplicon <- tibble::tibble(start = start, end = start + product - 1L)
  }
  if (identical(scheme, "castpcr")) {
    m$primers <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      as_primer = paste0(h_oligo(19L, "ACGT"), snp$alt),
      as_role = "forward", start = start, end = start + product - 1L
    )
    m$blocker <- list(sequence = paste0(h_oligo(19L, "ACGT"), snp$ref), allele = "WT")
    m$probe <- list(sequence = h_oligo(20L, "ACGT"))
  }
  if (identical(scheme, "crispr")) {
    m$guide <- h_oligo(20L, "ACGT")
    m$pam <- "TGG"
    m$pfs <- "G"
    m$off_target <- 0L
    m$amplicon <- list(
      forward = p[["forward"]], reverse = p[["reverse"]], product = product,
      start = start, end = start + product - 1L
    )
  }
  if (scheme %in% c("dpcr", "taqman")) {
    probes <- tibble::tibble(
      allele = c("REF", "ALT"),
      probe = c(h_oligo(20L, "ACGT"), h_oligo(20L, "ACGT")),
      start = c(snp$pos - 9L, snp$pos - 9L),
      end = c(snp$pos + 10L, snp$pos + 10L)
    )
    m$probes <- probes
    m$primers <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L, product = product,
      tm_f = 60, tm_r = 60
    )
  }
  if (identical(scheme, "indel_size")) {
    m$primers <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L
    )
    m$gap <- 10L
    m$amplicon <- tibble::tibble(
      start = start, end = start + product - 1L,
      ref_size = product, alt_size = product + 10L
    )
  }
  if (identical(scheme, "lamp")) {
    m$primers <- list(
      F3 = h_oligo(20L), B3 = h_oligo(20L), FIP = h_oligo(40L),
      BIP = h_oligo(40L), LF = h_oligo(20L), LB = h_oligo(20L)
    )
    m$lamp_arms <- list(
      FIP = list(arm5 = c(10L, 29L), arm3 = c(40L, 59L)),
      BIP = list(arm5 = c(90L, 109L), arm3 = c(60L, 79L))
    )
    m$geometry <- list(ok = TRUE, checks = c(f2_b2_distance = TRUE, loop_length = TRUE))
    m$compatibility <- tibble::tibble(kind = "cross", pass = TRUE)
  }
  if (identical(scheme, "rpa")) {
    m$primers <- list(
      forward = h_oligo(32L), reverse = h_oligo(32L),
      start = start, end = start + product - 1L
    )
  }
  if (identical(scheme, "sanger")) {
    m$primers <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L
    )
    m$seq_primers <- list(usable = c(forward = TRUE, reverse = TRUE))
  }
  if (identical(scheme, "snapshot")) {
    m$amplification <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L, product = product
    )
    m$extension <- list(
      primer = h_oligo(20L), strand = "+",
      start = snp$pos - 20L, end = snp$pos - 1L
    )
  }
  if (identical(scheme, "ssr")) {
    m$primers <- list(
      forward = p[["forward"]], reverse = p[["reverse"]],
      start = start, end = start + product - 1L, product = product
    )
    m[["repeat"]] <- tibble::tibble(
      start = snp$pos - 10L, end = snp$pos + 9L,
      unit = 2L, copies = 8L, unit_seq = "AC"
    )
  }
  if (identical(scheme, "duplex")) {
    a1 <- list(
      snp = snp, primers = as.list(p),
      amplicon = tibble::tibble(start = start, end = start + product - 1L, product = product)
    )
    a2 <- list(
      snp = snp, primers = as.list(p),
      amplicon = tibble::tibble(
        start = start, end = start + product - 6L, product = product - 5L
      )
    )
    m$assays <- list(a1, a2)
    m$readout <- c("FAM", "HEX")
    m$compatibility <- tibble::tibble(kind = "cross", pass = TRUE)
    m$amplicon <- NULL
  }
  class(m) <- if (scheme %in% c("kasp", "asq")) {
    c("marker_assay", "marker")
  } else {
    c(paste0("marker_", scheme), "marker")
  }
  list(marker = m, primers = unname(p))
}

h_breaker <- function(name, cand) {
  m <- cand$marker
  mutate <- function(x) list(marker = x, primers = cand$primers)
  switch(name,
    dna_alphabet = {
      cand$primers[[1L]] <- paste0(cand$primers[[1L]], "N")
      cand
    },
    primer_length = {
      cand$primers[[1L]] <- "ACGT"
      cand
    },
    target_in_amplicon = {
      if (!is.null(m$assays)) {
        m$assays <- lapply(m$assays, function(a) {
          a$snp$pos <- a$snp$pos + 1e6L
          a
        })
      } else {
        m$snp$pos <- m$snp$pos + 1e6L
      }
      mutate(m)
    },
    amplicon_window = {
      m$amplicon$product <- 1e6L
      m$amplicon$end <- 1e6L
      m$assay$amplicon <- 1e6L
      m$primers$product <- 1e6L
      m$amplification$product <- 1e6L
      if (!is.null(m$assays)) {
        m$assays <- lapply(m$assays, function(a) {
          a$amplicon$product <- 1e6L
          a$amplicon$end <- 1e6L
          a
        })
      }
      mutate(m)
    },
    kasp_3p_allele = {
      m$assay$as_ref <- sub("A$", "C", m$assay$as_ref)
      mutate(m)
    },
    kasp_snp_offset = {
      m$as_variant_offset <- 1L
      mutate(m)
    },
    kasp_3p_window = {
      m$assay$as_n_3p <- 1L
      mutate(m)
    },
    kasp_tm_competition = {
      m$thermo$tm <- c(60, 70, 60)
      mutate(m)
    },
    asq_allele_base = {
      s <- m$assay$as_ref
      substr(s, nchar(s) - 1L, nchar(s) - 1L) <- "C"
      m$assay$as_ref <- s
      mutate(m)
    },
    asq_extension_base = {
      m$template$seq <- gsub("C", "T", m$template$seq, fixed = TRUE)
      mutate(m)
    },
    caps_site = {
      m$enzyme <- NULL
      m$site <- NULL
      mutate(m)
    },
    caps_site_count = {
      m$site <- tibble::tibble(start = c(400L, 420L), end = c(420L, 440L), enzyme = "EcoRI")
      mutate(m)
    },
    caps_fragment_delta = {
      m$gap <- 1L
      mutate(m)
    },
    caps_primer_clean = {
      m$site <- tibble::tibble(start = m$primers$start, end = m$primers$start + 5L, enzyme = "EcoRI")
      mutate(m)
    },
    arms_opposite_strands = {
      m$inner$alt$strand <- "+"
      mutate(m)
    },
    arms_inner_3p = {
      m$inner$alt$primer <- sub("C$", "A", m$inner$alt$primer)
      mutate(m)
    },
    arms_band_delta = {
      m$bands$size <- c(300L, 200L, 199L)
      mutate(m)
    },
    arms_outer_flanks = {
      m$outer$start <- m$inner$ref$start + 5L
      mutate(m)
    },
    hrm_amplicon_melt = {
      m$amplicon$end <- 1e6L
      m$primers$product <- 1e6L
      mutate(m)
    },
    hrm_dtm = {
      m$snp$ref <- "C"
      m$snp$alt <- "G"
      mutate(m)
    },
    castpcr_mutant_3p = {
      m$primers$as_primer <- sub("G$", "A", m$primers$as_primer)
      mutate(m)
    },
    castpcr_blocker_wt = {
      m$blocker$allele <- "ALT"
      mutate(m)
    },
    crispr_pam = {
      m$pam <- NA_character_
      m$pfs <- NA_character_
      mutate(m)
    },
    crispr_polyt = {
      m$guide <- paste0(h_oligo(16L), "TTTT")
      mutate(m)
    },
    crispr_seed_offtarget = {
      m$off_target <- 1L
      mutate(m)
    },
    dpcr_probe_overlap = {
      m$probes$start <- c(1L, 1L)
      m$probes$end <- c(2L, 2L)
      mutate(m)
    },
    dpcr_probe_5p_g = {
      m$probes$probe <- paste0("G", substr(m$probes$probe, 2L, nchar(m$probes$probe)))
      mutate(m)
    },
    dpcr_probe_g_run = {
      m$probes$probe <- paste0("ACGTGGGGGACGT", "ACGTACGT")
      mutate(m)
    },
    taqman_probe_overlap = {
      m$probes$start <- c(1L, 1L)
      m$probes$end <- c(2L, 2L)
      mutate(m)
    },
    taqman_probe_5p_g = {
      m$probes$probe <- paste0("G", substr(m$probes$probe, 2L, nchar(m$probes$probe)))
      mutate(m)
    },
    taqman_probe_g_run = {
      m$probes$probe <- paste0("ACGTGGGGGACGT", "ACGTACGT")
      mutate(m)
    },
    indel_delta = {
      m$gap <- 1L
      mutate(m)
    },
    indel_unique_flanks = {
      m$selection$violated <- "gate_indel_size_unique"
      mutate(m)
    },
    indel_product_ceiling = {
      m$amplicon$product <- 1e6L
      m$amplicon$end <- 1e6L
      mutate(m)
    },
    lamp_regions = {
      m$primers$BIP <- NULL
      mutate(m)
    },
    lamp_distances = {
      m$geometry$ok <- FALSE
      mutate(m)
    },
    lamp_cross_dimer = {
      m$compatibility$pass <- FALSE
      mutate(m)
    },
    rpa_length = {
      m$primers$forward <- h_oligo(20L)
      mutate(m)
    },
    rpa_homopolymer = {
      m$primers$forward <- paste0("AAAAAAAAAAAAAAAA", h_oligo(16L))
      mutate(m)
    },
    sanger_read_distance = {
      m$seq_primers$usable <- c(forward = FALSE, reverse = TRUE)
      mutate(m)
    },
    sanger_unique_site = {
      m$selection$violated <- "gate_sanger_unique"
      mutate(m)
    },
    snapshot_adjacent = {
      m$extension$end <- m$snp$pos - 2L
      mutate(m)
    },
    ssr_motif = {
      m[["repeat"]]$copies <- 1L
      mutate(m)
    },
    ssr_unique_flanks = {
      m$selection$violated <- "gate_ssr_unique"
      mutate(m)
    },
    ssr_product_detection = {
      m$amplicon$product <- 1e6L
      m$amplicon$end <- 1e6L
      m$primers$product <- 1e6L
      mutate(m)
    },
    duplex_distinct = {
      m$assays[[2L]]$amplicon$product <- m$assays[[1L]]$amplicon$product
      m$readout <- c("FAM", "FAM")
      mutate(m)
    },
    duplex_cross_dimer = {
      m$compatibility$pass <- FALSE
      mutate(m)
    },
    cand
  )
}
