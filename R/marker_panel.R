# =============================================================================
#  marker_panel.R  --  shared panel/crate helpers
# =============================================================================
#  The retired panel orchestrator is gone (ADR 0233); the plan grammar
#  (`marker_plan()` + layers + `marker_solve()`/`marker_crate()`) is the only
#  design entry.  What stays here are the small shared helpers the plan-native
#  crate and solved-report readers use: haplotype normalisation, the target
#  table, dosage/LD helpers and the one-pot grouping.
#
#  The tolerance column is `footprint_dropout`, the frequency-weighted fraction of
#  templates the ALT-primer footprint misses (KASP_LIMITS$footprint_dropout is the
#  acceptance edge).  It is NA when the designer reports no haplotype binding
#  ("not measured"), never 0 as a silent pass.
# =============================================================================

# ---- internals ---------------------------------------------------------------

#' Read and normalise a haplotypes input: CSV path or table, `NULL` for none
#' @keywords internal
#' @noRd
panel_haplotypes <- function(haplotypes) {
  if (is.null(haplotypes)) {
    return(NULL)
  }
  if (is.character(haplotypes) && length(haplotypes) == 1L && !is.na(haplotypes)) {
    haplotypes <- readr::read_csv(haplotypes, show_col_types = FALSE)
  }
  normalise_haplotypes(haplotypes)
}

#' The panel's one-row-per-target table, with the cause chain per failure
#' @keywords internal
#' @noRd
panel_targets <- function(solved) {
  report <- solved$report
  attempts <- solved$attempts
  tibble::tibble(
    target = as.character(unname(report$label)),
    target_id = if ("target_id" %in% names(report)) {
      as.character(unname(report$target_id))
    } else {
      as.character(unname(report$label))
    },
    trap_scope = if ("trap_scope" %in% names(report)) {
      as.character(unname(report$trap_scope))
    } else {
      rep(NA_character_, nrow(report))
    },
    assay = unname(report$marker),
    scheme = unname(report$scheme),
    footprint_dropout = unname(vapply(report$marker, panel_footprint_dropout, numeric(1))),
    # a designed row succeeded, so it has nothing to explain: the chain exists
    # only where the target has no design
    cause = lapply(seq_len(nrow(report)), function(i) {
      panel_causes(attempts, report$label[[i]], report$ok[[i]])
    }),
    ok = unname(report$ok)
  )
}

#' The `"<scheme>: <cause>"` strings of a target that no chemistry designed
#' @keywords internal
#' @noRd
panel_causes <- function(attempts, label, ok) {
  if (isTRUE(ok)) {
    return(character(0))
  }
  at <- attempts[attempts$label == label, , drop = FALSE]
  paste0(at$scheme, ": ", at$cause)
}

#' Frequency-weighted fraction of haplotypes the ALT primer does not bind
#' @keywords internal
#' @noRd
panel_footprint_dropout <- function(marker) {
  hits <- marker$haplotype_hits
  if (is.null(hits) || !nrow(hits) || !"binds" %in% names(hits)) {
    return(NA_real_)
  }
  total <- sum(hits$freq)
  if (!is.finite(total) || total <= 0) {
    return(NA_real_)
  }
  bound <- !is.na(hits$binds) & hits$binds
  1 - sum(hits$freq[bound]) / total
}

#' One field of a designed assay's first primer row, `NA` when it has none
#' @keywords internal
#' @noRd
panel_assay_field <- function(marker, field) {
  a <- marker$assay
  if (is.null(a) || !nrow(a) || !field %in% names(a)) {
    return(NA_real_)
  }
  as.numeric(a[[field]][1L])
}

#' The one-pot estimate for the assays that designed
#' @keywords internal
#' @noRd
panel_one_pot <- function(targets_tbl) {
  designed <- targets_tbl[targets_tbl$ok, , drop = FALSE]
  marker_one_pot(tibble::tibble(
    label = designed$target,
    scheme = designed$scheme,
    tm = vapply(designed$assay, panel_assay_field, numeric(1), field = "com_tm"),
    amplicon = vapply(designed$assay, panel_assay_field, numeric(1), field = "amplicon"),
    # KASP reads both alleles on FAM/HEX; which channel an assay uses is optics,
    # not design, so it stays unassigned and the conservative gap rule applies
    channel = NA_character_
  ))
}

#' Per-haplotype ALT carrier dosage at every target
#'
#' A haplotype with no row at a target carries the reference allele there, so
#' the dosage is one carrier indicator per haplotype (`0`/`1`) rather than a
#' genotype count.  This is the dosage rule ADR 0009 named for the LD stage, and
#' the crate selection reads the same matrix.
#' @keywords internal
#' @noRd
panel_dosage <- function(targets, haplotypes) {
  hap <- unique(haplotypes$haplotype)
  dosage <- vapply(seq_len(nrow(targets)), function(i) {
    t <- targets[i, , drop = FALSE]
    allowed <- c(t$alt, if ("alt2" %in% names(t)) t$alt2[!is.na(t$alt2)] else character(0))
    carriers <- unique(haplotypes$haplotype[
      haplotypes$chrom == t$chrom & haplotypes$pos == t$pos &
        haplotypes$alt %in% allowed
    ])
    as.numeric(hap %in% carriers)
  }, numeric(length(hap)))
  matrix(dosage, nrow = length(hap))
}

#' The two alleles an `index_snp` states
#'
#' Accepts the marker id Merovingen writes for a GWAS lead,
#' `<accession>_<bp>_<REF>_<ALT>`, and returns the alleles only when the stated
#' position is the dossier's position and each allele is one DNA letter.  A
#' malformed or disagreeing id returns `NULL`, so the caller keeps its refusal.
#' @keywords internal
#' @noRd
locus_index_alleles <- function(index_snp, bp) {
  if (is.null(index_snp) || length(index_snp) != 1L || is.na(index_snp) || !nzchar(as.character(index_snp))) {
    return(NULL)
  }
  parts <- strsplit(as.character(index_snp), "_", fixed = TRUE)[[1L]]
  if (length(parts) < 4L) {
    return(NULL)
  }
  n <- length(parts)
  pos <- suppressWarnings(as.integer(parts[[n - 2L]]))
  ref <- toupper(parts[[n - 1L]])
  alt <- toupper(parts[[n]])
  if (is.na(pos) || bad_position(bp) || pos != as.integer(bp)) {
    return(NULL)
  }
  if (!grepl("^[ACGTN]$", ref) || !grepl("^[ACGTN]$", alt) || identical(ref, alt)) {
    return(NULL)
  }
  list(ref = ref, alt = alt)
}
