# =============================================================================
#  marker_locus_crate.R  --  a GWAS locus dossier, designed and packed (J3)
# =============================================================================
#  A locus dossier says where a trait association sits and which alleles it has;
#  it does not say whether a marker can be built there.  This file is the glue
#  between the two: it reads Merovingen's `gwas-locus-dossier-v1`, checks the
#  alleles against the genome, runs the panel (LD, haplotype contract, design,
#  one-pot multiplex), grades the designs against a `genome_index`, and packs
#  the whole chain as an RO-Crate whose metadata names the dossier it came from.
#
#  Two rules this file keeps deliberately:
#    * a locus without alleles is an address, not a variant: the crate refuses
#      it instead of inventing a ref/alt pair;
#    * the crate is a superset of the artefact crate, never a replacement - the
#      artefact's own metadata is kept, and the locus entities are added beside
#      it with their hashes, so `marker_import_rocrate()` still reads the run.
#
#  Determinism: every text file is written from `created`, the dossier bytes and
#  the design; no timestamp or temp path enters the crate.  Two runs with the
#  same inputs therefore hash identically.
# =============================================================================

LOCUS_CRATE_SCHEMA <- "tidymarkers/locus-crate@1"
LOCUS_DOSSIER_SCHEMA <- "gwas-locus-dossier-v1"
# The proxy bar.  A linked target may stand in for a lead only when the two are
# in strong LD; r2 >= 0.8 is the published tag-SNP substitution bar (Carlson et
# al. 2004, Am J Hum Genet 74:106, <https://doi.org/10.1086/381000>), and the
# soybean worked panel's own proxy sits at r2 = 0.989.
LOCUS_LINKAGE_FLOOR <- 0.8

#' Files behind a dossier argument
#' @keywords internal
#' @noRd
locus_dossier_paths <- function(path) {
  if (!is.character(path) || !length(path) || anyNA(path)) {
    abort_msg("`dossier` must be dossier JSON files, a directory of them, or a `locus_dossiers`.")
  }
  paths <- unlist(lapply(path, function(p) {
    if (fs::is_dir(p)) list.files(p, pattern = "\\.json$", full.names = TRUE) else p
  }), use.names = FALSE)
  paths <- unique(as.character(paths))
  missing <- paths[!fs::file_exists(paths)]
  if (length(missing)) {
    abort_msg("No locus dossier at {.path {missing}}.")
  }
  if (!length(paths)) {
    abort_msg("`dossier` names a directory with no `.json` dossier in it.")
  }
  sort(paths)
}

#' One dossier, validated against the contract
#' @keywords internal
#' @noRd
locus_dossier_read <- function(path) {
  doc <- read_json_record(path)
  schema <- as.character(doc$schema %||% NA_character_)
  if (!identical(schema, LOCUS_DOSSIER_SCHEMA)) {
    abort_msg(
      "{.path {path}} is not a {.val {LOCUS_DOSSIER_SCHEMA}} dossier.",
      x = "It declares schema {.val {schema}}.",
      i = "See Merovingen ADR-0152 for the contract."
    )
  }
  locus <- doc$locus %||% list()
  needed <- c("locus_id", "trait", "chrom", "bp", "genome_build", "species_taxid", "crop_key")
  absent <- needed[!vapply(needed, function(k) length(locus[[k]]) == 1L && !is.na(locus[[k]]), logical(1))]
  if (length(absent)) {
    abort_msg(
      "The dossier at {.path {path}} has no {.field {absent}}.",
      i = "A locus identity is operator-supplied; the crate does not infer it."
    )
  }
  # A blank statement is not a statement (ADR 0121): `"chrom": ""` passes the
  # presence test and would then be reported as a disagreement with the
  # association, or reach the genome lookup as an unnamed contig.
  if (!nzchar(trimws(as.character(locus$chrom)))) {
    abort_msg(
      "The dossier at {.path {path}} has no chromosome name in {.field locus.chrom}.",
      i = "A locus identity is operator-supplied; the crate does not infer it."
    )
  }
  assoc <- doc$associations %||% list()
  if (!length(assoc)) {
    abort_msg(
      "The dossier at {.path {path}} carries no association, so it names no allele.",
      i = "A locus without ref/alt is an address, not a variant."
    )
  }
  first <- assoc[[1L]]
  blank <- vapply(c("ref", "alt"), function(field) {
    !length(first[[field]]) || is.na(first[[field]]) || !nzchar(as.character(first[[field]]))
  }, logical(1))
  if (any(blank)) {
    # Merovingen's GWAS writer states the allele only inside `index_snp`
    # (`<accession>_<bp>_<REF>_<ALT>`).  That is a statement, not a guess, but
    # it is read only when the position agrees and both bases are one DNA
    # letter; anything else still aborts below.
    encoded <- locus_index_alleles(
      first$index_snp %||% locus$index_snp,
      first$bp %||% locus$bp
    )
    if (is.null(encoded)) {
      field <- names(blank)[blank][[1L]]
      abort_msg(
        "The association in {.path {path}} has no {.field {field}} allele.",
        i = "Add the allele to the dossier, or name it in `index_snp`; the crate refuses to invent one."
      )
    }
    for (field in c("ref", "alt")) {
      if (!blank[[field]] && !identical(toupper(as.character(first[[field]])), encoded[[field]])) {
        abort_msg(
          "The association in {.path {path}} disagrees with its {.field index_snp} about the {.field {field}} allele.",
          x = "{.field {field}} = {.val {first[[field]]}}, index_snp = {.val {first$index_snp}}."
        )
      }
      first[[field]] <- encoded[[field]]
    }
    doc$associations[[1L]] <- first
  }
  doc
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

#' The assembly window a dossier's coordinates are stated in
#'
#' A dossier extracted into a window (as the soybean fixture is) carries the
#' assembly span in `provenance.window`.  That block is the only statement that
#' turns a window coordinate back into an assembly address, so it is judged
#' before it is used: a half-stated or reversed window would convert every
#' position by an amount nobody recorded.
#' @keywords internal
#' @noRd
locus_window <- function(doc, path) {
  win <- doc$provenance$window
  if (is.null(win) || !length(win)) {
    return(NULL)
  }
  needed <- c("chrom", "assembly_start", "assembly_end")
  absent <- needed[!vapply(needed, function(k) length(win[[k]]) == 1L && !is.na(win[[k]]), logical(1))]
  if (length(absent)) {
    abort_msg(
      "The dossier at {.path {path}} has a window without {.field {absent}}.",
      i = "A window states the chromosome and both assembly bounds, or no window."
    )
  }
  if (bad_position(win$assembly_start) || bad_position(win$assembly_end)) {
    abort_msg(
      "The dossier at {.path {path}} has a window bound that is not a positive whole number.",
      x = "assembly_start = {.val {as.character(win$assembly_start)}}, \
           assembly_end = {.val {as.character(win$assembly_end)}}."
    )
  }
  start <- as.integer(win$assembly_start)
  end <- as.integer(win$assembly_end)
  if (end < start) {
    abort_msg(
      "The dossier at {.path {path}} has a window that ends before it starts.",
      x = "assembly_start = {.val {start}}, assembly_end = {.val {end}}."
    )
  }
  list(chrom = as.character(win$chrom), start = start, end = end)
}

#' A dossier position in both frames
#'
#' A window-extracted dossier states a position in one of two frames: an
#' assembly address inside `provenance.window`, or a coordinate in the window
#' itself.  The panel designs in the genome it is handed - the window - so an
#' assembly address must be converted before any design, or the assay is built
#' one offset away from the allele and in-silico PCR finds no product at all.
#' @keywords internal
#' @noRd
locus_window_pos <- function(bp, win, path) {
  if (is.null(win)) {
    return(list(pos = bp, pos_assembly = bp))
  }
  span <- win$end - win$start + 1L
  if (bp >= win$start && bp <= win$end) {
    return(list(pos = bp - win$start + 1L, pos_assembly = bp))
  }
  if (bp > span) {
    abort_msg(
      "The dossier at {.path {path}} names a position outside its own window.",
      x = "bp = {.val {bp}}, window = {.val {win$start}}-{.val {win$end}} ({.val {span}} bp).",
      i = "A position is either an assembly address inside the window or a window coordinate."
    )
  }
  list(pos = bp, pos_assembly = bp + win$start - 1L)
}

#' One row per dossier locus
#' @keywords internal
#' @noRd
locus_dossier_locus <- function(doc, path) {
  locus <- doc$locus
  assoc <- doc$associations[[1L]]
  # `as.integer(25001.5)` is 25001: a fractional dossier position would design
  # at a base the record does not name, and the disagreement check below would
  # compare two truncations.  Judge the recorded value before either cast
  # (ADR 0068, 0110).
  bp_raw <- locus$bp
  abd_raw <- assoc$bp
  if (bad_position(bp_raw) || (!is.null(abd_raw) && bad_position(abd_raw))) {
    abort_msg(
      "The dossier at {.path {path}} has a locus position that is not a positive whole number.",
      x = "locus.bp = {.val {as.character(bp_raw)}}, associations[[1]]$bp = {.val {as.character(abd_raw %||% NA)}}."
    )
  }
  bp <- as.integer(bp_raw)
  abd <- if (is.null(abd_raw)) NA_integer_ else as.integer(abd_raw)
  # The record states the chromosome twice as well; only the first statement
  # reaches the genome lookup, so a disagreement would design at the locus
  # chromosome with the association's alleles (ADR 0112).  `Chr6` and `6` are
  # the same name; anything else must match.  The comparison uses the package
  # normaliser, so `chromosome6` and the mitochondrial aliases agree too
  # (ADR 0113: one chromosome rule, one implementation).
  chrom_key <- function(x) ath_chrom(trimws(as.character(x)))
  a_chrom <- assoc$chrom
  if (!is.null(a_chrom) && !identical(chrom_key(locus$chrom), chrom_key(a_chrom))) {
    abort_msg(
      "The dossier at {.path {path}} disagrees with itself about the locus chromosome.",
      x = "locus.chrom = {.val {as.character(locus$chrom)}}, associations[[1]]$chrom = {.val {as.character(a_chrom)}}."
    )
  }
  if (!is.na(abd) && abd != bp) {
    abort_msg(
      "The dossier at {.path {path}} disagrees with itself about the locus position.",
      x = "locus.bp = {.val {bp}}, associations[[1]]$bp = {.val {abd}}."
    )
  }
  win <- locus_window(doc, path)
  if (!is.null(win) && !identical(chrom_key(win$chrom), chrom_key(locus$chrom))) {
    abort_msg(
      "The dossier at {.path {path}} has its window on a different chromosome.",
      x = "locus.chrom = {.val {as.character(locus$chrom)}}, provenance.window.chrom = {.val {win$chrom}}."
    )
  }
  where <- locus_window_pos(bp, win, path)
  pos <- where$pos
  pos_assembly <- where$pos_assembly
  tibble::tibble(
    label = as.character(locus$locus_id),
    trait = as.character(locus$trait),
    index_snp = as.character(locus$index_snp %||% NA_character_),
    chrom = as.character(locus$chrom),
    pos = pos,
    pos_assembly = pos_assembly,
    window_start = if (is.null(win)) NA_integer_ else win$start,
    ref = toupper(as.character(assoc$ref)),
    alt = toupper(as.character(assoc$alt)),
    build = as.character(locus$genome_build),
    species_taxid = as.character(locus$species_taxid),
    crop_key = as.character(locus$crop_key),
    evidence_ref = as.character(locus$evidence_ref %||% NA_character_),
    dossier = basename(path),
    dossier_sha256 = hash_file(path)
  )
}

#' The linked candidates a dossier offers for one locus
#'
#' A lead that cannot carry an assay can be replaced by a linked target, but
#' only at a stated r2.  A candidate without an `r2` in `[0, 1]`, without both
#' alleles, or on another chromosome is not a substitute: it is dropped from the
#' plan rather than silently treated as unlinked.
#' @keywords internal
#' @noRd
locus_dossier_candidates <- function(doc, path, locus) {
  cand <- doc$candidates
  if (is.null(cand) || !length(cand)) {
    return(NULL)
  }
  win <- locus_window(doc, path)
  rows <- lapply(seq_along(cand), function(k) {
    one <- cand[[k]]
    r2_raw <- one$r2
    r2 <- suppressWarnings(as.numeric(r2_raw %||% NA_real_))
    if (length(r2_raw) != 1L || is.na(r2) || r2 < 0 || r2 > 1) {
      return(NULL)
    }
    for (field in c("ref", "alt")) {
      if (length(one[[field]]) != 1L || is.na(one[[field]]) || !nzchar(as.character(one[[field]]))) {
        return(NULL)
      }
    }
    if (bad_position(one$bp)) {
      return(NULL)
    }
    chrom <- as.character(one$chrom %||% locus$chrom)
    if (!identical(ath_chrom(trimws(chrom)), ath_chrom(trimws(as.character(locus$chrom))))) {
      return(NULL)
    }
    where <- tryCatch(
      locus_window_pos(as.integer(one$bp), win, path),
      error = function(e) NULL
    )
    if (is.null(where)) {
      return(NULL)
    }
    # `tibble()` evaluates in a data mask, so a column named `locus` would hide
    # the dossier argument named `locus`: take the values first
    loc_id <- as.character(locus$locus_id)
    loc_chrom <- as.character(locus$chrom)
    target_id <- as.character(one$index_snp %||% one$candidate_id %||% paste0(loc_id, "#cand", k))
    tibble::tibble(
      locus = loc_id,
      target = target_id,
      chrom = loc_chrom, pos = where$pos, pos_assembly = where$pos_assembly,
      ref = toupper(as.character(one$ref)), alt = toupper(as.character(one$alt)),
      r2 = r2, source = as.character(one$source %||% NA_character_)
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) NULL else do.call(rbind, rows)
}

#' Read the dossiers a crate is built from
#'
#' Reads one or more Merovingen `gwas-locus-dossier-v1` documents (Merovingen
#' ADR-0152) and checks the parts the crate relies on: the schema, one locus
#' identity per document, and at least one association with explicit `ref` and
#' `alt` alleles.  Dossiers that disagree about the genome build or the species
#' are refused, because one crate answers for one build.
#'
#' @param path a dossier JSON file, a directory holding dossiers, or several of
#'   either.
#' @return a `locus_dossiers` list: `loci` (one row per locus), `docs` (the
#'   parsed documents), `paths`, `sha256`, `build` and `species_taxid`.
#' @examples
#' dir <- system.file("extdata", "locus-crate", "soybean", package = "tidymarkers")
#' dossier <- marker_locus_dossier(dir)
#' dossier$loci[, c("label", "chrom", "pos", "ref", "alt")]
#' @family plan
#' @export
marker_locus_dossier <- function(path) {
  if (inherits(path, "locus_dossiers")) {
    return(path)
  }
  paths <- locus_dossier_paths(path)
  docs <- lapply(paths, locus_dossier_read)
  loci <- do.call(rbind, lapply(seq_along(docs), function(i) locus_dossier_locus(docs[[i]], paths[[i]])))
  cand <- lapply(seq_along(docs), function(i) {
    locus_dossier_candidates(docs[[i]], paths[[i]], docs[[i]]$locus)
  })
  cand <- cand[!vapply(cand, is.null, logical(1))]
  cand <- if (length(cand)) do.call(rbind, cand) else NULL
  builds <- unique(loci$build)
  if (length(builds) > 1L) {
    abort_msg(
      "The dossiers span builds {.val {builds}}; a crate answers for one build.",
      i = "Split the input by build and build one crate per build."
    )
  }
  taxa <- unique(loci$species_taxid)
  if (length(taxa) > 1L) {
    abort_msg("The dossiers span species taxids {.val {taxa}}; a crate answers for one genome.")
  }
  key <- paste(loci$chrom, loci$pos, sep = ":")
  dup <- duplicated(key)
  if (any(dup)) {
    abort_msg(
      "Two dossiers name the same locus {.val {unique(key[dup])}}.",
      i = "One locus, one row: deduplicate the dossiers first."
    )
  }
  structure(
    list(
      loci = loci, docs = docs, paths = paths, candidates = cand,
      sha256 = vapply(paths, hash_file, character(1), USE.NAMES = FALSE),
      build = builds, species_taxid = taxa
    ),
    class = "locus_dossiers"
  )
}

#' @export
#' @method print locus_dossiers
#' @family plan
print.locus_dossiers <- function(x, ...) {
  cat(glue::glue(
    "<locus_dossiers> {nrow(x$loci)} locus(es), build {x$build}, ",
    "taxid {x$species_taxid}\n"
  ))
  invisible(x)
}

#' The primer bodies of a designed assay
#'
#' KASP stores tailed primers in `$tails`; other schemes store the pair in
#' `$primers`.  A tail is a non-genomic label, so it is stripped before a genome
#' scan: scanning it would report off-targets that cannot exist.
#' @keywords internal
#' @noRd
locus_assay_bodies <- function(marker) {
  tails <- marker$tails
  if (length(tails) >= 2L && all(c("AS_ref", "COM") %in% names(tails))) {
    strip <- function(x) {
      x <- sub(paste0("^", KASP_TAIL_FAM), "", x)
      sub(paste0("^", KASP_TAIL_HEX), "", x)
    }
    return(c(forward = strip(tails[["AS_ref"]]), reverse = strip(tails[["COM"]])))
  }
  pair <- marker$primers
  if (is.list(pair) && all(c("forward", "reverse") %in% names(pair))) {
    return(c(forward = as.character(pair$forward), reverse = as.character(pair$reverse)))
  }
  NULL
}

#' The in-silico PCR product of a designed pair
#'
#' The designer records which oligo sits upstream (`as_start` against
#' `com_start`); the KASP common primer is stored as a plus-strand match while
#' the allele-specific primer is stored in primer orientation, so the pair is
#' assembled from that geometry rather than guessed by string search.  A wobbled
#' allele-specific primer is expected here: the designer relaxed that gate, so
#' the scan radius is the policy's.
#' @keywords internal
#' @noRd
locus_pair_products <- function(marker, genome, policy) {
  pair <- marker$primers
  if (is.list(pair) && all(c("forward", "reverse") %in% names(pair))) {
    return(in_silico_pcr(
      as.character(pair$forward), as.character(pair$reverse), genome,
      scheme = policy
    ))
  }
  if (is.null(marker$tails) || is.null(marker$assay) || !nrow(marker$assay)) {
    return(NULL)
  }
  row <- marker$assay[which.min(marker$assay$rank), , drop = FALSE]
  common <- sub(paste0("^", KASP_TAIL_FAM), "", marker$tails[["COM"]])
  specific <- sub(paste0("^", KASP_TAIL_FAM), "", marker$tails[["AS_ref"]])
  if (row$as_start < row$com_start) {
    forward <- specific
    reverse <- common
  } else {
    forward <- common
    reverse <- specific
  }
  # a wobbled AS primer is the gate the designer relaxed; the crate records the
  # mismatch in specificity.csv, so the scan's own "use max_mismatch" warning
  # would only repeat it once per locus
  withCallingHandlers(
    in_silico_pcr(forward, reverse, genome, scheme = policy),
    warning = function(w) {
      if (grepl("near-match in-silico PCR", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

#' The specificity policy a panel scheme answers to
#' @keywords internal
#' @noRd
locus_specificity_scheme <- function(scheme) {
  alias <- switch(scheme,
    snp = "kasp",
    asq = "as",
    crispr = "cas12a",
    indel = "pcr",
    ssr = "ssr",
    scheme
  )
  tryCatch(specificity_policy(alias)$scheme, error = function(e) "pcr")
}

#' The discrimination a designed target carries, and its policy band
#'
#' The panel keeps every candidate it scored; the chosen one is the lowest
#' `rank`.  Discrimination is the only continuous claim here, so it is reported
#' with the package's own band ([discrimination_band()]) rather than a bare
#' pass: `low` clears `KASP_LIMITS$discrimination`, `medium` is the documented
#' near-miss margin, and `high` is below both - the lead did not design a
#' usable allele-specific assay.
#' @keywords internal
#' @noRd
locus_discrimination <- function(marker) {
  assay <- marker$assay
  if (is.null(assay) || !nrow(assay)) {
    return(list(value = NA_real_, band = NA_character_))
  }
  row <- assay[which.min(assay$rank), , drop = FALSE]
  disc <- suppressWarnings(as.numeric(row$discrimination[[1L]]))
  list(value = disc, band = as.character(discrimination_band(disc)))
}

#' Scan the designed assays against the genome index and grade each pair
#' @keywords internal
#' @noRd
locus_crate_specificity <- function(panel, genome, index) {
  scan <- list()
  verdict <- list()
  for (i in seq_len(nrow(panel$targets))) {
    marker <- panel$targets$assay[[i]]
    if (is.null(marker)) {
      next
    }
    bodies <- locus_assay_bodies(marker)
    label <- panel$targets$target[[i]]
    if (is.null(bodies)) {
      verdict[[length(verdict) + 1L]] <- tibble::tibble(
        target = label, scheme = panel$targets$scheme[[i]],
        policy = NA_character_, verdict = "unknown", tier = NA_character_,
        n_tolerated = NA_integer_, evidence = "assay exposes no primer bodies"
      )
      next
    }
    hits <- specificity_of(bodies, index)
    hits <- tibble::as_tibble(hits)
    hits$target <- label
    scan[[length(scan) + 1L]] <- hits
    policy <- locus_specificity_scheme(panel$targets$scheme[[i]])
    products <- locus_pair_products(marker, genome, policy)
    if (is.null(products)) {
      verdict[[length(verdict) + 1L]] <- tibble::tibble(
        target = label, scheme = panel$targets$scheme[[i]],
        policy = policy, verdict = "unknown", tier = NA_character_,
        n_tolerated = NA_integer_, evidence = "assay primers do not match the genome"
      )
      next
    }
    v <- specificity_verdict(products, policy, genome = index)
    verdict[[length(verdict) + 1L]] <- tibble::tibble(
      target = label, scheme = panel$targets$scheme[[i]],
      policy = policy, verdict = as.character(v$verdict), tier = as.character(v$tier),
      n_tolerated = as.integer(v$n_tolerated), evidence = "pair scan through genome_index"
    )
  }
  list(
    scan = if (length(scan)) do.call(rbind, scan) else tibble::tibble(),
    verdict = if (length(verdict)) do.call(rbind, verdict) else tibble::tibble()
  )
}

#' Sort a list's keys, recursively, for a canonical JSON document
#' @keywords internal
#' @noRd
locus_canonical <- function(x) {
  if (!is.list(x)) {
    return(x)
  }
  x <- x[order(names(x) %||% character(length(x)))]
  lapply(x, locus_canonical)
}

#' Write one canonical JSON file
#' @keywords internal
#' @noRd
locus_write_json <- function(x, path) {
  declared_path(path)
  writeLines(
    jsonlite::toJSON(
      locus_canonical(x),
      auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA
    ),
    path
  )
  path
}

#' Add the locus entities to the artefact crate's metadata
#'
#' The artefact crate stays the run's record; the dossier files, the
#' specificity tables, the multiplex tables and `provenance.json` are added as
#' further members, hashed from the crate's own copies.  The root entity names
#' the dossiers as what the run was derived from, so the PROV chain is complete.
#' @keywords internal
#' @noRd
locus_crate_metadata <- function(artefact, dir, files, dossiers) {
  graph <- rocrate_graph(artefact, dir)[["@graph"]]
  ids <- vapply(graph, function(e) as.character(e[["@id"]] %||% NA_character_), character(1))
  root <- match("./", ids)
  run <- match("#run", ids)
  entities <- lapply(files, function(f) rocrate_file_entity(dir, f))
  derived <- lapply(dossiers, function(f) list("@id" = f))
  graph[[root]][["hasPart"]] <- c(
    graph[[root]][["hasPart"]],
    lapply(files, function(f) list("@id" = f))
  )
  graph[[root]][[paste0(PROV_NS, "wasDerivedFrom")]] <- derived
  graph[[run]][["result"]] <- c(
    graph[[run]][["result"]],
    lapply(files, function(f) list("@id" = f))
  )
  graph[[run]][[paste0(PROV_NS, "used")]] <- c(
    graph[[run]][[paste0(PROV_NS, "used")]] %||% list(),
    derived
  )
  graph <- c(graph, entities)
  path <- declared_path(fs::path(dir, "ro-crate-metadata.json"))
  writeLines(
    jsonlite::toJSON(
      list("@context" = ROCRATE_CONTEXT, "@graph" = graph),
      auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA
    ),
    path
  )
  invisible(dir)
}

#' The target plan: which row each locus designs, and why
#'
#' One row per dossier locus.  The lead is the default; a locus whose lead
#' failed is replaced by its best linked candidate when that candidate clears
#' [LOCUS_LINKAGE_FLOOR], and the row says so (`source`, `linked_to`,
#' `linkage_r2`, `linkage_source`).  Without a candidate that clears the floor
#' the locus keeps its lead: a weak link is not a substitute.
#' @keywords internal
#' @noRd
locus_claim_plan <- function(doss, failed = NULL, floor = LOCUS_LINKAGE_FLOOR,
                             reasons = NULL) {
  loci <- doss$loci
  cand <- doss$candidates
  n <- nrow(loci)
  # a distance is a cast of two positions, so both sides are guarded once,
  # here, instead of trusting every candidate row the dossier carried
  if (any(bad_position(loci$pos))) {
    abort_msg("A dossier position is not a positive whole base pair, so a claim cannot measure it.")
  }
  if (is.null(failed)) failed <- rep(FALSE, n)
  if (is.null(reasons)) reasons <- rep(NA_character_, n)
  rows <- lapply(seq_len(n), function(i) {
    lead <- tibble::tibble(
      locus = loci$label[[i]], target = loci$label[[i]],
      chrom = loci$chrom[[i]], pos = loci$pos[[i]], pos_assembly = loci$pos_assembly[[i]],
      ref = loci$ref[[i]], alt = loci$alt[[i]],
      source = "lead", linked_to = NA_character_, linked_from = NA_character_,
      linkage_r2 = NA_real_, linkage_source = NA_character_,
      distance_bp = NA_integer_, search_ring_bp = NA_integer_,
      linked_reason = NA_character_
    )
    if (!isTRUE(failed[[i]]) || is.null(cand)) {
      return(lead)
    }
    mine <- cand[cand$locus == loci$label[[i]] & cand$r2 >= floor, , drop = FALSE]
    if (!nrow(mine)) {
      return(lead)
    }
    best <- mine[which.max(mine$r2), , drop = FALSE]
    # the ring is how far the search ever looked for this locus, so a reader can
    # check that the chosen target was inside the area the dossier offered
    at <- cand[cand$locus == loci$label[[i]], , drop = FALSE]
    if (any(bad_position(at$pos)) || any(bad_position(best$pos))) {
      abort_msg("A linked target has no positive whole base-pair position, so a claim cannot measure it.")
    }
    ring <- max(abs(as.integer(at$pos) - as.integer(loci$pos[[i]])))
    distance <- abs(as.integer(best$pos[[1L]]) - as.integer(loci$pos[[i]]))
    reason <- if (is.na(reasons[[i]])) {
      "the lead assay could not be designed on the dossier's own target"
    } else {
      paste0("the lead assay could not be designed: ", reasons[[i]])
    }
    tibble::tibble(
      locus = loci$label[[i]], target = best$target[[1L]],
      chrom = best$chrom[[1L]], pos = best$pos[[1L]], pos_assembly = best$pos_assembly[[1L]],
      ref = best$ref[[1L]], alt = best$alt[[1L]],
      source = "linked", linked_to = loci$label[[i]], linked_from = loci$label[[i]],
      linkage_r2 = best$r2[[1L]], linkage_source = best$source[[1L]],
      distance_bp = distance, search_ring_bp = ring, linked_reason = reason
    )
  })
  do.call(rbind, rows)
}

#' One claim per dossier locus: what was asked for, what was designed
#'
#' The crate's verdict used to live only in its provenance JSON and its
#' specificity tables, where a reader had to join three files to learn whether
#' the marker they asked for is the marker they got.  A claim is that join, one
#' row per locus: the requested target, the designed target, the linkage that
#' justifies the substitution when there was one, and the policy grades.
#' @keywords internal
#' @noRd
locus_claims <- function(plan, panel, spec) {
  n <- nrow(plan)
  verdict <- spec$verdict
  idx <- if (nrow(verdict)) match(plan$target, verdict$target) else rep(NA_integer_, n)
  rows <- lapply(seq_len(n), function(i) {
    marker <- panel$targets$assay[[i]]
    disc <- if (is.null(marker)) {
      list(value = NA_real_, band = NA_character_)
    } else {
      locus_discrimination(marker)
    }
    j <- idx[[i]]
    tibble::tibble(
      locus = plan$locus[[i]],
      requested_target = plan$locus[[i]],
      target = plan$target[[i]],
      target_source = plan$source[[i]],
      linked_to = plan$linked_to[[i]],
      linked_from = plan$linked_from[[i]],
      linkage_r2 = plan$linkage_r2[[i]],
      linkage_source = plan$linkage_source[[i]],
      distance_bp = plan$distance_bp[[i]],
      search_ring_bp = plan$search_ring_bp[[i]],
      linked_reason = plan$linked_reason[[i]],
      chrom = plan$chrom[[i]],
      pos_assembly = plan$pos_assembly[[i]],
      scheme = as.character(panel$targets$scheme[[i]]),
      discrimination = disc$value,
      discrimination_band = disc$band,
      specificity_verdict = if (is.na(j)) NA_character_ else as.character(verdict$verdict[[j]]),
      specificity_tier = if (is.na(j)) NA_character_ else as.character(verdict$tier[[j]]),
      n_tolerated = if (is.na(j)) NA_integer_ else as.integer(verdict$n_tolerated[[j]]),
      status = if (isTRUE(panel$targets$ok[[i]])) "designed" else "not designed"
    )
  })
  do.call(rbind, rows)
}

#' Refuse a claim table that does not hold together
#'
#' A claims table is read by people and by later steps, so it is judged before
#' it is written: one row per locus, a substitution that names its linkage, and
#' a band that is the policy's own grade of the margin beside it.
#' @keywords internal
#' @noRd
locus_claims_validate <- function(claims, doss) {
  fail <- function(...) abort_msg(..., class = "tidymarkers_claims_error")
  if (!nrow(claims)) {
    fail("The claims table is empty.")
  }
  dup <- duplicated(claims$locus)
  if (any(dup)) {
    fail("The claims table names {.val {unique(claims$locus[dup])}} twice.", i = "One locus, one claim.")
  }
  missing <- setdiff(doss$loci$label, claims$locus)
  if (length(missing)) {
    fail("The claims table has no row for {.val {missing}}.")
  }
  bad_source <- setdiff(unique(claims$target_source), c("lead", "linked"))
  if (length(bad_source)) {
    fail("A claim has target_source {.val {bad_source}}.", i = "A claim is either the lead or a linked target.")
  }
  lead <- claims$target_source == "lead"
  if (any(lead) && !all(claims$target[lead] == claims$locus[lead])) {
    fail("A lead claim names a target that is not its own locus.")
  }
  if (any(lead) && any(!is.na(claims$linkage_r2[lead]))) {
    fail("A lead claim carries a linkage.", i = "A link belongs to the substituted target, not the lead.")
  }
  linked <- claims$target_source == "linked"
  if (any(linked)) {
    r2 <- claims$linkage_r2[linked]
    if (anyNA(r2) || any(r2 < 0 | r2 > 1)) {
      fail(
        "A linked claim has no r2 in {.val {c(0, 1)}}.",
        i = "A substitution is justified by a stated linkage, or it is not made."
      )
    }
    if (!all(claims$linked_to[linked] == claims$locus[linked])) {
      fail("A linked claim does not name the lead it replaces.")
    }
    if (!all(claims$linked_from[linked] == claims$locus[linked])) {
      fail("A linked claim does not name the lead it was taken from.")
    }
    if (anyNA(claims$distance_bp[linked]) || any(claims$distance_bp[linked] < 0)) {
      fail(
        "A linked claim has no distance to the lead.",
        i = "A substitution is stated in bp, or it is not made."
      )
    }
    ring <- claims$search_ring_bp[linked]
    dist <- claims$distance_bp[linked]
    if (anyNA(ring) || any(ring < dist)) {
      fail(
        "A linked claim's search ring is missing or smaller than its distance.",
        i = "The ring is how far the dossier searched, so it bounds every link."
      )
    }
    if (anyNA(claims$linked_reason[linked]) || any(!nzchar(claims$linked_reason[linked]))) {
      fail(
        "A linked claim does not say why the lead was not used.",
        i = "A reader must be able to check the reason against the report."
      )
    }
    linked_fields <- c(
      "linked_to", "linked_from", "linkage_r2", "distance_bp", "search_ring_bp",
      "linked_reason"
    )
    lead_rows <- claims[lead, linked_fields, drop = FALSE]
    carried <- vapply(lead_rows, function(col) any(!is.na(col)), logical(1))
    if (any(carried)) {
      fail(
        "A lead claim carries linkage fields {.val {names(carried)[carried]}}.",
        i = "A link belongs to the substituted target, not the lead."
      )
    }
    if (!is.null(doss$candidates) && any(!claims$target[linked] %in% doss$candidates$target)) {
      fail("A linked claim names a target the dossier does not offer.")
    }
  }
  band <- as.character(discrimination_band(claims$discrimination))
  disagree <- which(!(is.na(band) & is.na(claims$discrimination_band)) & band != claims$discrimination_band)
  if (length(disagree)) {
    fail(
      "A claim's discrimination band is not the policy's grade of its margin.",
      x = "row {.val {disagree[[1L]]}}: {.val {claims$discrimination_band[[disagree[[1L]]]]}} \
           vs {.val {band[[disagree[[1L]]]]}}."
    )
  }
  invisible(claims)
}

#' Build a marker crate from GWAS locus dossiers
#'
#' The crate runs the whole chain on real loci: dossier -> allele check against
#' the genome -> `marker_design_panel()` (LD, haplotype contract, chemistry,
#' one-pot multiplex) -> specificity through a `genome_index` -> RO-Crate with
#' the dossier named in its provenance.
#'
#' @param dossier a `locus_dossiers` (see [marker_locus_dossier()]), a dossier
#'   JSON file, or a directory of them.
#' @param genome the reference genome, as [read_genome_fasta()] returns it or a
#'   [marker_genome()].
#' @param haplotypes,variants,chemistries,ld,costs,flank passed to
#'   [marker_design_panel()].
#' @param dir the crate directory to write; it must not exist yet.
#' @param created the run timestamp (see [marker_artefact()]); fix it for a
#'   byte-identical crate.
#' @param strategy the `genome_index` strategy used for the specificity scan.
#' @param index_dir where a disk-backed index may be built.
#' @param scenario the artefact scenario, `"J3"` by default.
#' @param ... passed to [marker_design_panel()] (design knobs such as
#'   `tm_range`, `as_tm_target`, `min_disc` and `com_gaps`).
#' @return a `marker_locus_crate`: `crate` (directory), `dossier`, `panel`,
#'   `specificity`, `multiplex`, `provenance` and `artefact`.
#' @examplesIf has_oligoarrayaux()
#' dir <- system.file("extdata", "locus-crate", "soybean", package = "tidymarkers")
#' genome <- read_genome_fasta(file.path(dir, "soybean_windows.fa"))
#' \dontrun{
#' # the panel asks pcr_efficiency() for every candidate, and that needs
#' # OligoArrayAux, which the macOS CI leg does not install
#' crate <- marker_locus_crate(dir, genome, dir = tempfile("locus-crate"))
#' list.files(crate$crate)
#' }
#' @family plan
#' @export
marker_locus_crate <- function(dossier, genome, haplotypes = NULL, variants = NULL,
                               chemistries = "snp", ld = NULL, costs = NULL,
                               flank = 150L, dir = tempfile("locus-crate"),
                               created = NULL, strategy = c("memory", "bowtie", "blast", "fm"),
                               index_dir = tempdir(), scenario = "J3", ...) {
  doss <- marker_locus_dossier(dossier)
  strategy <- match.arg(strategy)
  # the crate used to accept `scenario` and leave the panel's fixed "J3" in the
  # artefact, so a crate asked for J5 said J3 (ADR 0105)
  scenario <- check_scenario(scenario)

  # a lead that cannot carry an assay is replaced by a linked target, but the
  # substitution is decided after design: the panel is run once on the leads and
  # once more only if some lead failed and a candidate clears the linkage floor
  design_panel <- function(plan) {
    targets <- tibble::tibble(
      label = plan$target, chrom = plan$chrom, pos = plan$pos,
      ref = plan$ref, alt = plan$alt
    )
    # the dossier's allele must be the genome's base: a mistyped ref/alt is the
    # cheapest way to design a marker that amplifies nothing
    observed <- vapply(seq_len(nrow(targets)), function(i) {
      toupper(as.character(genome_seq(genome, targets$chrom[[i]], targets$pos[[i]], targets$pos[[i]])))
    }, character(1))
    wrong <- observed != targets$ref
    if (any(wrong)) {
      at <- paste0(targets$chrom[wrong], ":", targets$pos[wrong])
      abort_msg(
        paste0("The genome does not carry the dossier's REF allele at ", at[[1L]], "."),
        x = "Dossier REF: {.val {targets$ref[wrong]}}; genome base: {.val {observed[wrong]}}.",
        i = "Fix the dossier or use the matching build; the crate does not flip strands silently.",
        class = "tidymarkers_locus_allele_error"
      )
    }
    marker_design_panel(
      genome,
      variants = variants, haplotypes = haplotypes, chemistries = chemistries,
      targets = targets, ld = ld, costs = costs, flank = flank,
      created = created, dir = tempfile("panel-artefact"),
      scenario = scenario,
      # the shipped dossier crate was validated with the AS window reused for
      # COM (ADR 0176); pin it so the newer separate KASP COM window (58-63)
      # does not silently retire a locus the crate's contract covers.
      com_tm_range = KASP_LIMITS$as_tm,
      ...
    )
  }
  lead_failed <- function(panel) {
    vapply(seq_len(nrow(panel$targets)), function(i) {
      marker <- panel$targets$assay[[i]]
      band <- if (is.null(marker)) NA_character_ else locus_discrimination(marker)$band
      !isTRUE(panel$targets$ok[[i]]) || (!is.na(band) && identical(band, "high"))
    }, logical(1))
  }

  index <- genome_index(genome, strategy = strategy, dir = index_dir, build = doss$build)
  plan <- locus_claim_plan(doss)
  panel <- design_panel(plan)
  failed <- lead_failed(panel)
  reasons <- vapply(seq_len(nrow(panel$targets)), function(i) {
    marker <- panel$targets$assay[[i]]
    if (is.null(marker)) {
      "no chemistry designed the target"
    } else if (!is.null(marker$reason)) {
      as.character(marker$reason[[1L]])
    } else if (!isTRUE(panel$targets$ok[[i]])) {
      "the design did not clear its acceptance rows"
    } else {
      "the designed assay sat in the high discrimination-risk band"
    }
  }, character(1))
  if (any(failed)) {
    substitute <- locus_claim_plan(doss, failed = failed, reasons = reasons)
    if (!identical(substitute$target, plan$target)) {
      plan <- substitute
      panel <- design_panel(plan)
    }
  }
  if (!any(panel$targets$ok)) {
    abort_msg("No chemistry designed any locus in the dossier.")
  }
  specificity <- locus_crate_specificity(panel, genome, index)
  claims <- locus_claims(plan, panel, specificity)
  locus_claims_validate(claims, doss)

  crate <- marker_export_rocrate(panel$artefact, dir = dir)

  dossier_files <- file.path("dossier", doss$loci$dossier)
  extras <- c(
    dossier_files, "specificity.csv", "specificity-verdict.csv",
    "multiplex.csv", "multiplex-unassigned.csv", "multiplex-policy.csv",
    "provenance.json", "claims.tsv"
  )
  refuse_links(crate, c(extras, "dossier"))
  fs::dir_create(fs::path(crate, "dossier"))
  for (i in seq_len(nrow(doss$loci))) {
    fs::file_copy(doss$paths[[i]], fs::path(crate, dossier_files[[i]]), overwrite = TRUE)
  }
  write_crate <- function(x, name) {
    path <- declared_path(fs::path(crate, name))
    readr::write_csv(x, path, na = "")
  }
  write_crate(specificity$scan, "specificity.csv")
  write_crate(specificity$verdict, "specificity-verdict.csv")
  readr::write_tsv(claims, declared_path(fs::path(crate, "claims.tsv")), na = "")
  write_crate(panel$one_pot$groups, "multiplex.csv")
  write_crate(panel$one_pot$unassigned, "multiplex-unassigned.csv")
  write_crate(panel$one_pot$matrix, "multiplex-policy.csv")

  provenance <- list(
    schema = LOCUS_CRATE_SCHEMA,
    contract = LOCUS_DOSSIER_SCHEMA,
    artefact = panel$artefact$id,
    created = panel$artefact$manifest$created,
    build = doss$build,
    species_taxid = doss$species_taxid,
    dossiers = lapply(seq_len(nrow(doss$loci)), function(i) {
      list(
        locus_id = doss$loci$label[[i]], file = dossier_files[[i]],
        sha256 = doss$loci$dossier_sha256[[i]],
        pos = doss$loci$pos[[i]], pos_assembly = doss$loci$pos_assembly[[i]],
        evidence_ref = doss$loci$evidence_ref[[i]],
        window = doss$docs[[i]]$provenance$window %||% NULL,
        fixture = isTRUE(doss$docs[[i]]$provenance$fixture)
      )
    }),
    steps = list(
      dossier = list(n_loci = nrow(doss$loci), alleles_checked = TRUE),
      ld = panel$ld,
      haplotypes = list(
        n = if (is.null(haplotypes)) 0L else nrow(haplotypes),
        provided = !is.null(haplotypes)
      ),
      design = list(
        chemistries = as.list(chemistries),
        targets = lapply(seq_len(nrow(panel$targets)), function(i) {
          marker <- panel$targets$assay[[i]]
          disc <- if (is.null(marker)) {
            list(value = NA_real_, band = NA_character_)
          } else {
            locus_discrimination(marker)
          }
          list(
            target = panel$targets$target[[i]], scheme = panel$targets$scheme[[i]],
            ok = panel$targets$ok[[i]],
            locus = plan$locus[[i]], target_source = plan$source[[i]],
            linked_to = plan$linked_to[[i]], linkage_r2 = plan$linkage_r2[[i]],
            discrimination = disc$value, discrimination_band = disc$band
          )
        })
      ),
      specificity = list(
        strategy = strategy, scan = index$strategy,
        question = if (nrow(specificity$scan)) unique(scan_question(specificity$scan)) else character(),
        verdicts = lapply(seq_len(nrow(specificity$verdict)), function(i) {
          list(
            target = specificity$verdict$target[[i]],
            verdict = specificity$verdict$verdict[[i]],
            tier = specificity$verdict$tier[[i]]
          )
        })
      ),
      multiplex = list(
        groups = panel$one_pot$n_groups, unassigned = nrow(panel$one_pot$unassigned),
        experimental = isTRUE(panel$one_pot$experimental)
      )
    ),
    files = c(
      dossier_files, "specificity.csv", "specificity-verdict.csv",
      "multiplex.csv", "multiplex-unassigned.csv", "multiplex-policy.csv",
      "claims.tsv"
    )
  )
  locus_write_json(provenance, fs::path(crate, "provenance.json"))

  locus_crate_metadata(
    panel$artefact, crate,
    c(provenance$files, "provenance.json"), dossier_files
  )

  structure(
    list(
      crate = crate, dossier = doss, panel = panel, specificity = specificity,
      multiplex = panel$one_pot, provenance = provenance, artefact = panel$artefact,
      plan = plan, claims = claims
    ),
    class = "marker_locus_crate"
  )
}

#' @export
#' @method print marker_locus_crate
#' @family plan
print.marker_locus_crate <- function(x, ...) {
  cat(glue::glue(
    "<marker_locus_crate> {nrow(x$dossier$loci)} locus(es), ",
    "{x$multiplex$n_groups} pot(s), crate {.path {x$crate}}\n"
  ))
  invisible(x)
}
