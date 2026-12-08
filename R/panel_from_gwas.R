# =============================================================================
#  panel_from_gwas.R  --  the GWAS handoff, admitted and filtered
# =============================================================================
#  A programme hands over one lead variant per GWAS locus, not a designed
#  marker.  This reader is the seam: it fixes the G-KASP-EXPORT contract, refuses
#  a row that cannot name a variant, and records which rows the MAF, effect and
#  locus filters removed.  It does not design an assay or touch a genome; those
#  steps start from the candidate table it returns.
# =============================================================================

GWAS_HANDOFF_SCHEMA <- "tidymarkers/g-kasp-export@1"

#' The G-KASP-EXPORT columns this reader accepts
#'
#' One row per handoff field.  `required` fields must be present; the optional
#' ones are typed when present and carried through.  `rule` is the admission
#' rule printed in the refusal, so the producer reads the same contract the
#' reader enforces.
#' @keywords internal
#' @noRd
gwas_handoff_schema <- function() {
  tibble::tibble(
    name = c(
      "locus", "trait", "chrom", "pos", "ref", "alt", "maf", "effect", "se",
      "build", "provenance", "index_snp", "p", "nearest_gene", "tier"
    ),
    type = c(
      rep("character", 3L), "integer", rep("character", 2L), rep("number", 3L),
      rep("character", 2L), "character", "number", rep("character", 2L)
    ),
    required = c(
      rep(TRUE, 11L), rep(FALSE, 4L)
    ),
    rule = c(
      "non-blank locus id", "non-blank trait", "non-blank chromosome",
      "positive whole number", "one DNA letter", "one DNA letter, different from ref",
      "finite in [0, 0.5]", "finite", "finite and > 0",
      "non-blank assembly build", "non-blank provenance",
      "optional; must agree with pos, ref and alt when present",
      "optional; finite in [0, 1]", "optional gene name", "optional tier"
    )
  )
}

#' Admit one handoff row
#'
#' Returns the typed row or aborts with the row index and the field that failed.
#' The check is deliberately per row: a table with one bad locus reports that
#' locus, not a vector position nobody can find in the file.
#' @keywords internal
#' @noRd
gwas_handoff_row <- function(raw, i) {
  value_of <- function(field) {
    if (!field %in% names(raw)) {
      return(NA_character_)
    }
    value <- as.character(raw[[field]][[i]])
    if (is.na(value) || !nzchar(trimws(value))) NA_character_ else trimws(value)
  }
  blank <- function(field) {
    value <- value_of(field)
    if (is.na(value)) {
      abort_msg(
        "GWAS handoff row {i} has no {.field {field}}.",
        i = "The G-KASP-EXPORT contract requires a value on every row."
      )
    }
    value
  }

  locus <- blank("locus")
  trait <- blank("trait")
  chrom <- blank("chrom")
  build <- blank("build")
  provenance <- blank("provenance")

  pos_text <- value_of("pos")
  if (is.na(pos_text) || bad_position(pos_text)) {
    abort_msg(
      "GWAS handoff row {i} needs a positive whole {.field pos}.",
      x = "pos = {.val {pos_text %||% \"missing\"}}."
    )
  }
  pos <- as.integer(pos_text)

  ref <- toupper(value_of("ref") %||% "")
  alt <- toupper(value_of("alt") %||% "")
  if (!grepl("^[ACGTN]$", ref)) {
    abort_msg(
      "GWAS handoff row {i} needs one DNA letter in {.field ref}.",
      x = "ref = {.val {ref}}."
    )
  }
  if (!grepl("^[ACGTN]$", alt)) {
    abort_msg(
      "GWAS handoff row {i} needs one DNA letter in {.field alt}.",
      x = "alt = {.val {alt}}."
    )
  }
  if (identical(ref, alt)) {
    abort_msg(
      "GWAS handoff row {i} has {.field ref} equal to {.field alt} ({.val {ref}}).",
      i = "That is not a variant."
    )
  }

  maf_text <- value_of("maf")
  maf <- suppressWarnings(as.numeric(maf_text))
  if (is.na(maf) || !is.finite(maf) || maf < 0 || maf > 0.5) {
    abort_msg(
      "GWAS handoff row {i} needs {.field maf} in [0, 0.5].",
      x = "maf = {.val {maf_text %||% \"missing\"}}."
    )
  }

  effect_text <- value_of("effect")
  effect <- suppressWarnings(as.numeric(effect_text))
  if (is.na(effect) || !is.finite(effect)) {
    abort_msg(
      "GWAS handoff row {i} needs a finite {.field effect}.",
      x = "effect = {.val {effect_text %||% \"missing\"}}."
    )
  }

  se_text <- value_of("se")
  se <- suppressWarnings(as.numeric(se_text))
  if (is.na(se) || !is.finite(se) || se <= 0) {
    abort_msg(
      "GWAS handoff row {i} needs a finite {.field se} greater than zero.",
      x = "se = {.val {se_text %||% \"missing\"}}."
    )
  }

  index_snp <- value_of("index_snp")
  if (!is.na(index_snp)) {
    alleles <- locus_index_alleles(index_snp, pos)
    if (is.null(alleles)) {
      abort_msg(
        "GWAS handoff row {i} has an {.field index_snp} that does not name pos, ref and alt.",
        x = "index_snp = {.val {index_snp}}."
      )
    }
    if (!identical(alleles$ref, ref) || !identical(alleles$alt, alt)) {
      abort_msg(
        "GWAS handoff row {i} disagrees with its {.field index_snp} about the alleles.",
        x = "ref/alt = {.val {ref}}/{.val {alt}}, index_snp = {.val {index_snp}}."
      )
    }
  }

  p_text <- value_of("p")
  p <- suppressWarnings(as.numeric(p_text))
  if (!is.na(p_text) && (is.na(p) || !is.finite(p) || p < 0 || p > 1)) {
    abort_msg(
      "GWAS handoff row {i} needs {.field p} in [0, 1] when it is present.",
      x = "p = {.val {p_text}}."
    )
  }

  list(
    locus = locus, trait = trait, chrom = chrom, pos = pos, ref = ref,
    alt = alt, maf = maf, effect = effect, se = se, build = build,
    index_snp = index_snp, p = p, nearest_gene = value_of("nearest_gene"),
    tier = value_of("tier"), provenance = provenance
  )
}

#' An empty candidate table with the reader's columns
#' @keywords internal
#' @noRd
gwas_handoff_empty_candidates <- function() {
  tibble::tibble(
    locus = character(0), trait = character(0), chrom = character(0),
    pos = integer(0), ref = character(0), alt = character(0),
    maf = numeric(0), effect = numeric(0), se = numeric(0),
    build = character(0), index_snp = character(0), p = numeric(0),
    nearest_gene = character(0), tier = character(0),
    provenance = character(0)
  )
}

#' Read a G-KASP-EXPORT handoff into a candidate panel
#'
#' Reads the table a GWAS programme hands over (the G-KASP-EXPORT contract,
#' schema `tidymarkers/g-kasp-export@1`) and returns the loci that pass the
#' requested MAF, absolute-effect and locus/chromosome filters.  Every row is
#' admitted before any filter runs: a row that cannot name one variant (bad
#' position, non-DNA allele, MAF outside `[0, 0.5]`, non-positive standard
#' error, duplicate locus, or an `index_snp` that disagrees with the row) is
#' refused with its 1-based row index and field.
#'
#' Required columns are `locus`, `trait`, `chrom`, `pos`, `ref`, `alt`, `maf`,
#' `effect`, `se`, `build` and `provenance`.  `index_snp`, `p`, `nearest_gene`
#' and `tier` are optional; when present they are carried into the candidates.
#' The input may be a TSV/CSV path or a data frame.
#'
#' Filters do not drop rows silently: rows they remove are returned in
#' `excluded` with the filter name and the observed value.
#'
#' @param path a G-KASP-EXPORT TSV/CSV path or a data frame with the same
#'   columns.
#' @param min_maf smallest minor allele frequency to keep.
#' @param min_effect smallest absolute effect size to keep.
#' @param loci optional locus ids to keep; an id absent from the input is an
#'   error, not an empty result.
#' @param chrom optional chromosomes to keep.
#' @return a `marker_panel_candidates` list: `candidates` (one row per kept
#'   locus), `excluded` (locus, reason and detail for every filtered row),
#'   `filters` (the values applied), `provenance` (input path, SHA-256, bytes
#'   and row counts) and `schema`.
#' @examples
#' handoff <- data.frame(
#'   locus = "L01", trait = "flowering", chrom = "4", pos = 18969495,
#'   ref = "A", alt = "T", maf = 0.42, effect = -2.43, se = 0.74,
#'   build = "Wm82.a4.v1", provenance = "example"
#' )
#' panel_from_gwas(handoff)$candidates
#' @family plan
#' @export
panel_from_gwas <- function(path, min_maf = 0, min_effect = 0, loci = NULL, chrom = NULL) {
  ok_maf <- is.numeric(min_maf) && length(min_maf) == 1L && !is.na(min_maf) &&
    is.finite(min_maf) && min_maf >= 0 && min_maf <= 0.5
  if (!ok_maf) {
    abort_msg("`min_maf` must be one finite number in [0, 0.5].")
  }
  ok_effect <- is.numeric(min_effect) && length(min_effect) == 1L && !is.na(min_effect) &&
    is.finite(min_effect) && min_effect >= 0
  if (!ok_effect) {
    abort_msg("`min_effect` must be one finite number greater than or equal to zero.")
  }
  check_ids <- function(x, arg) {
    if (is.null(x)) {
      return(NULL)
    }
    if (!is.character(x) || anyNA(x) || any(!nzchar(trimws(x)))) {
      abort_msg("`{arg}` must be a character vector of ids, or NULL.")
    }
    x <- unique(trimws(x))
    if (!length(x)) NULL else x
  }
  loci <- check_ids(loci, "loci")
  chrom <- check_ids(chrom, "chrom")

  input <- crate_input(path, "path")
  raw <- input$data
  schema <- gwas_handoff_schema()
  need_cols(raw, schema$name[schema$required], arg = "path")
  if (!nrow(raw)) {
    abort_msg("The GWAS handoff at {.path {input$name}} has no rows.")
  }

  rows <- lapply(seq_len(nrow(raw)), function(i) gwas_handoff_row(raw, i))
  loci_seen <- vapply(rows, `[[`, character(1), "locus")
  repeated <- duplicated(loci_seen)
  if (any(repeated)) {
    i <- which(repeated)[[1L]]
    abort_msg(
      gettextf("GWAS handoff row %d repeats locus %s.", i, loci_seen[[i]]),
      i = "One lead row per locus is the contract."
    )
  }

  candidates <- tibble::tibble(
    locus = loci_seen,
    trait = vapply(rows, `[[`, character(1), "trait"),
    chrom = vapply(rows, `[[`, character(1), "chrom"),
    pos = vapply(rows, `[[`, integer(1), "pos"),
    ref = vapply(rows, `[[`, character(1), "ref"),
    alt = vapply(rows, `[[`, character(1), "alt"),
    maf = vapply(rows, `[[`, numeric(1), "maf"),
    effect = vapply(rows, `[[`, numeric(1), "effect"),
    se = vapply(rows, `[[`, numeric(1), "se"),
    build = vapply(rows, `[[`, character(1), "build"),
    index_snp = vapply(rows, `[[`, character(1), "index_snp"),
    p = vapply(rows, `[[`, numeric(1), "p"),
    nearest_gene = vapply(rows, `[[`, character(1), "nearest_gene"),
    tier = vapply(rows, `[[`, character(1), "tier"),
    provenance = vapply(rows, `[[`, character(1), "provenance")
  )

  if (!is.null(loci)) {
    absent <- setdiff(loci, candidates$locus)
    if (length(absent)) {
      abort_msg(
        "`loci` names {.val {absent}}, absent from the handoff.",
        i = "Requested ids must exist; a typo must not read as an empty panel."
      )
    }
  }
  if (!is.null(chrom)) {
    absent <- setdiff(chrom, candidates$chrom)
    if (length(absent)) {
      abort_msg(
        "`chrom` names {.val {absent}}, absent from the handoff.",
        i = "Requested chromosomes must exist; a typo must not read as an empty panel."
      )
    }
  }

  keep <- rep(TRUE, nrow(candidates))
  reason <- rep(NA_character_, nrow(candidates))
  detail <- rep(NA_character_, nrow(candidates))

  if (!is.null(chrom)) {
    fail <- keep & is.na(match(candidates$chrom, chrom))
    reason[fail] <- "chrom"
    detail[fail] <- paste0("chrom ", candidates$chrom[fail], " not requested")
    keep[fail] <- FALSE
  }
  if (!is.null(loci)) {
    fail <- keep & is.na(match(candidates$locus, loci))
    reason[fail] <- "locus"
    detail[fail] <- "locus not requested"
    keep[fail] <- FALSE
  }
  if (min_maf > 0) {
    fail <- keep & candidates$maf < min_maf
    reason[fail] <- "maf"
    detail[fail] <- paste0("maf ", candidates$maf[fail], " < ", min_maf)
    keep[fail] <- FALSE
  }
  if (min_effect > 0) {
    fail <- keep & abs(candidates$effect) < min_effect
    reason[fail] <- "effect"
    detail[fail] <- paste0("|effect| ", abs(candidates$effect[fail]), " < ", min_effect)
    keep[fail] <- FALSE
  }

  excluded <- tibble::tibble(
    locus = candidates$locus[!keep],
    reason = reason[!keep],
    detail = detail[!keep]
  )
  candidates <- if (any(keep)) candidates[keep, , drop = FALSE] else gwas_handoff_empty_candidates()

  structure(
    list(
      candidates = candidates,
      excluded = excluded,
      filters = list(
        min_maf = min_maf, min_effect = min_effect, loci = loci, chrom = chrom
      ),
      provenance = list(
        path = input$path, sha256 = input$sha256, bytes = input$bytes,
        n_rows = length(rows), n_candidates = nrow(candidates),
        n_excluded = nrow(excluded)
      ),
      schema = GWAS_HANDOFF_SCHEMA
    ),
    class = c("marker_panel_candidates", "list")
  )
}

#' @export
#' @method print marker_panel_candidates
#' @family plan
print.marker_panel_candidates <- function(x, ...) {
  cat(glue::glue(
    "<marker_panel_candidates> {x$provenance$n_rows} locus(es), ",
    "{nrow(x$candidates)} candidate(s), {nrow(x$excluded)} filtered; ",
    "schema {x$schema}\n"
  ))
  if (nrow(x$candidates)) {
    print(utils::head(
      x$candidates[, c("locus", "chrom", "pos", "maf", "effect")],
      12L
    ))
  }
  invisible(x)
}
