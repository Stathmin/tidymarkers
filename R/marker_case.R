# =============================================================================
#  marker_case.R  --  a published marker is a case (ADR 0231)
# =============================================================================
#  A case is the row a paper states: a genome and its build, a region, the
#  alleles the paper claims to tell apart, the chemistry, and the published
#  primer trio.  `case_build()` joins the three evidence tables, refuses to run
#  a partial or abstract-only case, and returns the three verdicts the case
#  contour names: the paper's claim, the published trio in silico, and the
#  system `design_system()` builds on the same alleles.
#
#  The objects live in `dev/out/case-<id>.rds`; the tables are shipped in
#  `inst/extdata/case_*.csv` and join the science ledger like every other
#  extract.

CASE_ARCHIVE_FIELDS <- c(
  "case_id", "source_key", "doi", "genome_species", "genome_build",
  "chrom", "start", "end", "chemistry", "access", "status", "missing",
  "published_outcome", "published_ok", "published_alt", "source_file",
  "source_table"
)
CASE_ALLELE_FIELDS <- c("case_id", "allele", "chrom", "pos", "ref", "alt", "role")
CASE_PRIMER_FIELDS <- c("case_id", "primer", "role", "sequence")
CASE_MISSING_ORDER <- c(
  "genome_species", "genome_build", "region",
  "alleles", "published_primers"
)
CASE_ACCESS <- c("fulltext", "supplement", "abstract", "source", "closed")

case_ext_path <- function(name) {
  path <- system.file("extdata", name, package = "tidymarkers")
  if (!nzchar(path)) {
    abort_msg("the case table {.file {name}} is missing from inst/extdata/.")
  }
  path
}

case_read <- function(name, fields) {
  out <- utils::read.csv(
    case_ext_path(name),
    stringsAsFactors = FALSE,
    na.strings = c("", "NA"),
    check.names = FALSE
  )
  miss <- setdiff(fields, names(out))
  if (length(miss)) {
    abort_msg("the case table {.file {name}} is missing column(s): {miss}.")
  }
  out
}

case_tables <- function() {
  list(
    archive = case_read("case_archive.csv", CASE_ARCHIVE_FIELDS),
    alleles = case_read("case_alleles.csv", CASE_ALLELE_FIELDS),
    primers = case_read("case_published_primers.csv", CASE_PRIMER_FIELDS)
  )
}

case_blank <- function(x) {
  is.na(x) | !nzchar(trimws(as.character(x)))
}

case_ids <- function(tables) {
  id <- as.character(tables$archive$case_id)
  if (any(case_blank(id)) || anyDuplicated(id)) {
    abort_msg("case_archive.csv needs one non-empty, unique `case_id` per row.")
  }
  id
}

case_rows <- function(tables, id) {
  rows <- tables$archive[as.character(tables$archive$case_id) == id, , drop = FALSE]
  alleles <- tables$alleles[as.character(tables$alleles$case_id) == id, , drop = FALSE]
  primers <- tables$primers[as.character(tables$primers$case_id) == id, , drop = FALSE]
  if (nrow(alleles) && any(!alleles$role %in% c("ref", "alt", "avoid"))) {
    abort_msg("case {id}: allele roles must be ref, alt or avoid.")
  }
  if (nrow(alleles) && any(bad_position(alleles$pos))) {
    abort_msg("case {id}: every allele `pos` must be a whole position.")
  }
  if (nrow(primers) && any(!primers$role %in% c("AS_ref", "AS_alt", "COM"))) {
    abort_msg("case {id}: primer roles must be AS_ref, AS_alt or COM.")
  }
  list(row = rows, alleles = alleles, primers = primers)
}

case_missing_fields <- function(row, alleles, primers) {
  miss <- character()
  for (field in c("genome_species", "genome_build")) {
    if (case_blank(row[[field]])) miss <- c(miss, field)
  }
  if (any(vapply(c("chrom", "start", "end"), function(field) {
    case_blank(row[[field]])
  }, logical(1)))) {
    miss <- c(miss, "region")
  }
  if (!nrow(alleles)) {
    miss <- c(miss, "alleles")
  } else if (sum(alleles$role == "ref") != 1L || !any(alleles$role == "alt")) {
    miss <- c(miss, "alleles")
  }
  if (nrow(primers) && !setequal(primers$role, c("AS_ref", "AS_alt", "COM"))) {
    miss <- c(miss, "published_primers")
  }
  case_order_missing(miss)
}

case_order_missing <- function(x) {
  x <- unique(x)
  x[order(match(x, CASE_MISSING_ORDER), na.last = TRUE)]
}

case_run_status <- function(status, missing, access) {
  if (identical(access, "abstract")) {
    return("abstract access: listed, not run")
  }
  if (!identical(status, "complete")) {
    if (!length(missing)) {
      return("partial: the archive names no missing field")
    }
    return(paste0("partial: missing ", paste(missing, collapse = ", ")))
  }
  "runnable"
}

case_archive <- function(tables = case_tables()) {
  ids <- case_ids(tables)
  rows <- lapply(ids, function(id) {
    parts <- case_rows(tables, id)
    row <- parts$row[1L, , drop = FALSE]
    declared <- trimws(as.character(row$missing))
    computed <- case_missing_fields(row, parts$alleles, parts$primers)
    status <- as.character(row$status)
    if (!status %in% c("complete", "partial")) {
      abort_msg("case {id}: status must be `complete` or `partial`.")
    }
    if (identical(status, "partial") && (is.na(declared) || !nzchar(declared))) {
      abort_msg("case {id}: a partial case must name the missing field in `missing`.")
    }
    missing <- if (!is.na(declared) && nzchar(declared)) {
      unique(c(
        trimws(strsplit(declared, ",", fixed = TRUE)[[1L]]),
        computed
      ))
    } else {
      computed
    }
    missing <- case_order_missing(missing)
    if (identical(status, "complete") && length(computed)) {
      status <- "partial"
      missing <- computed
    }
    if (!row$access %in% CASE_ACCESS) {
      abort_msg("case {id}: access must be one of {CASE_ACCESS}.")
    }
    for (field in c("start", "end")) {
      if (!case_blank(row[[field]]) && bad_position(row[[field]])) {
        abort_msg("case {id}: `{field}` must be a whole position.")
      }
    }
    row$status <- status
    row$missing <- paste(missing, collapse = ", ")
    row$run_status <- case_run_status(status, missing, as.character(row$access))
    row$runnable <- identical(status, "complete") && !identical(row$access, "abstract")
    row
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

case_verdicts_empty <- function(reason = NA_character_) {
  tibble::tibble(
    published_ok = NA,
    in_silico_ok = NA,
    redesigned_ok = NA,
    in_silico_reason = reason,
    redesigned_reason = reason
  )
}

case_get <- function(id, tables = case_tables()) {
  archive <- case_archive(tables)
  row <- archive[archive$case_id == id, , drop = FALSE]
  if (!nrow(row)) {
    abort_msg("unknown case {id}; known ids: {archive$case_id}.")
  }
  parts <- case_rows(tables, id)
  structure(
    list(
      id = id,
      row = row,
      alleles = parts$alleles,
      primers = parts$primers,
      ran = FALSE,
      reason = row$run_status[[1L]],
      published = NULL,
      system = NULL,
      verdicts = case_verdicts_empty(
        if (isTRUE(row$runnable[[1L]])) NA_character_ else row$run_status[[1L]]
      ),
      agreement = NULL
    ),
    class = "marker_case"
  )
}

case_genome <- function(case) {
  build <- as.character(case$row$genome_build[[1L]])
  if (identical(build, "TAIR10")) {
    return(ath_genome())
  }
  if (grepl("^IWGSC", build)) {
    path <- Sys.getenv(
      "TIDYMARKERS_WHEAT_GENOME",
      "/root/genomes/iwgsc_v1.0.fna"
    )
    if (!file.exists(path)) {
      abort_msg(
        "wheat genome for build {build} was not found.",
        i = "Set TIDYMARKERS_WHEAT_GENOME or pass `genome=`."
      )
    }
    return(marker_genome(path, build = build, blast_db = path))
  }
  abort_msg(
    "no genome resolver for build {build}.",
    i = "Pass `genome=` explicitly, or register the build in case_genome()."
  )
}

case_alt_row <- function(case) {
  alt <- as.character(case$row$published_alt[[1L]])
  alts <- case$alleles[case$alleles$role == "alt", , drop = FALSE]
  if (!is.na(alt) && nzchar(alt)) {
    hit <- alts[alts$allele == alt, , drop = FALSE]
    if (nrow(hit) == 1L) {
      return(hit)
    }
  }
  if (nrow(alts) == 1L) {
    return(alts)
  }
  NULL
}

case_arm_bases <- function(primers, strand) {
  arms <- primers$sequence[match(c("AS_ref", "AS_alt"), primers$role)]
  bases <- toupper(substr(arms, nchar(arms), nchar(arms)))
  if (identical(strand, "-")) {
    bases <- as.character(Biostrings::complement(Biostrings::DNAStringSet(bases)))
  }
  toupper(bases)
}

case_separates <- function(case, assay) {
  claimed <- case$alleles[case$alleles$role %in% c("ref", "alt"), , drop = FALSE]
  covered <- case_arm_bases(case$primers, assay$strand[[1L]])
  missing <- claimed$allele[!toupper(claimed$alt) %in% covered]
  if (length(missing)) {
    return(list(
      ok = FALSE,
      reason = paste0(
        "the published arms do not carry the claimed allele(s): ",
        paste(missing, collapse = ", ")
      )
    ))
  }
  if (!isTRUE(assay$site$alt_covered[[1L]] == 1L)) {
    return(list(ok = FALSE, reason = "the published ALT arm covers no claimed ALT"))
  }
  list(ok = TRUE, reason = NA_character_)
}

case_published <- function(case, genome, cores, flank) {
  if (!nrow(case$primers)) {
    return(list(ok = NA, assay = NULL, reason = "no published primers printed"))
  }
  alt <- case_alt_row(case)
  if (is.null(alt)) {
    return(list(
      ok = FALSE,
      assay = NULL,
      reason = "published_alt names no ALT row, and the case is not biallelic"
    ))
  }
  snp <- tibble::tibble(
    chrom = alt$chrom[[1L]],
    pos = as.integer(alt$pos[[1L]]),
    ref = alt$ref[[1L]],
    alt = alt$alt[[1L]]
  )
  tryCatch(
    {
      assay <- assemble_primer_assay(
        genome, snp,
        case$primers[, c("role", "sequence"), drop = FALSE],
        scheme = as.character(case$row$chemistry[[1L]]),
        flank = flank,
        cores = cores
      )
      sep <- case_separates(case, assay)
      list(ok = sep$ok, assay = assay, reason = sep$reason)
    },
    error = function(e) {
      list(ok = FALSE, assay = NULL, reason = conditionMessage(e))
    }
  )
}

case_design <- function(case, genome, cores, flank) {
  region <- data.frame(
    chrom = as.character(case$row$chrom[[1L]]),
    start = as.integer(case$row$start[[1L]]),
    end = as.integer(case$row$end[[1L]]),
    stringsAsFactors = FALSE
  )
  haplotypes <- data.frame(
    haplotype = case$alleles$allele,
    freq = NA_real_,
    chrom = case$alleles$chrom,
    pos = as.integer(case$alleles$pos),
    ref = case$alleles$ref,
    alt = case$alleles$alt,
    stringsAsFactors = FALSE
  )
  plan <- marker_plan(genome, region = region) +
    marker_context(haplotypes = haplotypes) +
    marker_tech(
      schemes = as.character(case$row$chemistry[[1L]]),
      task = "codominant"
    )
  tryCatch(
    {
      sys <- design_system(
        case$alleles[, c("allele", "chrom", "pos", "ref", "alt", "role"), drop = FALSE],
        context = plan,
        chemistries = as.character(case$row$chemistry[[1L]]),
        task = "codominant",
        flank = flank,
        cores = cores,
        progress = FALSE
      )
      list(
        ok = length(sys$uncovered) == 0L,
        system = sys,
        reason = if (length(sys$uncovered)) {
          paste0("uncovered allele(s): ", paste(sys$uncovered, collapse = ", "))
        } else {
          NA_character_
        }
      )
    },
    error = function(e) {
      list(ok = FALSE, system = NULL, reason = conditionMessage(e))
    }
  )
}

case_agreement_row <- function(case) {
  v <- case$verdicts
  if (!isTRUE(case$ran)) {
    return(data.frame(
      case_id = case$id,
      published_ok = NA, in_silico_ok = NA, redesigned_ok = NA,
      agree = NA, suspected_field = NA_character_,
      reason = case$reason,
      stringsAsFactors = FALSE
    ))
  }
  published <- v$published_ok[[1L]]
  in_silico <- v$in_silico_ok[[1L]]
  redesigned <- v$redesigned_ok[[1L]]
  values <- c(published, in_silico, redesigned)
  agree <- if (anyNA(values)) NA else length(unique(values)) == 1L
  suspected <- NA_character_
  reason <- ""
  if (is.na(agree)) {
    reason <- paste0(
      "a verdict is unknown: in-silico=", in_silico,
      " (", v$in_silico_reason[[1L]], "); redesigned=", redesigned,
      " (", v$redesigned_reason[[1L]], ")"
    )
    suspected <- if (is.na(in_silico)) "published_primers" else "alleles"
  } else if (!agree) {
    if (isFALSE(in_silico) && isTRUE(redesigned)) {
      suspected <- "published_primers"
      reason <- paste0(
        "the paper claims the assay works, but its trio does not carry the ",
        "claimed alleles in silico: ", v$in_silico_reason[[1L]]
      )
    } else if (isTRUE(in_silico) && isFALSE(redesigned)) {
      suspected <- "alleles"
      reason <- paste0(
        "the published trio separates the alleles, but the redesigned system ",
        "leaves an allele uncovered: ", v$redesigned_reason[[1L]]
      )
    } else if (isFALSE(published) && isTRUE(in_silico)) {
      suspected <- "published_outcome"
      reason <- "the paper's claim is negative, but the published trio separates the alleles in silico"
    } else {
      suspected <- "published_outcome"
      reason <- paste0(
        "the three verdicts disagree: published=", published,
        ", in-silico=", in_silico, ", redesigned=", redesigned
      )
    }
  }
  data.frame(
    case_id = case$id,
    published_ok = published,
    in_silico_ok = in_silico,
    redesigned_ok = redesigned,
    agree = agree,
    suspected_field = suspected,
    reason = reason,
    stringsAsFactors = FALSE
  )
}

case_run <- function(case, genome = NULL, cores = 1L, flank = 150L) {
  if (!isTRUE(case$row$runnable[[1L]])) {
    case$verdicts <- case_verdicts_empty(case$reason)
    case$agreement <- case_agreement_row(case)
    return(case)
  }
  if (is.null(genome)) {
    genome <- case_genome(case)
  }
  published <- case_published(case, genome, cores, flank)
  redesigned <- case_design(case, genome, cores, flank)
  case$published <- published
  case$system <- redesigned$system
  case$ran <- TRUE
  case$reason <- NA_character_
  case$verdicts <- tibble::tibble(
    published_ok = as.logical(case$row$published_ok[[1L]]),
    in_silico_ok = published$ok,
    redesigned_ok = redesigned$ok,
    in_silico_reason = published$reason,
    redesigned_reason = redesigned$reason
  )
  case$agreement <- case_agreement_row(case)
  case
}

case_build <- function(id, genome = NULL, cores = 1L, flank = 150L) {
  tables <- case_tables()
  if (identical(id, "all")) {
    return(case_archive(tables))
  }
  case_run(case_get(id, tables), genome = genome, cores = cores, flank = flank)
}
