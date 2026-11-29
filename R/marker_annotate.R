# =============================================================================
#  marker_annotate.R  --  structured consequences from a Bioconductor annotation
# =============================================================================
#  `pick_target_snp()` ranks variants by consequence severity, and until now the
#  `consequence` string came from the VCF/Ensembl record and was matched against
#  a hand-kept dictionary (`SO_TERM_RANK`).  When a `TxDb` is available the
#  transcript model itself can produce that string: `VariantAnnotation` locates
#  the variant in the gene model (`locateVariants()`) and, given a reference
#  source, calls the codon consequence (`predictCoding()`).  Nothing here is
#  reimplemented - this file only wires the Bioconductor annotation into the
#  tidy variant table so the rest of the pipeline keeps working unchanged.
#
#  Everything is optional: with no `TxDb` installed `annotate_variants()`
#  explains what to install, and the pipeline still runs off the input
#  consequence.
# =============================================================================

#' Default Arabidopsis transcript annotation (`TxDb`)
#'
#' Loads `TxDb.Athaliana.BioMart.plantsmart28` (a `Suggests` dependency) without
#' attaching it to the search path.
#'
#' @param package TxDb package name.
#' @return a `TxDb` object.
#' @examples
#' \dontrun{
#' txdb <- marker_txdb()
#' }
#' @family annotation
#' @export
marker_txdb <- function(package = "TxDb.Athaliana.BioMart.plantsmart28") {
  load_namespace_quietly(package, reason = gettext("for structured variant annotation"))
  getExportedValue(package, package)
}

# The Bioconductor stack announces a benign export collision
# ("replacing previous import ... when loading 'SummarizedExperiment'") whenever
# `VariantAnnotation`/a `TxDb`/`crisprVerse` first pulls `SummarizedExperiment`
# in.  It is not actionable by users, and it belongs to the dependency graph
# rather than to the answer a load-or-probe gives, so exactly that message is
# muffled -- a real load failure still propagates.
#' @keywords internal
#' @noRd
muffle_import_clash <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (stringr::str_detect(conditionMessage(w), "replacing previous import")) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# `rlang::is_installed()` would load the namespace (and thus emit the warning)
# itself, so gate on `system.file()`, which never loads.
#' @keywords internal
#' @noRd
load_namespace_quietly <- function(pkg, reason = NULL) {
  if (!nzchar(system.file(package = pkg))) rlang::check_installed(pkg, reason = reason)
  muffle_import_clash(requireNamespace(pkg, quietly = TRUE))
  invisible(TRUE)
}

# A capability probe answers "can this be loaded?"; a dependency's import clash
# is not part of that answer, and an absent package is `FALSE`, not an error.
#' @keywords internal
#' @noRd
namespace_available <- function(pkg) {
  isTRUE(muffle_import_clash(requireNamespace(pkg, quietly = TRUE)))
}

#' Default Arabidopsis reference genome as a `BSgenome`
#'
#' Loads `BSgenome.Athaliana.TAIR.TAIR9` (a `Suggests` dependency), the reference
#' source `predictCoding()` needs for codon-level consequences.
#'
#' @param package BSgenome package name.
#' @return a `BSgenome` object.
#' @examples
#' \dontrun{
#' bsgenome <- marker_bsgenome()
#' }
#' @family annotation
#' @export
marker_bsgenome <- function(package = "BSgenome.Athaliana.TAIR.TAIR9") {
  load_namespace_quietly(package, reason = gettext("for codon-level annotation"))
  getExportedValue(package, package)
}

#' Build (or load) an `EnsDb` gene model from the Ensembl Plants GTF
#'
#' `ensembldb` is the Bioconductor way to hold a gene model as an `EnsDb`, built
#' from a GTF.  There is **no** prebuilt Arabidopsis `EnsDb` package, so this
#' builds one (cached) from the current Ensembl Plants GTF and gives an
#' up-to-date model from a single source.
#'
#' Note on consequences: `ensembldb` exposes no `locateVariants()`/`predictCoding()`
#' and an `EnsDb` cannot be coerced to a `TxDb`, so the codon-level annotation in
#' [annotate_variants()] keeps using a `TxDb` (see [marker_txdb()]).  This builder is
#' for gene/transcript/exon queries from the current model; converting it to a
#' `TxDb` via `txdbmaker::makeTxDbFromGRanges()` is possible but not lossless
#' (CDS rows are dropped), which is exactly why the `TxDb` path is the annotation
#' backend.
#'
#' @param gtf GTF path; when `NULL`, the Ensembl Plants GTF is downloaded (once).
#' @param cache cache directory for the GTF and the built `EnsDb`.
#' @param release Ensembl Plants release number.
#' @return an `EnsDb` object.
#' @examples
#' \dontrun{
#' edb <- marker_ensdb()
#' }
#' @family annotation
#' @export
marker_ensdb <- function(gtf = NULL, cache = marker_cache_dir(), release = 63L) {
  fs::dir_create(cache)
  if (is.null(gtf)) {
    gtf <- fs::path(cache, glue::glue("Arabidopsis_thaliana.TAIR10.{release}.gtf.gz"))
    # a cache name is declared before use: a link is not a cache hit, and the
    # download must not land on its target (ADR 0033)
    declared_path(gtf)
    if (!cache_present(gtf)) {
      url <- glue::glue(
        "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-{release}/gtf/",
        "arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.{release}.gtf.gz"
      )
      cli::cli_alert_info(gettext("Downloading the Ensembl Plants GTF into {.path {cache}}."))
      utils::download.file(url, gtf, mode = "wb", quiet = TRUE)
    }
  }
  out <- fs::path(cache, "Arabidopsis_thaliana.EnsDb.sqlite")
  # the built model is a cache too: a linked name is refused, not read (ADR 0033)
  declared_path(out)
  rlang::check_installed("ensembldb", reason = gettext("for an EnsDb gene model"))
  if (!cache_present(out)) {
    cli::cli_alert_info(gettext("Building the EnsDb (one-off) from {.file {fs::path_file(gtf)}}."))
    ensembldb::ensDbFromGtf(
      gtf = as.character(gtf), outfile = as.character(out),
      organism = "Arabidopsis_thaliana",
      genomeVersion = "TAIR10", version = release
    )
  }
  ensembldb::EnsDb(out)
}

# VariantAnnotation spells `predictCoding()`'s CONSEQUENCE in its own small
# vocabulary; map it onto the canonical Sequence-Ontology terms `SO_TERM_RANK`
# already ranks, so both annotation paths land on the same ladder.
VA_TO_SO <- c(
  "nonsense"       = "stop_gained",
  "nonsynonymous"  = "missense_variant",
  "synonymous"     = "synonymous_variant",
  "frameshift"     = "frameshift_variant",
  "stop codon"     = "stop_lost",
  "not translated" = "5_prime_UTR_variant",
  "spliceSite"     = "splice_region_variant"
)

# `predictCoding()`'s codon columns are an `XStringSet` on release and a
# list-like column (`AsIs` list, `CharacterList`) on newer Biostrings.  On an
# `XStringSet` `as.character()` is element-wise, on a list it deparses S4
# garbage, and `as_tibble()` drops the columns altogether on devel -- so read
# `mcols()` and coerce per element unless the column is already character.
codon_strings <- function(x) {
  if (is.character(x)) {
    return(x)
  }
  if (inherits(x, "XStringSet")) {
    return(as.character(x))
  }
  vapply(seq_along(x), function(i) as.character(x[[i]])[[1L]], character(1L))
}

# `locateVariants()` LOCATION -> SO term, used when no reference source is given
# (i.e. codon-level calls are impossible).
LOCATION_TO_SO <- c(
  coding       = "coding_sequence_variant",
  fiveUTR      = "5_prime_UTR_variant",
  threeUTR     = "3_prime_UTR_variant",
  intron       = "intron_variant",
  spliceSite   = "splice_region_variant",
  promoter     = "upstream_gene_variant",
  intergenic   = "intergenic_variant"
)

#' Align genome sequence names to a `TxDb`'s seqlevels
#'
#' A `TxDb` often names its seqlevels `1`..`5`/`Mt`/`Pt` while a genome uses
#' `Chr1`..`Chr5`/`ChrM`/`ChrC`.  This maps the genome names onto the `TxDb`
#' names using the package's `ATH_CHROM_MAP`, falling back to the names unchanged
#' (for genomes that already share the `TxDb` convention).
#' @keywords internal
#' @noRd
txdb_seqname_map <- function(chrom, txdb) {
  inv <- rlang::set_names(names(ATH_CHROM_MAP), ATH_CHROM_MAP) # values back to names
  txlev <- GenomeInfoDb::seqlevels(txdb)
  mapped <- dplyr::coalesce(unname(inv[chrom]), chrom)
  dplyr::if_else(mapped %in% txlev, mapped, chrom)
}

#' Annotate variants with a `TxDb` transcript model
#'
#' Fills the `consequence` column from the transcript model: a codon-level term
#' wins over the region term, and the string that came in with the record is kept
#' only where the model gives neither.
#'
#' `VariantAnnotation::locateVariants()` always runs (region of the gene
#' model); when a `seqsource` reference is supplied,
#' `VariantAnnotation::predictCoding()` also runs and provides the codon-level
#' term (`stop_gained`, `missense_variant`, `synonymous_variant`, ...), which is
#' the most discriminating thing `pick_target_snp()` can rank on.
#'
#' The input and output are the tidy variant table used across the package
#' (`chrom`, `pos`, `ref_genome` list-column of `c(ref, alt)`), so annotation is
#' just another step in the pipe:
#'
#' ```r
#' read_variants_vcf(vcf) |>
#'   annotate_variants(seqsource = marker_bsgenome()) |>
#'   pick_target_snp(genome, gene)
#' ```
#'
#' @param variants tidy variant tibble (see [read_variants_vcf()]).
#' @param txdb a `TxDb`; defaults to [marker_txdb()].
#' @param seqsource optional reference (`BSgenome` or a `DNAStringSet` whose
#'   seqlevels match the `TxDb`) enabling codon-level consequences; without it
#'   only the region of the gene model is derived.
#' @param gene optional gene filter (`$chrom`, `$start`, `$end`) to restrict the
#'   annotation to one locus.
#' @return `variants` with `consequence`, plus `gene_id` from the `TxDb` (and
#'   `codon_change` when `seqsource` is supplied).
#' @examples
#' \dontrun{
#' annotate_variants(
#'   read_variants_vcf(vcf),
#'   txdb = marker_txdb(), seqsource = marker_bsgenome()
#' )
#' }
#' @family annotation
#' @export
annotate_variants <- function(variants, txdb = NULL, seqsource = NULL, gene = NULL) {
  # `IRanges::IRanges(269745.5, width = 1)` is `269745-269745` with no warning,
  # so a fractional row would be annotated at a base the table does not name
  # (ADR 0045, 0084). Judge before the TxDb load: the refusal needs no model.
  bad <- bad_position(variants$pos)
  if (any(bad)) {
    i <- which(bad)[[1L]]
    abort_msg(gettextf(
      "Variant %d has a `pos` that is not a positive whole number (%s).",
      i, encodeString(as.character(variants$pos[[i]]))
    ))
  }
  # The documentation promises a locus filter, and a locus has bounds: the
  # model is only asked about the rows the caller kept (ADR 0084).
  if (!is.null(gene) && !is.null(gene$chrom)) {
    # A filter on a name that was not given matches nothing, and an empty
    # annotation table reads as a real answer (ADR 0121): refuse it here.
    gene_chrom <- ath_chrom(gene$chrom)
    if (length(gene_chrom) != 1L || is.na(gene_chrom)) {
      abort_msg(gettextf(
        "`gene$chrom` names no chromosome (%s).",
        encodeString(paste(as.character(gene$chrom), collapse = ""))
      ))
    }
    variants <- dplyr::filter(variants, .data$chrom == gene_chrom)
  }
  if (!is.null(gene) && (!is.null(gene$start) || !is.null(gene$end))) {
    if (
      (!is.null(gene$start) && bad_position(gene$start)) ||
        (!is.null(gene$end) && bad_position(gene$end))
    ) {
      abort_msg("`gene$start`/`gene$end` must be positive whole numbers.")
    }
    lo <- gene$start %||% 1L
    hi <- gene$end %||% Inf
    variants <- dplyr::filter(
      variants, .data$pos >= lo, .data$pos <= hi
    )
  }
  if (nrow(variants) == 0L) {
    return(variants)
  }

  load_namespace_quietly("VariantAnnotation", reason = "for structured annotation")
  txdb <- txdb %||% marker_txdb()

  refs <- purrr::map_chr(variants$ref_genome, 1L)
  alts <- purrr::map_chr(variants$ref_genome, 2L)
  gr <- GenomicRanges::GRanges(
    txdb_seqname_map(variants$chrom, txdb),
    IRanges::IRanges(as.integer(variants$pos), width = nchar(refs)),
    ref = refs, alt = alts
  )

  # VariantAnnotation/AnnotationDbi emit benign chatter here (out-of-bound
  # notes from a renamed seqinfo, `select()` progress); quieten it so the
  # returned table is the only output
  loc <- suppressWarnings(suppressMessages(
    VariantAnnotation::locateVariants(gr, txdb, VariantAnnotation::AllVariants())
  ))
  loc <- tibble::as_tibble(loc) |>
    dplyr::mutate(
      query = as.integer(.data$QUERYID),
      LOCATION = as.character(.data$LOCATION),
      GENEID = as.character(.data$GENEID)
    ) |>
    # one variant can sit in several transcripts; keep the most "coding" location
    dplyr::mutate(loc_rank = match(.data$LOCATION, names(LOCATION_TO_SO))) |>
    dplyr::arrange(.data$query, .data$loc_rank) |>
    dplyr::summarise(
      so_location = unname(LOCATION_TO_SO[utils::head(.data$LOCATION, 1L)]),
      gene_id = utils::head(.data$GENEID, 1L),
      .by = "query"
    )

  if (is.null(variants$consequence)) variants$consequence <- NA_character_
  out <- dplyr::mutate(variants, query = dplyr::row_number()) |>
    dplyr::left_join(loc, by = "query")

  # codon-level calls, when we have a reference to read codons from; they win
  # over the region-level term because they are the discriminating ones
  if (!is.null(seqsource)) {
    if (inherits(seqsource, "BSgenome")) {
      seqsource <- GenomeInfoDb::renameSeqlevels(seqsource, txdb_seqname_map(GenomeInfoDb::seqlevels(seqsource), txdb))
    }
    pc <- suppressWarnings(suppressMessages(
      VariantAnnotation::predictCoding(gr, txdb, seqsource,
        varAllele = Biostrings::DNAStringSet(alts)
      )
    ))
    mc <- S4Vectors::mcols(pc)
    coding <- tibble::tibble(
      query = as.integer(mc$QUERYID),
      CONSEQUENCE = as.character(mc$CONSEQUENCE),
      codon = paste0(codon_strings(mc$REFCODON), ">", codon_strings(mc$VARCODON))
    ) |>
      dplyr::arrange(.data$query) |>
      dplyr::summarise(
        so_codon = unname(VA_TO_SO[utils::head(.data$CONSEQUENCE, 1L)]),
        codon_change = paste(unique(.data$codon), collapse = ","),
        .by = "query"
      )
    out <- dplyr::left_join(out, coding, by = "query")
  } else {
    out$so_codon <- NA_character_
  }

  out |>
    dplyr::mutate(consequence = dplyr::coalesce(.data$so_codon, .data$so_location, .data$consequence)) |>
    dplyr::select(-"query", -"so_location", -"so_codon")
}

# Pull one attribute out of a GFF3 attributes column, preferring the human-readable
# keys in that order; `ID` (often a bare accession) is the last useful fallback.
gff_attribute <- function(attributes) {
  pick <- function(a) {
    parts <- strsplit(a, ";", fixed = TRUE)[[1L]]
    for (key in c("Name", "gene", "locus_tag", "ID")) {
      hit <- parts[startsWith(parts, paste0(key, "="))]
      if (length(hit)) {
        return(sub(paste0("^", key, "="), "", hit[[1L]]))
      }
    }
    NA_character_
  }
  vapply(attributes, pick, character(1L), USE.NAMES = FALSE)
}

#' Read a genome feature annotation for the plot feature track
#'
#' [plot_primers()] and `plot_marker_map()` draw an annotation row under the
#' assay.  That row wants a table with `start`/`end` (plus optional `strand`,
#' `name`) and a `chrom` column so the plot can pick the chromosome it is
#' drawing.  This reads either an NCBI `feature_table.txt(.gz)` or a GFF3 into
#' exactly that shape -- the annotation comes from the assembly's own file, not
#' from a hand-entered summary.
#'
#' The NCBI feature table already carries `chromosome` as `1`..`20`; a GFF3 that
#' names sequences by accession (e.g. `NC_016088.4`) needs `chrom_map` to reach
#' the genome's names.  Gzip is detected from the `.gz` suffix.
#'
#' @param path NCBI feature table or GFF3 path (optionally gzipped).
#' @param chrom optional chromosome name to keep (applied after `chrom_map`).
#' @param feature feature type to keep; `"gene"` by default.  `NULL` keeps every
#'   type the file carries (NCBI class or GFF3 type).
#' @param chrom_map optional named character vector translating file sequence
#'   names to the genome's names, as in [marker_genome()].
#' @return a tibble with `chrom`, `start`, `end`, `strand`, `name` and `type`.
#' @examples
#' gff <- withr::local_tempfile(fileext = ".gff3")
#' writeLines(
#'   c(
#'     "##gff-version 3",
#'     "Chr4\ttidymarkers\tgene\t2801\t2900\t.\t+\t.\tID=AT4G05320;Name=AT4G05320"
#'   ),
#'   gff
#' )
#' marker_features(gff)
#' @family annotation
#' @export
marker_features <- function(path, chrom = NULL, feature = "gene", chrom_map = NULL) {
  path <- reader_path(path, "GFF")
  open_con <- function() if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  read_head <- function(n) {
    con <- open_con()
    on.exit(close(con))
    readLines(con, n = n)
  }
  read_has_record <- function() {
    con <- open_con()
    on.exit(close(con))
    repeat {
      line <- readLines(con, n = 1L, warn = FALSE)
      if (!length(line)) {
        return(FALSE)
      }
      if (nzchar(trimws(line)) && !startsWith(line, "#")) {
        return(TRUE)
      }
    }
  }

  head_lines <- read_head(60L)
  # The NCBI table's first line is its header, `# feature<TAB>class<TAB>...`;
  # everything else with tabs in the first lines is read as GFF3.
  is_ncbi <- any(grepl("^#?\\s*feature\\tclass\\t", head_lines))

  if (is_ncbi) {
    con <- open_con()
    on.exit(close(con))
    d <- utils::read.delim(
      con,
      header = TRUE, sep = "\t", quote = "", comment.char = "",
      check.names = FALSE, stringsAsFactors = FALSE
    )
    keep <- if (is.null(feature)) rep(TRUE, nrow(d)) else d[[1L]] == feature
    d <- d[keep, , drop = FALSE]
    chrom_v <- d[["chromosome"]]
    start_v <- d[["start"]]
    end_v <- d[["end"]]
    strand_v <- d[["strand"]]
    type_v <- d[[1L]]
    # a gene's symbol is the label a reader recognises; its `name` is the free
    # text description and is the fallback when no symbol was assigned
    name_v <- as.character(d[["name"]])
    symbol_v <- d[["symbol"]]
    if (!is.null(symbol_v)) {
      has_symbol <- !is.na(symbol_v) & nzchar(symbol_v)
      name_v[has_symbol] <- as.character(symbol_v[has_symbol])
    }
  } else {
    # A GFF3 names its format on a `##gff-version` line; a file that names
    # neither a format nor one feature line is not a feature table (ADR 0137).
    named <- read_has_record()
    if (!named && !any(grepl("^##gff-version", head_lines))) {
      abort_msg("{.path {path}} names no feature line; a file with no record is refused.")
    }
    if (named) {
      con <- open_con()
      on.exit(close(con))
      d <- utils::read.delim(
        con,
        header = FALSE, sep = "\t", quote = "", comment.char = "#",
        stringsAsFactors = FALSE, fill = TRUE
      )
    } else {
      # the format is declared and no feature is: the file still has its columns
      d <- as.data.frame(matrix(character(0), nrow = 0L, ncol = 9L))
    }
    if (named && ncol(d) < 9L) {
      abort_msg("{.path {path}} is neither an NCBI feature table nor a 9-column GFF3.")
    }
    keep <- if (is.null(feature)) rep(TRUE, nrow(d)) else d[[3L]] == feature
    d <- d[keep, , drop = FALSE]
    chrom_v <- d[[1L]]
    start_v <- d[[4L]]
    end_v <- d[[5L]]
    strand_v <- d[[7L]]
    type_v <- d[[3L]]
    name_v <- gff_attribute(d[[9L]])
  }

  bad <- bad_position(start_v) | bad_position(end_v)
  if (any(bad)) {
    abort_msg("`path` has a start/end that is not a positive whole number (row {which(bad)[1L]}).")
  }
  inverted <- as.integer(start_v) > as.integer(end_v)
  if (any(inverted)) {
    abort_msg("`path` has a start greater than its end (row {which(inverted)[1L]}).")
  }

  out <- tibble::tibble(
    chrom = as.character(chrom_v),
    start = as.integer(start_v),
    end = as.integer(end_v),
    strand = as.character(strand_v),
    name = as.character(name_v),
    type = as.character(type_v)
  )
  if (!is.null(chrom_map)) {
    out$chrom <- dplyr::coalesce(unname(chrom_map[out$chrom]), out$chrom)
  }
  chrom <- check_chrom_name(chrom)
  if (!is.null(chrom)) {
    out <- out[!is.na(out$chrom) & out$chrom == as.character(chrom), , drop = FALSE]
  }
  out
}
