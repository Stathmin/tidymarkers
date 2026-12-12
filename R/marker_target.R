# =============================================================================
#  marker_target.R  --  sequence retrieval, target SNP choice
# =============================================================================
# =============================================================================
#  1. Sequence retrieval
# =============================================================================

#' Which Ensembl refusals a retry can clear
#'
#' Ensembl answers `403` when a client exceeds its rate limit ("overuse of the
#' service"), not only `429`, so a retry set that omits it turns a throttle into
#' a hard failure. `httr2`'s default set is `429`/`503` only, and passing a
#' predicate *replaces* that default, hence the explicit transient codes.
#' @noRd
ensembl_transient <- function(resp) {
  httr2::resp_status(resp) %in% c(403L, 408L, 429L, 500L, 502L, 503L, 504L)
}

#' Perform an Ensembl REST request (JSON, retry, throttle, user agent)
#'
#' Ensembl asks for a descriptive `User-Agent` and enforces roughly 15 requests
#' per second, so requests are throttled and retried with backoff.
#' @noRd
ensembl_perform <- function(req) {
  req |>
    httr2::req_headers(`Content-Type` = "application/json") |>
    httr2::req_user_agent("tidymarkers") |>
    httr2::req_throttle(rate = 15) |>
    httr2::req_retry(
      max_tries = 5L, backoff = ~3, is_transient = ensembl_transient
    ) |>
    httr2::req_perform()
}

#' Fetch a gene record from Ensembl Plants REST (cached on disk)
#' @param gene_id Ensembl gene id (e.g. `"AT4G00650"`).
#' @param species Ensembl species name.
#' @param cache cache directory.
#' @return a one-row tibble (`gene_id`, `symbol`, `chrom`, `start`, `end`,
#'   `strand`, `description`).
#' @examples
#' \dontrun{
#' ensembl_gene("AT4G00650")
#' }
#' @family input
#' @export
ensembl_gene <- function(gene_id, species = "arabidopsis_thaliana",
                         cache = marker_cache_dir()) {
  fs::dir_create(cache)
  path <- fs::path(cache, glue::glue("{species}_{gene_id}.json"))
  if (!cache_present(path)) {
    # the name is declared before the request: a link is not a cache hit, and
    # the download must not land on its target (ADR 0033)
    declared_path(path)
    resp <- httr2::request("https://rest.ensembl.org") |>
      httr2::req_url_path_append("lookup", "id", gene_id) |>
      httr2::req_url_query(expand = 1) |>
      ensembl_perform()
    readr::write_lines(httr2::resp_body_string(resp), path)
  }
  j <- jsonlite::fromJSON(readr::read_file(path), simplifyDataFrame = FALSE)
  need_cols(
    j, c("id", "seq_region_name", "start", "end", "strand"),
    arg = "record",
    i = gettext("The Ensembl REST schema may have changed.")
  )
  # The record is a trust boundary, not a schema guarantee: `as.integer()` of
  # `268901.5` is `268901`, so a changed schema or a proxied response would
  # move the gene's window without a message (ADR 0045, 0083).
  if (bad_position(j$start) || bad_position(j$end)) {
    abort_msg(gettextf(
      "Ensembl record %s has a start/end that is not a positive whole number (%s, %s).",
      j$id, encodeString(as.character(j$start)), encodeString(as.character(j$end))
    ))
  }
  if (!is_whole_number(j$strand, min = -1L, max = 1L)) {
    abort_msg(gettextf(
      "Ensembl record %s has a strand that is not -1, 0 or 1 (%s).",
      j$id, format(j$strand)
    ))
  }
  # `need_cols()` passes a JSON key whose value is `null` (the name is there,
  # the value is not), and a blank name normalised to the contig "Chr": a
  # record with no chromosome is refused, as the VCF readers already do
  # (ADR 0121).
  chrom <- ath_chrom(j$seq_region_name)
  if (!length(chrom) || is.na(chrom)) {
    abort_msg(gettextf(
      "Ensembl record %s has no chromosome name (%s).",
      j$id, encodeString(paste(as.character(j$seq_region_name), collapse = ""))
    ))
  }
  tibble::tibble(
    gene_id = j$id, symbol = j$display_name %||% j$id,
    chrom = chrom,
    start = as.integer(j$start), end = as.integer(j$end),
    strand = as.integer(j$strand),
    description = j$description %||% NA_character_
  )
}

#' Natural variants overlapping a region, from Ensembl Plants (1001 Genomes)
#'
#' Returns `id`, `chrom`, `pos`, `ref_genome` (the allele vector) and
#' `consequence` -- the Ensembl/Sequence-Ontology term(s).  The `overlap/region`
#' endpoint does **not** provide a VEP `impact` column, so [pick_target_snp()]
#' ranks on the SO terms; a table you build yourself with an `impact` column is
#' also accepted.
#' @param chrom,start,end region to fetch (chromosome is normalised).
#' @param species,cache as in [ensembl_gene()].
#' @return a tibble of variants (`id`, `chrom`, `pos`, `ref_genome`,
#'   `consequence`), one row per record.
#' @examples
#' \dontrun{
#' ensembl_variants("Chr4", 268901, 271503)
#' }
#' @family input
#' @export
ensembl_variants <- function(chrom, start, end,
                             species = "arabidopsis_thaliana",
                             cache = marker_cache_dir()) {
  # The region is an argument, not a response: `start`/`end` become a REST path
  # AND a cache file name before any server sees them.  Unjudged, `268901.9`
  # asked Ensembl for `4:268901.9-271503` (a 400 that named no argument) and
  # cached the answer under a key no whole-bound call can ever hit.  The same
  # rule as `genome_seq()`/`normalise_region()`: whole, positive, ordered
  # (ADR 0071, 0116).
  chrom <- check_chrom_name(chrom)
  if (is.null(chrom)) {
    abort_msg("`chrom` must be one chromosome name.")
  }
  start <- check_coord(start, "start")
  end <- check_coord(end, "end")
  if (start > end) {
    abort_msg("`start` ({start}) must not be past `end` ({end}).")
  }
  fs::dir_create(cache)
  region <- glue::glue("{sub('^Chr', '', chrom)}:{start}-{end}")
  path <- fs::path(cache, glue::glue("{species}_var_{region}.json"))
  if (!cache_present(path)) {
    # same rule as the gene cache: declare before the request (ADR 0033)
    declared_path(path)
    resp <- httr2::request("https://rest.ensembl.org") |>
      httr2::req_url_path_append("overlap", "region", species, region) |>
      httr2::req_url_query(feature = "variation") |>
      ensembl_perform()
    readr::write_lines(httr2::resp_body_string(resp), path)
  }
  df <- jsonlite::fromJSON(readr::read_file(path)) |> tibble::as_tibble()
  need_cols(
    df, c("id", "seq_region_name", "start", "alleles"),
    arg = "response",
    i = gettext("The Ensembl REST schema may have changed.")
  )
  if (!"consequence_type" %in% names(df)) df$consequence_type <- NA_character_
  # same trust boundary as `ensembl_gene()`: `"268901.9"` and `268901.9` both
  # cast to `268901` and would place the variant at another locus (ADR 0083)
  bad <- bad_position(df$start)
  if (any(bad)) {
    i <- which(bad)[[1L]]
    abort_msg(gettextf(
      "Ensembl variant %s has a start that is not a positive whole number (%s).",
      df$id[[i]], encodeString(as.character(df$start[[i]]))
    ))
  }
  # the same refusal as `ensembl_gene()`: a record with no chromosome name used
  # to normalise to the contig "Chr" and enter the variant table (ADR 0121)
  bad_chrom <- is.na(ath_chrom(df$seq_region_name))
  if (any(bad_chrom)) {
    i <- which(bad_chrom)[[1L]]
    abort_msg(gettextf(
      "Ensembl variant %s has no chromosome name (%s).",
      df$id[[i]], encodeString(as.character(df$seq_region_name[[i]]))
    ))
  }
  df |>
    dplyr::transmute(
      id = .data$id, chrom = ath_chrom(.data$seq_region_name),
      pos = as.integer(df$start), ref_genome = .data$alleles,
      consequence = .data$consequence_type
    )
}

#' Extract a DNA window centred on a SNP as a DNAString
#'
#' The window is copied into a standalone `DNAString`: `subseq()` of a
#' `DNAStringSet` keeps a reference to the genome-wide shared pool, which would
#' otherwise bloat anything we serialise (e.g. the saved assay).
#' @param genome DNAStringSet.
#' @param chrom chromosome name.
#' @param pos variant position, as one positive whole number.
#' @param flank window half-width (bp).
#' @return a list with `seq` (the window as a standalone `DNAString`) and
#'   `snp_i` (the variant's coordinate within it).
#' @examples
#' g <- Biostrings::DNAStringSet(c(Chr1 = "ACGTACGTACGTACGTACGTACGTACGT"))
#' snp_template(g, "Chr1", 10L, flank = 5L)
#' @family input
#' @export
snp_template <- function(genome, chrom, pos, flank = 150L) {
  flank <- check_base_pairs(flank, "flank")
  # `as.integer(pos)` truncated a fractional locus, so the window (and every
  # designer using it) was built for a different SNP than the table named
  # (ADR 0060).  Name the coordinate before the window is cut.
  pos <- check_coord(pos, "pos")
  # a target nearer an end than `flank` gets the window it has: asking for
  # coordinates past the sequence raises, and a clipped window is still a window
  len <- genome_length(genome, chrom)
  lo <- max(1L, as.integer(pos) - flank)
  hi <- min(len, as.integer(pos) + flank)
  seq <- get_region(genome, chrom, lo, hi)
  seq <- Biostrings::DNAString(as.character(seq))
  list(seq = seq, snp_i = as.integer(pos) - lo + 1L)
}

#' GC fraction of the flanks on each side of the SNP (EasyKASP direction hint)
#'
#' EasyKASP chooses the read direction by flank GC: it prefers the side whose
#' +/-`flank` bases sit closest to 45%.  Returned here as a diagnostic.
#' @param genome DNAStringSet.
#' @param chrom chromosome name.
#' @param pos variant position, as one positive whole number.
#' @param flank bases to look at on each side, as a positive whole number.
#' @return a tibble with `side` (`upstream`/`downstream`), `gc` and
#'   `distance_to_45`.
#' @examples
#' g <- Biostrings::DNAStringSet(c(Chr1 = "ACGTACGTACGTACGTACGTACGTACGT"))
#' strand_gc_hint(g, "Chr1", 15L, flank = 5L)
#' @family design
#' @export
strand_gc_hint <- function(genome, chrom, pos, flank = 25L) {
  # a fractional coordinate reached `get_region()` and was reported as `start`
  # or `end`, not as the argument the caller named (ADR 0060)
  pos <- check_coord(pos, "pos")
  flank <- check_base_pairs(flank, "flank")
  up <- as.character(get_region(genome, chrom, max(1L, pos - flank), pos - 1L))
  dn <- as.character(get_region(genome, chrom, pos + 1L, pos + flank))
  tibble::tibble(side = c("upstream", "downstream"), gc = c(gc_frac(up), gc_frac(dn))) |>
    dplyr::mutate(distance_to_45 = abs(.data$gc - 0.45))
}

#' Map Ensembl consequence/impact to a design priority (lower = preferred)
#'
#' If an Ensembl VEP `impact` is available it wins (the standard HIGH/MODERATE/
#' LOW/MODIFIER severity ladder in `IMPACT_RANK`).  Otherwise the consequence
#' string is split on commas and matched against the canonical SO terms in
#' `SO_TERM_RANK` by *full token* (not substring), taking the most severe; terms
#' with no known rank (and `NA`s) fall back to `SO_RANK_OTHER`.
#' @keywords internal
#' @noRd
so_rank <- function(consequence, impact = NULL) {
  term_rank <- purrr::map_int(consequence, function(x) {
    toks <- stringr::str_trim(stringr::str_split(x, ",")[[1L]])
    r <- SO_TERM_RANK[toks]
    r <- r[!is.na(r)]
    if (length(r)) min(unname(r)) else SO_RANK_OTHER
  })
  if (is.null(impact)) {
    return(term_rank)
  }
  impact_rank <- unname(IMPACT_RANK[match(toupper(impact), names(IMPACT_RANK))])
  dplyr::coalesce(impact_rank, term_rank)
}

#' 3'-seed sequence of a would-be AS primer anchored at a variant
#'
#' `NA` if the seed would run off the sequence.
#' @keywords internal
#' @noRd
seed_seq <- function(genome, chrom, pos, ref_len, strand, k = SEED_K) {
  n <- genome_length(genome, chrom)
  anchor <- as_anchor(pos, ref_len, strand)
  lo <- if (identical(strand, "+")) anchor - k + 1L else anchor
  hi <- if (identical(strand, "+")) anchor else anchor + k - 1L
  if (lo < 1L || hi > n) {
    return(NA_character_)
  }
  seg <- get_region(genome, chrom, lo, hi)
  if (identical(strand, "+")) {
    as.character(seg)
  } else {
    as.character(Biostrings::reverseComplement(seg))
  }
}


#' Choose a designable target variant from a variant table
#'
#' Keeps variants we can actually design on: a biallelic substitution block whose
#' REF and ALT are ACGT-only strings of *equal* length (SNP or MNP).  Indels and
#' multi-allelic records are left for a dedicated engine and are not silently
#' forced into a substitution.
#'
#' @section Selection policy:
#' Among the designable substitutions the best one is picked by, in order:
#' 1. the cleanest AS 3' window (`n_3p`, best of the two orientations);
#' 2. consequence severity -- the Ensembl VEP `impact` column if the table has it,
#'    otherwise the canonical SO terms in `SO_TERM_RANK` (`missense_variant`, ...);
#' 3. a transition (A>G / C>T) over a transversion;
#' 4. 3'-seed specificity (`seed_hits`, best of the two strands) -- a *partial*
#'    tie-break, because the genome-wide scan runs only on the best
#'    `specificity_candidates` loci and every other candidate has `seed_hits =
#'    NA`; `NA` means *not screened*, not *not specific*;
#' 5. the leftmost position.
#' Every substitution is separable by its 3'-terminal base, including the
#' transversions A/T and C/G (their wrong-template mismatch is a strong
#' *same-base* pair).  The weak case is the G:T / A:C *wobble* (transitions), a
#' soft penalty carried by [wobble_mismatch()], not a reason to skip a site.
#' The genome-wide seed scan runs only on the best `specificity_candidates` loci,
#' so `seed_hits` is `NA` outside that shortlist and must not be used as a
#' complete ranking key.
#'
#' @param variants variant table (Ensembl REST shape).
#' @param genome DNAStringSet.
#' @param gene one-row gene record.
#' @param clean_3p number of flanking bases of the AS primer that should be free
#'   of *other* variants, as one positive whole number of nucleotides.  Because
#'   the AS primer may be placed on either strand,
#'   the "clean" count is the best (smallest) of the two orientations: the chosen
#'   variant just has to be clean in *at least one* direction.
#' @param specificity_candidates how many top-ranked loci to check for 3'-seed
#'   specificity.  The seed scan is genome-wide, so only this many of the best
#'   candidates (by the other criteria) are checked, as one non-negative whole
#'   number; set `0` to skip it.  Loci
#'   outside the shortlist keep `seed_hits = NA`, which sorts last (an unscreened
#'   row can never outrank a screened one) but means *not screened*, not *not
#'   specific*.
#' @param BPPARAM optional `BiocParallel` backend for the seed scan (split by
#'   chromosome, see [specificity_seed()]).
#' @param scheme optional marker scheme to require (see [marker_schemes()]).  When
#'   given, ranked candidates are designed one by one with that scheme's engine
#'   (`marker_design_at()`) and the first *designable* one is returned - "doomed"
#'   depends on the marker type, so a KASP-doomed locus may still make a CAPS or
#'   ARMS marker.  `NULL` keeps the plain best-by-criteria pick.
#' @param max_tries how many ranked candidates to try when `scheme` is given,
#'   as one positive whole number.
#' @return a one-row tibble for the chosen variant (`id`, `chrom`, `pos`,
#'   `consequence`, `ref`, `alt`, `ref_len`, `transition`, `n_3p`, `seed_hits`);
#'   with `scheme`, the designed marker is attached as the `"marker"` attribute.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' # the 8 kb example region fits in memory, so the seed scan needs no index
#' region <- Biostrings::DNAStringSet(c(
#'   Chr4 = as.character(genome_seq(genome, "Chr4", 1L, genome_length(genome, "Chr4")))
#' ))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' variants <- tibble::tibble(
#'   id = "v1", chrom = loci$chrom, pos = loci$pos,
#'   ref_genome = list(c(loci$ref, loci$alt)), consequence = "synonymous_variant"
#' )
#' gene <- tibble::tibble(chrom = loci$chrom)
#' pick_target_snp(variants, region, gene, specificity_candidates = 0L)
#' # a target that designs specifically as a CAPS marker:
#' pick_target_snp(variants, region, gene, scheme = "caps")
#' @family design
#' @export
pick_target_snp <- function(variants, genome, gene, clean_3p = 5L,
                            specificity_candidates = 10L, BPPARAM = NULL,
                            scheme = NULL, max_tries = 10L) {
  call <- sys.call()
  if (contracts_enabled()) {
    # checked before the first dereference below (`ref_genome`/`chrom` are read
    # immediately, so a malformed table would otherwise fail downstream)
    marker_contract(
      is.data.frame(variants) && all(c("chrom", "pos", "ref_genome") %in% names(variants)),
      gettext("Contract violated in pick_target_snp: `variants` is not a variant table with chrom/pos/ref_genome"),
      call = call
    )
    marker_contract(
      !is.null(gene) && !is.null(gene$chrom),
      gettext("Contract violated in pick_target_snp: `gene` names no chromosome"),
      call = call
    )
    marker_contract(
      !is.null(genome),
      gettext("Contract violated in pick_target_snp: no genome supplied"),
      call = call
    )
  }
  # IRanges cast `clean_3p` and `as.integer()` cast `max_tries`; a fractional
  # `specificity_candidates` reached dplyr's own "`n` must be a round number"
  # (ADR 0061).  Name the tuning counts before the scan.
  clean_3p <- check_nucleotide_length(clean_3p, "clean_3p")
  specificity_candidates <- check_scan_radius(
    specificity_candidates, "specificity_candidates",
    min = 0L
  )
  max_tries <- check_scan_radius(max_tries, "max_tries", min = 1L)

  # REF length comes from the VCF (its first allele); the reference bases are
  # then read from the genome, which is the truth we design against.
  v <- variants |>
    dplyr::mutate(
      ref_len = purrr::map_int(.data$ref_genome, ~ nchar(.x[1L])),
      ref = purrr::pmap_chr(
        list(.data$chrom, .data$pos, .data$ref_len),
        function(ch, p, n) as.character(get_region(genome, ch, p, p + n - 1L))
      ),
      # exactly one non-reference allele of the SAME length, else NA (dropped
      # below): a silent "first of several" choice would pick an arbitrary ALT,
      # and unequal lengths are indels, handled separately.
      alt = purrr::map2_chr(.data$ref_genome, .data$ref, function(alleles, ref) {
        other <- setdiff(alleles, ref)
        if (length(other) == 1L && nchar(other) == nchar(ref)) other else NA_character_
      })
    ) |>
    dplyr::filter(
      !is.na(.data$alt),
      stringr::str_detect(.data$ref, "^[ACGT]+$"),
      stringr::str_detect(.data$alt, "^[ACGT]+$")
    )
  if (nrow(v) == 0L) abort_msg("No usable substitution variant (SNP/MNP) left after filtering.")

  # every variant of the gene (incl. indels): used to penalise targets whose AS
  # 3' neighbourhood is itself variable (breaks allele specificity across lines)
  allpos <- variants$pos[variants$chrom == gene$chrom]

  # Ensembl VEP IMPACT, when the table carries it, is the library-defined
  # severity ladder; otherwise so_rank() falls back to the SO terms.  (`v[[..]]`
  # is NULL when the column is absent.)
  impact <- v[["impact"]]
  # optional population frequency: prefer the more informative (higher-MAF) locus
  # as a tie-break; absent, `maf` is all `NA` and changes nothing.  `pmin(pf,
  # 1 - pf)` is a MAF only for a proportion: a percent table inverted the
  # tie-break (5 beat 50) and no later seam reads this column (ADR 0087).  An
  # absent value stays absent; only a present one outside the domain refuses.
  pf <- v[["pop_freq"]]
  pf_bad <- if (is.null(pf)) NULL else bad_proportion(pf)
  if (any(pf_bad)) {
    abort_msg(paste0(
      "`pop_freq` must be one frequency in [0, 1] per variant; row ",
      which(pf_bad)[[1L]], " is ", format(pf[pf_bad][[1L]]), "."
    ))
  }

  ranked <- v |>
    dplyr::mutate(
      transition = .data$ref_len == 1L &
        paste0(.data$ref, .data$alt) %in% c("AG", "GA", "CT", "TC"),
      rank = so_rank(.data$consequence, impact),
      maf = if (is.null(pf)) NA_real_ else pmin(pf, 1 - pf),
      # best-case (either strand) count of other variants in the AS 3' window,
      # vectorised over the whole variant table (IRanges).  The windows sit
      # strictly outside the variant block, so the target cannot count itself.
      n_3p = pmin(
        IRanges::countOverlaps(
          IRanges::IRanges(.data$pos - clean_3p + 1L, .data$pos - 1L),
          IRanges::IRanges(allpos, allpos)
        ),
        IRanges::countOverlaps(
          IRanges::IRanges(.data$pos + .data$ref_len, .data$pos + .data$ref_len + clean_3p - 2L),
          IRanges::IRanges(allpos, allpos)
        )
      )
    ) |>
    dplyr::arrange(.data$n_3p, .data$rank, dplyr::desc(.data$transition), dplyr::desc(.data$maf), .data$pos)

  # among the best candidates, prefer the most specific AS 3'-seed (best of the
  # two strands).  The genome-wide scan is one [specificity_seed()] call over
  # both strands' seeds of the whole shortlist, so it can fan out by chromosome.
  short <- dplyr::slice_head(ranked, n = max(1L, specificity_candidates))
  if (specificity_candidates > 0L) {
    short <- dplyr::mutate(short, candidate = dplyr::row_number())
    # one seed per candidate per strand; a stable key carries it through the scan
    seed_tbl <- tidyr::crossing(candidate = short$candidate, strand = c("+", "-")) |>
      dplyr::mutate(
        seed = purrr::pmap_chr(
          list(
            short$chrom[.data$candidate], short$pos[.data$candidate],
            short$ref_len[.data$candidate], .data$strand
          ),
          function(ch, p, rl, st) seed_seq(genome, ch, p, rl, st)
        ),
        key = paste0(.data$candidate, .data$strand)
      ) |>
      dplyr::filter(!is.na(.data$seed))
    if (nrow(seed_tbl) > 0L) {
      seed_tbl <- specificity_of(rlang::set_names(seed_tbl$seed, seed_tbl$key), genome,
        BPPARAM = BPPARAM
      ) |>
        dplyr::select(key = "primer", "hits") |>
        dplyr::right_join(seed_tbl, by = "key")
    } else {
      seed_tbl$hits <- integer()
    }
    # seed specificity breaks ties among otherwise comparable loci (it does not
    # outrank the biological/chemical preferences above); best of the two strands
    short <- seed_tbl |>
      dplyr::summarise(seed_hits = min(.data$hits), .by = "candidate") |>
      dplyr::right_join(short, by = "candidate")
  } else {
    short$candidate <- seq_len(nrow(short))
    short$seed_hits <- NA_integer_
  }
  short <- dplyr::arrange(
    short,
    .data$n_3p, .data$rank, dplyr::desc(.data$transition),
    dplyr::desc(.data$maf), .data$seed_hits, .data$pos
  )
  best <- short |>
    dplyr::slice(1L) |>
    dplyr::select(-"rank", -"ref_genome", -"maf", -"candidate")
  if (is.null(scheme)) {
    return(contract_target_row(best, call))
  }
  # "doomed" depends on the marker type: walk the ranked candidates until the
  # scheme can actually design one (an assay, a CAPS or an ARMS marker each have
  # their own way of failing)
  cand <- dplyr::slice_head(short, n = max(1L, as.integer(max_tries)))
  for (i in seq_len(nrow(cand))) {
    snp <- tibble::tibble(
      chrom = cand$chrom[i], pos = cand$pos[i], ref = cand$ref[i], alt = cand$alt[i]
    )
    marker <- tryCatch(
      suppressWarnings(marker_design_at(genome, snp, scheme, variants = variants, BPPARAM = BPPARAM)),
      error = function(e) NULL
    )
    if (is_target_designable(marker)) {
      out <- dplyr::select(cand[i, ], -"rank", -"ref_genome", -"maf", -"candidate")
      attr(out, "marker") <- marker
      return(contract_target_row(out, call))
    }
  }
  cli::cli_warn(c(
    gettext("No ranked target is designable for scheme {scheme} ({nrow(cand)} tried)."),
    i = gettext("returning the best-ranked target, whose design may be doomed.")
  ))
  contract_target_row(best, call)
}

# =============================================================================
#  MarkerContext seam (ROADMAP ZA2)
# =============================================================================
#  `marker_run_context()` is the single object the design seam reads: the genome
#  the target is anchored to, plus the optional variant table,
#  population/haplotype table, reaction conditions and engines.  The public
#  `marker_context()` name remains the plan-layer grammar constructor in
#  marker_plan.R; this is deliberately a different interface.
#
#  Invariants:
#  * `variants`/`haplotypes` are stored exactly as supplied (no normalisation
#    until `marker_attach_haplotypes()` aligns them to a target);
#  * a missing population stays `NULL` - its frequency is `NA`, never 1.
# =============================================================================

#' A marker run context
#'
#' Bundles what a design run needs besides the target itself.  `population` is
#' the tidy haplotype table (`haplotype`, `freq`, `chrom`, `pos`, `ref`, `alt`)
#' used by [marker_attach_haplotypes()]; `conditions` and `engines` are carried
#' for the reaction/engine seams.
#' @param genome a `marker_genome` or `DNAStringSet`, or `NULL`.
#' @param variants optional variant table.
#' @param population optional population/haplotype table.
#' @param haplotypes alias for a haplotype table when `population` is absent.
#' @param conditions optional [reaction_conditions()].
#' @param engines optional [marker_engines()].
#' @param options free-form run options.
#' @return a classed `marker_run_context` list.
#' @examples
#' ctx <- marker_run_context(options = list(cores = 2L))
#' ctx$options$cores
#' @family plan
#' @export
marker_run_context <- function(genome = NULL, variants = NULL, population = NULL,
                               haplotypes = NULL, conditions = NULL, engines = NULL,
                               options = list()) {
  # a haplotype table is the population in the current vocabulary; keep the
  # supplied table unchanged and let marker_attach_haplotypes() validate it.
  if (is.null(haplotypes) && is_haplotype_table(population)) {
    haplotypes <- population
  }
  structure(
    list(
      genome = genome,
      variants = variants,
      population = population,
      haplotypes = haplotypes,
      conditions = conditions,
      engines = engines,
      options = options
    ),
    class = "marker_run_context"
  )
}

is_haplotype_table <- function(x) {
  is.data.frame(x) && all(c("haplotype", "freq") %in% names(x))
}


#' Resolve a context's variant/haplotype inputs for one design call
#' @keywords internal
#' @noRd
marker_run_context_args <- function(context, variants = NULL, haplotypes = NULL) {
  if (is.null(context)) {
    return(list(variants = variants, haplotypes = haplotypes))
  }
  if (inherits(context, "marker_layer")) {
    abort_msg(
      "`context` is a marker_plan() layer; pass marker_run_context(genome, ...) instead."
    )
  }
  if (!inherits(context, "marker_run_context")) {
    abort_msg("`context` must be a marker_run_context() object.")
  }
  list(
    variants = variants %||% context$variants,
    haplotypes = haplotypes %||% context$haplotypes
  )
}

#' Put a locus on the genome's plus strand
#'
#' A target may write its `ref`/`alt` on either strand (`strand` column); the
#' genome and every designer read the plus strand.  A minus-strand locus is
#' therefore reverse-complemented once, here, before any scheme sees it.  Without
#' this step the `strand` column would name an orientation the design ignores
#' (ROADMAP ZW0).
#' @param snp a one-row target tibble (`chrom`, `pos`, `ref`, `alt`, optional
#'   `strand`).
#' @return `snp`, with a plus-strand `strand` and complemented alleles when the
#'   input was on the minus strand.
#' @keywords internal
#' @noRd
normalise_locus_strand <- function(snp) {
  if (is.null(snp) || nrow(snp) != 1L || !"strand" %in% names(snp)) {
    return(snp)
  }
  strand <- as.character(snp$strand[[1L]])
  check_strands(strand, "strand")
  if (!identical(strand, "-")) {
    return(snp)
  }
  rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
  ref <- as.character(snp$ref[[1L]])
  snp$ref <- rc(ref)
  snp$alt <- rc(as.character(snp$alt[[1L]]))
  if (!is.null(snp$alt2) && !is.na(snp$alt2[[1L]])) {
    snp$alt2 <- rc(as.character(snp$alt2[[1L]]))
  }
  # a variant's anchor is its last plus-strand base, so a multi-base REF shifts
  snp$pos <- as.integer(snp$pos[[1L]]) + nchar(ref) - 1L
  snp$strand <- "+"
  snp
}

#' Split design knobs into the ones a scheme's designer accepts and the rest
#'
#' A `...` designer accepts every knob.  A designer without `...` accepts only
#' the names it declares; the rest are returned as `unsupported`, so the caller
#' can name them instead of dropping them silently (wave 2026-12-12 #3).
#' @param scheme a scheme id (see [marker_schemes()]).
#' @param dots a named list of design knobs.
#' @param designer the resolved designer (default: `scheme_designer(scheme)`).
#' @return a list: `used` (the knobs to pass) and `unsupported` (their names).
#' @keywords internal
#' @noRd
design_knobs_for <- function(scheme, dots, designer = scheme_designer(scheme)) {
  if (is.null(designer) || !length(dots)) {
    return(list(used = dots, unsupported = character(0)))
  }
  fm <- names(formals(designer))
  if ("..." %in% fm) {
    return(list(used = dots, unsupported = character(0)))
  }
  keep <- names(dots) %in% fm
  list(used = dots[keep], unsupported = names(dots)[!keep])
}

#' Design a target with one scheme's engine (for designability checks)
#'
#' "Doomed" is not one thing: a SNP may be undesignable as a KASP but fine as a
#' CAPS or ARMS marker.  This dispatches to the scheme's designer so
#' [pick_target_snp()] can walk candidates until one actually designs.
#' @param context optional [marker_run_context()] supplying `variants`/`haplotypes`;
#'   an explicit argument wins over the context.
#' @keywords internal
#' @noRd
marker_design_at <- function(genome, snp, scheme, variants = NULL, haplotypes = NULL,
                             BPPARAM = NULL, ..., context = NULL,
                             designer = NULL, preset = NULL) {
  snp <- normalise_locus_strand(snp)
  ctx <- marker_run_context_args(context, variants, haplotypes)
  variants <- ctx$variants
  haplotypes <- ctx$haplotypes
  # the run's engines travel with the design, so a designer consults the
  # capability table the caller supplied rather than probing the tool itself
  engines <- if (inherits(context, "marker_run_context")) context$engines else NULL
  # `primer` is deliberately absent: it is not a genotyping chemistry (no allele
  # is read) but the marker-agnostic "any primer pair" QC subset, so it has no
  # locus-level designer and is documentation-only (C13).  Its criteria remain
  # evaluable - marker_design_checks(assay, scheme = "primer") and
  # marker_decision_graph(scheme = "primer") work on any assembled pair - they just
  # are not a marker the rescue ladder can return.
  # one resolver for the built-in and discovered designers (see
  # scheme_designer()); the shared context is passed only to a designer that
  # declares it, so an existing scheme's designer never sees an extra argument
  # one id, by shape too: switch() would answer a vector with a base error
  check_scheme_id(scheme)
  resolved <- resolve_scheme(scheme)
  scheme <- resolved$scheme
  # a deprecated id names a target kind and/or a preset as well as the chemistry
  if (!is.null(resolved$kind) && !"kind" %in% names(snp)) {
    snp$kind <- resolved$kind
  }
  if (!is.null(resolved$preset) && is.null(preset)) {
    preset <- resolved$preset
  }
  # `lax` is a preset of the KASP chemistry, not its own scheme: the relaxed
  # haplotype engine is the same design under a different ladder
  lax_preset <- identical(preset, "lax") && identical(scheme, "kasp")
  f <- designer %||% if (lax_preset) {
    design_lax_marker_engine
  } else {
    scheme_designer(scheme)
  }
  if (is.null(f)) {
    # `primer` is a known id with no locus-level designer (C13).  An id the
    # registry does not know is a typo, and answering it with NULL made
    # `design_markers(scheme = "bogus")` report "not designable for this
    # scheme" for every locus (ADR 0188).
    marker_scheme(scheme)
    return(NULL)
  }
  fm <- names(formals(f))
  args <- list()
  if ("variants" %in% fm) args$variants <- variants
  if ("haplotypes" %in% fm) args$haplotypes <- haplotypes
  if ("BPPARAM" %in% fm) args$BPPARAM <- BPPARAM
  if ("engines" %in% fm) args$engines <- engines
  # only the KASP assembly takes the scheme id as an argument
  if ("scheme" %in% fm) args$scheme <- scheme
  # the panel ladder hands one `...` to every scheme (flank, max_seconds, ...);
  # a designer without `...` accepts only the names it declares, and an
  # undeclared one is refused by name rather than dropped (wave 2026-12-12 #3)
  knobs <- design_knobs_for(scheme, list(...), designer = f)
  if (length(knobs$unsupported)) {
    abort_msg(
      "Designer for scheme {scheme} does not accept: {paste(knobs$unsupported, collapse = ', ')}.",
      class = "marker_unused_knob"
    )
  }
  dots <- knobs$used
  out <- rlang::exec(f, genome, snp, !!!args, !!!dots)
  # attach the population layer to every chemistry: haplotype-aware engines use
  # it during design; the rest use it for plotting and the check column
  if (!is.null(out) && !is.null(haplotypes)) {
    out <- marker_attach_haplotypes(out, haplotypes, snp)
  }
  out
}

#' Did a scheme's designer return a usable marker? (see `marker_design_at()`)
#' @keywords internal
#' @noRd
is_target_designable <- function(marker) {
  if (inherits(marker, "marker_doomed")) {
    return(FALSE)
  }
  # marker_assay / marker_caps / marker_arms / marker_hrm and any discovered
  # scheme's marker_<scheme> class are designable
  any(startsWith(class(marker), "marker_"))
}

#' Design a marker with the first chemistry that works
#'
#' A locus KASP dooms is not a dead end: it may still make a CAPS/dCAPS, ARMS or
#' HRM marker (see [marker_schemes()]).  This walks the schemes in order, designing
#' each in turn, and returns the first usable one together with a tidy verdict for
#' every scheme it tried - "which chemistry takes this target", in one call.
#' `design_marker()` is a deprecated alias that forwards here.
#' @param genome a `marker_genome` or `DNAStringSet`.
#' @param snp one-row target (`chrom`, `pos`, `ref`, `alt`; an `alt2` list-column
#'   is honoured by the KASP scheme).
#' @param strategy a [rescue_strategy()] object; its `tried` rows give the order.
#'   `NULL` (with `schemes = NULL`) uses the default per-locus ladder.
#' @param schemes scheme ids to try, in order (see [marker_schemes()]).
#' @param ... passed to the per-scheme designer (e.g. `flank`).
#' @param context optional [marker_run_context()] supplying `variants`/`haplotypes`
#'   (and, for later seams, `population`, `conditions`, `engines`).  Must be
#'   named; supplied through `...` before this argument it would bind there.
#' @return a list: `snp`, `scheme` (the winner, or `NA`), `marker` (the winning
#'   object, or `NULL`), and `tried` (a tibble `scheme`, `ok`, `marker`).  For a
#'   table of loci and a one-row-per-locus summary, use [design_markers()]; for the
#'   KASP batch with full per-locus verdicts, use [design_kasp_markers()].
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' \dontrun{
#' # deprecated entry: use marker_plan() + marker_tech() + marker_solve()
#' design_auto_marker(genome, loci[1, ])$tried
#' }
#' @family design
#' @export
design_auto_marker <- function(genome, snp, strategy = NULL, schemes = NULL, ...,
                               context = NULL) {
  lifecycle::deprecate_warn(
    "0.4.1",
    "tidymarkers::design_auto_marker()",
    details = "Use marker_plan() + marker_tech() + marker_solve() instead.",
    id = "tidymarkers-0.4.1-design_auto_marker"
  )
  design_auto_marker_engine(
    genome = genome, snp = snp, strategy = strategy,
    schemes = schemes, ..., context = context
  )
}

design_auto_marker_engine <- function(genome, snp, strategy = NULL, schemes = NULL, ...,
                                      context = NULL) {
  # the order to try is the rescue policy (see rescue_strategy()); a plain vector
  # keeps the historical KASP -> CAPS -> ARMS -> HRM ladder
  if (is.null(schemes)) {
    schemes <- if (is.null(strategy)) c("kasp", "caps", "arms", "hrm") else strategy$scheme[strategy$tried]
  }
  tried <- purrr::map(schemes, function(sc) {
    knobs <- design_knobs_for(sc, list(...))
    m <- tryCatch(
      suppressWarnings(rlang::exec(
        marker_design_at, genome, snp, sc, !!!knobs$used,
        context = context
      )),
      error = function(e) NULL
    )
    tibble::tibble(
      scheme = sc, ok = is_target_designable(m), marker = list(m),
      unsupported = if (length(knobs$unsupported)) {
        paste(knobs$unsupported, collapse = ", ")
      } else {
        NA_character_
      }
    )
  }) |>
    purrr::list_rbind()
  win <- tried[tried$ok, , drop = FALSE]
  scheme <- if (nrow(win)) win$scheme[1L] else NA_character_
  list(
    snp = snp, scheme = scheme,
    marker = if (is.na(scheme)) NULL else win$marker[[1L]],
    tried = tried
  )
}

#' @rdname design_auto_marker
#' @export
design_marker <- function(...) {
  lifecycle::deprecate_warn(
    "0.4.1",
    "tidymarkers::design_marker()",
    details = "Use marker_plan() + marker_tech() + marker_solve() instead.",
    id = "tidymarkers-0.4.1-design_marker"
  )
  design_auto_marker_engine(...)
}
