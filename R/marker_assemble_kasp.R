# =============================================================================
#  marker_assemble_kasp.R  --  assemble_kasp_assay(): AS x COM x contract
# =============================================================================
#  Split from marker_assemble.R (roadmap ZT T7); the AS candidate stages stay in
#  marker_assemble.R, the fixed-primer constructor in marker_assemble_fixed.R.
# =============================================================================

#' Validated settings for KASP design and assembly
#'
#' One settings list replaces the flag grid of [assemble_kasp_assay()]: every
#' knob that turns the target window, the primer geometry, the engines or the
#' acceptance ladder lives here, and each value is checked when the list is
#' built (ADR 0229, section 9).  [kasp_design()] and [kasp_assemble()] read the list;
#' a retry rebuilds it instead of repeating thirty arguments.
#'
#' The defaults are the KASP SNP defaults of [assemble_kasp_assay()].  The
#' settings are:
#'
#' - evidence: `variants`, `haplotypes`, `linked`, `avoid`, `flank`,
#'   `diagnostic_positions`;
#' - AS geometry: `strands`, `as_lengths`, `as_stab_ats`,
#'   `variant_offset`, `clean_3p`, `max_footprint_variants`, `min_gc`, `max_gc`,
#'   `tm_range`, `as_tm_target`, `min_disc`;
#' - COM geometry: `com_gaps`, `com_lengths`, `com_tm_range`, `com_tm_target`;
#' - chemistry and engines: `scheme`, `on_offtarget`, `limits`, `engines`,
#'   `cores`, `BPPARAM`;
#' - screens and retries: `run_blast`, `allow_palindromic_as`.
#'
#' @param ... named settings to override.  An unknown name is refused, not
#'   ignored, so a typo cannot leave a knob at its default.
#' @return a list of class `kasp_options`.
#' @examples
#' kasp_options(flank = 200L, scheme = "kasp")
#' @family design
#' @export
kasp_options <- function(...) {
  opts <- list(
    variants = NULL, flank = 150L, strands = c("+", "-"),
    min_gc = 0.30, max_gc = 0.70, tm_range = NULL, clean_3p = 5L,
    max_footprint_variants = Inf, min_disc = 0.5,
    linked = NULL, haplotypes = NULL, avoid = NULL,
    run_blast = FALSE, scheme = "kasp", kind = NULL, on_offtarget = NULL,
    cores = getOption("tidymarkers.cores", 1L), BPPARAM = NULL,
    diagnostic_positions = NULL, limits = KASP_SNP_LIMITS, variant_offset = 0L,
    as_tm_target = AS_TM_TARGET, com_tm_target = COM_TM_TARGET,
    com_tm_range = NULL, com_gaps = 18:120, com_lengths = 18:30,
    as_lengths = KASP_AS_LENGTHS, engines = NULL,
    allow_palindromic_as = FALSE, as_stab_ats = c(NA, 2L, 3L),
    max_seconds_per_locus = Inf,
    # a multi-allele system batches the final whole-primer screen across its
    # markers, so the per-design pass is skipped and filled once by the system
    defer_specificity = FALSE,
    # the handoff layer's pooled policy also skips the AS seed screen; the
    # frozen rht system keeps its seed screen, so this is a separate knob
    defer_seed_screen = FALSE
  )
  user <- list(...)
  if (length(user)) {
    if (is.null(names(user)) || any(!nzchar(names(user)))) {
      abort_msg("Every KASP setting passed to `kasp_options()` must be named.")
    }
    unknown <- setdiff(names(user), names(opts))
    if (length(unknown)) {
      abort_msg(
        "Unknown KASP setting(s): {paste(unknown, collapse = ', ')}.",
        i = "Known settings: {paste(names(opts), collapse = ', ')}."
      )
    }
    opts[names(user)] <- user
  }
  opts$scheme <- check_scheme_id(opts$scheme)
  marker_scheme(opts$scheme)
  if (!is.null(opts$kind)) opts$kind <- target_kind("A", "A", opts$kind)
  opts$cores <- check_worker_count(opts$cores, "cores")
  opts$flank <- check_base_pairs(opts$flank, "flank")
  opts$strands <- check_strands(opts$strands, "strands", multi = TRUE)
  gc <- check_window_pair(opts$min_gc, opts$max_gc, "min_gc", "max_gc", unit = c(0, 1))
  opts$min_gc <- gc[[1L]]
  opts$max_gc <- gc[[2L]]
  opts$clean_3p <- check_scan_radius(opts$clean_3p, "clean_3p", min = 0L)
  opts$max_footprint_variants <- check_count_cap(
    opts$max_footprint_variants, "max_footprint_variants"
  )
  opts$min_disc <- check_proportion(opts$min_disc, "min_disc")
  opts$variant_offset <- check_scan_radius(opts$variant_offset, "variant_offset", min = 0L)
  opts$com_gaps <- check_nucleotide_length(opts$com_gaps, "com_gaps", multi = TRUE)
  opts$com_lengths <- check_nucleotide_length(opts$com_lengths, "com_lengths", multi = TRUE)
  opts$as_lengths <- check_nucleotide_length(opts$as_lengths, "as_lengths", multi = TRUE)
  opts$tm_range <- check_optional_window(opts$tm_range, "tm_range")
  opts$com_tm_range <- check_optional_window(opts$com_tm_range, "com_tm_range")
  opts$as_tm_target <- check_target(opts$as_tm_target, "as_tm_target")
  opts$com_tm_target <- check_target(opts$com_tm_target, "com_tm_target")
  # the specificity policy stays `NULL` until the engine runs, because it
  # follows the scheme's own policy; a non-NULL value is checked here
  if (!is.null(opts$on_offtarget)) {
    opts$on_offtarget <- match.arg(opts$on_offtarget, c("warn", "doom"))
  }
  check_stab_grid(opts$as_stab_ats, opts$as_lengths)
  structure(opts, class = c("kasp_options", "list"))
}

#' Design the best KASP assay from a settings list
#'
#' The split entry of [assemble_kasp_assay()]: the target is `genome` + `snp`,
#' and every knob is one [kasp_options()] list.  `context` supplies the evidence
#' layers the plan grammar keeps apart (`variants`, `haplotypes`, `avoid`,
#' `linked`, `diagnostic_positions`); a setting in both `context` and `options`
#' is taken from `context`, and `...` overrides both.  Later arguments win, so
#' `kasp_design(genome, snp, options, flank = 300L)` is one deliberate override.
#'
#' @param genome a `marker_genome` or `DNAStringSet`.
#' @param snp one-row tibble (`chrom`, `pos`, `ref`, `alt`).
#' @param context optional named list of evidence settings.
#' @param options a [kasp_options()] list.
#' @param ... named [kasp_options()] settings overriding `options`.
#' @return a `marker_assay` (or `marker_doomed` when nothing clears the gates).
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' \dontrun{
#' kasp_design(genome, loci[1L, ], options = kasp_options(flank = 300L))
#' }
#' @family design
#' @export
kasp_design <- function(genome, snp, context = NULL, options = kasp_options(), ...) {
  kasp_design_impl(genome, snp, kasp_merge_options(options, context, list(...)))
}

#' Assemble a given KASP primer trio from a settings list
#'
#' The fixed-primer half of [assemble_kasp_assay()]: `primers` is the named
#' `AS_ref` / `AS_alt` / `COM` trio, and [kasp_options()] supplies the context
#' table, flank, chemistry, engines and backend.  The settings that only steer
#' the primer search (windows, lengths, gaps, retries) are not read here; see
#' [assemble_primer_assay()] for the exact contract.
#'
#' @param genome a `marker_genome` or `DNAStringSet`.
#' @param snp one-row tibble (`chrom`, `pos`, `ref`, `alt`).
#' @param primers named character vector `AS_ref`, `AS_alt`, `COM`.
#' @param options a [kasp_options()] list.
#' @return a `marker_assay`.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' \dontrun{
#' a <- kasp_design(genome, loci[1L, ])
#' kasp_assemble(genome, loci[1L, ], c(
#'   AS_ref = a$assay$as_ref[1L], AS_alt = a$assay$as_alt[1L], COM = a$assay$com[1L]
#' ))
#' }
#' @family design
#' @export
kasp_assemble <- function(genome, snp, primers, options = kasp_options()) {
  options <- kasp_merge_options(options)
  assemble_primer_assay(
    genome, snp, primers,
    variants = options$variants, flank = options$flank, scheme = options$scheme,
    cores = options$cores, BPPARAM = options$BPPARAM,
    diagnostic_positions = options$diagnostic_positions, engines = options$engines
  )
}

#' Assemble and score the best KASP assay for a target SNP
#'
#' When `variants` is supplied the selection is *variant-aware*: among primers
#' that pass the physico-chemical filters we minimise the number of other
#' variants falling under the primer footprint (the 3'-terminal 5 nt are handled
#' earlier by [pick_target_snp()]), then maximise discrimination.
#'
#' @section Selection policy:
#' The AS placement is chosen lexicographically by:
#' 1. cleanest 3' window (`n_3p`, best of the two orientations);
#' 2. fewest other variants under the primer footprint (`n_var`);
#' 3. highest discrimination (DECIPHER);
#' 4. not a weak G:T / A:C wobble mismatch;
#' 5. quieter 3'-seed genome-wide (`seed_hits`, best of the two strands) -- a
#'    specificity tie-break computed for the placements tied with the leader on
#'    every margin above (mirroring [pick_target_snp()]).  In the returned
#'    `as_candidates` table, `seed_hits` is `NA` for every dominated placement:
#'    `NA` means *not screened*, not *not specific*, so it is a partial
#'    tie-break and not a complete ranking key;
#' 6. then `|Tm - target|`, 3'-stability and length.
#' The common primer is then placed on the winning strand and ranked by
#' amplicon length, `COM Tm >= AS Tm`, dimers/hairpin, footprint load and Tm
#' proximity (see [design_common_primers()]).
#' @section KASP design pipeline:
#' Typical use is `ath_genome()` -> `ensembl_gene()`/`ensembl_variants()` ->
#' `pick_target_snp()` -> `assemble_kasp_assay()` -> `marker_design_checks()`.
#' See `vignette("kasp-intro")`.
#'
#' @param genome a `marker_genome` or `DNAStringSet` for any genome; the examples
#'   use the bundled Arabidopsis TAIR10 demo ([ath_genome()]).
#' @param snp    one-row tibble (chrom, pos, ref, alt) from [pick_target_snp()].
#' @param variants variant table (for the same chromosome) to count overlaps.
#' @param strands which AS-primer orientations to search (see [design_as_primers()]).
#' @param tm_range accept AS primers whose Tm falls in this window (C).
#' @param clean_3p size of the "clean" AS 3' window used to count other variants.
#' @param max_footprint_variants hard cap on *other* variants under the AS primer
#'   footprint ("N-masking" as a constraint): `0` allows none, the default `Inf`
#'   only penalises them in the ranking.  Use [mask_positions()] to blank such
#'   positions in your own template if you need the literal `N`s.
#' @param min_disc minimum discrimination (on- minus off-target efficiency).
#' @param on_offtarget the specificity policy (roadmap Y3): `"doom"` - a pairing
#'   that fails the genome-level screen is not returned, the target is doomed with
#'   the reason; `"warn"` - keep the warned ranked leader.  `NULL` (default)
#'   follows the scheme's own policy (`marker_specificity()`): `unique` /
#'   `homeolog-aware` doom, the tolerant default `multicopy` / `off` warn.
#' @param run_blast also run a whole-primer genome scan (needs NCBI BLAST+, or
#'   a `bowtie_index` on the genome).  On the indexed path the result is an exact
#'   whole-primer scan (`scan` attribute `"whole-primer"`) of the AS primers
#'   *with* their deliberate mismatch; `specificity` is the seed tier and is not
#'   the same table.
#' @param cores processors for the per-SNP subprocess work (the DECIPHER PCR
#'   efficiencies and the OligoArrayAux dG maps); `1` (the default, from
#'   `getOption("tidymarkers.cores")`) keeps CRAN happy, and larger values give a
#'   near-linear speed-up of a single assay.  When `BPPARAM` is set it wins.
#' @param BPPARAM optional `BiocParallel` backend for the genome-wide steps
#'   (seed specificity and in-silico PCR; split by chromosome) and for the
#'   subprocess work.  Use it to avoid nesting: inside a locus-level backend pass
#'   `cores = 1` / a serial `BPPARAM`.
#' @param diagnostic_positions the subgenome-diagnostic mask (roadmap Y3.1):
#'   `NULL`, a data frame / list with `chrom` and `pos`, a `GRanges`, or a named
#'   list `chrom -> integer positions`.  It is the PolyMarker mask derived by
#'   comparing subgenomes, so the candidate never infers it from one genome; with
#'   `NULL` the subgenome verdict is `NA`, with a supplied mask the common
#'   primer's 3' base is checked against it and a miss warns and reports
#'   `multicopy`.
#' @return a `marker_assay` object: a list holding the `snp`, the template, the
#'   chosen `strand`, ranked `assay`/`as_candidates` tibbles, `efficiency`,
#'   `thermo`, `complementarity`, `specificity`, `amplicons`, `blast` results and
#'   the tailed `tails` primers (plus `haplotypes`/`haplotype_hits` when a
#'   haplotype table was given), and `evaluation` (the [marker_design_checks()]
#'   table for this assay, stored once at assembly time).  When no candidate clears the gates it returns a
#'   `marker_doomed` object instead (the target, template, `reason`, `stage` and the
#'   candidate table), so a batch or a plot can report the target rather than
#'   abort.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' \dontrun{
#' assemble_kasp_assay(genome, loci[1L, ])
#' }
#' @section External tool:
#' The thermodynamics engine (DECIPHER via OligoArrayAux) needs `hybrid-min` on
#' the `PATH`; if the data tables are not found automatically, point them out:
#' `with_unafloddat("/path/to/share/oligoarrayaux", assemble_kasp_assay(...))`.
#' @param flank template half-width (bp).
#' @param linked optional two-column table (`target`, `linked` positions) of
#'   co-segregating substitutions; those riding with `snp$pos` are baked into the
#'   ALT primer so it mismatches REF twice (see [design_as_primers()]).
#' @param haplotypes optional tidy haplotype table
#'   (`haplotype`, `freq`, `chrom`, `pos`, `ref`, `alt`).  Its per-position
#'   frequencies become the `pop_freq` weights and its co-segregating positions
#'   the `linked` set (both derived, see `haplotype_variants()`); the object also
#'   carries `haplotypes` and a per-haplotype `haplotype_hits` table (which AS
#'   primer each is expected to bind).
#' @param min_gc,max_gc accepted AS GC window.
#' @param limits acceptance thresholds, a named list like `KASP_LIMITS`.  The
#'   same object grades the candidates and is stored on the object (see
#'   [marker_design_checks()]); the ASQ designer passes ASQ's own windows.
#' @param variant_offset bases between the variant block and the primer's 3'
#'   terminus: `0` puts the variant at the terminal base (KASP), `1` one base
#'   inside it (ASQ's penultimate placement, see [asq_limits()]).
#' @param as_tm_target preferred AS-primer Tm (C) the lexicographic grader
#'   ranks towards; the accepted window is still `limits$as_tm` / `tm_range`.
#' @param com_tm_target preferred common-primer Tm (C) the pair grader ranks
#'   towards (default `COM_TM_TARGET`).
#' @param com_tm_range optional common-primer Tm window; `NULL` reuses
#'   `tm_range`, so both primers are held to the same window.
#' @param com_gaps distances (bp) from the variant anchor to the common primer
#'   that the search tries; passed to [design_common_primers()]'s `gaps`.
#' @param com_lengths COM-primer lengths to try; passed to
#'   [design_common_primers()]'s `lengths`.
#' @param as_lengths AS-primer lengths to try (passed to
#'   [design_as_primers()]'s `lengths`; ASQ needs longer primers than KASP's
#'   18-30 nt to reach its Tm window).
#' @param scheme the marker chemistry this assay is assembled *as* (see
#'   [marker_schemes()]): stored on the object, and used to build the matching
#'   decision graph and to grade the acceptance checks, so a scheme never shows
#'   (or is graded by) another chemistry's tree (C12).
#' @param engines optional `marker_engines` adapter list (see `engine_has()`);
#'   `NULL` reads the session default.  It gates the degenerate-primer efficiency
#'   screen (and the fixed-primer `assemble_primer_assay()` it delegates to).
#' @param allow_palindromic_as internal retry flag: `FALSE` (the default) prefers
#'   AS placements whose primers hold no inverted repeat and retries once with the
#'   palindromic ones when no clean pairing clears the gates, so the acceptance
#'   check reports the repeat instead of the locus dooming.  Callers should leave
#'   it alone.
#' @param as_stab_ats internal knobs: the stabilising-mismatch positions the AS
#'   grid may use (see [design_as_primers()]).  The default is the declared ARMS
#'   -3/-2 policy; the multiplex-clean retry below widens it to break a 6-mer
#'   that is its own reverse complement.  Callers should leave it alone.
#' @param avoid optional variant table (`pos`, `alt`) of alleles the design
#'   must discriminate against; passed to [design_as_primers()] as the avoid set.
#' @param max_seconds_per_locus wall-clock budget for the AS-primer search, in
#'   seconds (`Inf` disables it); forwarded to [design_as_primers()].
#' @param defer_specificity internal flag: `TRUE` leaves the final genome-wide
#'   specificity screen to the caller so a multi-marker system can batch it.
#' @param defer_seed_screen internal flag: `TRUE` skips the per-design AS seed
#'   screen so a pooled caller can run one genome screen for all candidates.
#' @family design
#' @export
assemble_kasp_assay <- function(genome, snp, variants = NULL, flank = 150L,
                                strands = c("+", "-"),
                                min_gc = 0.30, max_gc = 0.70,
                                tm_range = NULL, clean_3p = 5L,
                                max_footprint_variants = Inf,
                                min_disc = 0.5,
                                linked = NULL, haplotypes = NULL, avoid = NULL,
                                run_blast = FALSE,
                                scheme = "kasp", on_offtarget = NULL,
                                cores = getOption("tidymarkers.cores", 1L), BPPARAM = NULL,
                                diagnostic_positions = NULL,
                                limits = KASP_SNP_LIMITS, variant_offset = 0L,
                                as_tm_target = AS_TM_TARGET,
                                com_tm_target = COM_TM_TARGET,
                                com_tm_range = NULL, com_gaps = 18:120,
                                com_lengths = 18:30,
                                as_lengths = KASP_AS_LENGTHS, engines = NULL,
                                allow_palindromic_as = FALSE,
                                as_stab_ats = c(NA, 2L, 3L),
                                max_seconds_per_locus = Inf,
                                defer_specificity = FALSE,
                                defer_seed_screen = FALSE) {
  knobs <- list(
    variants = variants, flank = flank, strands = strands,
    min_gc = min_gc, max_gc = max_gc, tm_range = tm_range, clean_3p = clean_3p,
    max_footprint_variants = max_footprint_variants, min_disc = min_disc,
    linked = linked, haplotypes = haplotypes, avoid = avoid,
    run_blast = run_blast, scheme = scheme, on_offtarget = on_offtarget,
    cores = cores, BPPARAM = BPPARAM, diagnostic_positions = diagnostic_positions,
    limits = limits, variant_offset = variant_offset, as_tm_target = as_tm_target,
    com_tm_target = com_tm_target, com_tm_range = com_tm_range,
    com_gaps = com_gaps, com_lengths = com_lengths,
    as_lengths = as_lengths, engines = engines,
    allow_palindromic_as = allow_palindromic_as,
    max_seconds_per_locus = max_seconds_per_locus,
    defer_specificity = defer_specificity,
    defer_seed_screen = defer_seed_screen
  )
  # keep `missing(as_stab_ats)` meaningful: an omitted grid is the declared
  # default, which is the only grid the multiplex-clean retry may widen
  if (!missing(as_stab_ats)) knobs$as_stab_ats <- as_stab_ats
  # the target kind rides with the allele list; an explicit kind on `snp` wins
  # over the length inference inside the engine
  if ("kind" %in% names(snp) && !is.null(snp$kind)) knobs$kind <- snp$kind
  kasp_design_impl(genome, snp, do.call(kasp_options, knobs))
}

# The engine behind kasp_design()/assemble_kasp_assay(): every knob is read
# from one validated `options` list, so a retry rebuilds it instead of a flag
# grid (ADR 0229, section 9).
kasp_design_impl <- function(genome, snp, options) {
  variants <- options$variants
  flank <- options$flank
  strands <- options$strands
  min_gc <- options$min_gc
  max_gc <- options$max_gc
  tm_range <- options$tm_range
  clean_3p <- options$clean_3p
  max_footprint_variants <- options$max_footprint_variants
  min_disc <- options$min_disc
  linked <- options$linked
  haplotypes <- options$haplotypes
  avoid <- options$avoid
  run_blast <- options$run_blast
  scheme <- options$scheme
  on_offtarget <- options$on_offtarget
  cores <- options$cores
  BPPARAM <- options$BPPARAM
  diagnostic_positions <- options$diagnostic_positions
  limits <- options$limits
  variant_offset <- options$variant_offset
  as_tm_target <- options$as_tm_target
  com_tm_target <- options$com_tm_target
  com_tm_range <- options$com_tm_range
  com_gaps <- options$com_gaps
  com_lengths <- options$com_lengths
  as_lengths <- options$as_lengths
  engines <- options$engines
  allow_palindromic_as <- options$allow_palindromic_as
  as_stab_ats <- options$as_stab_ats
  # screen bookkeeping: what was considered, what was actually run, and whether
  # a searched limit forced a truncated answer (wave 2026-12-12 #4)
  screens <- list(
    as_considered = 0L, as_seed_screened = 0L,
    pair_placements = 0L, pairs_graded = 0L, pair_genome_screened = 0L,
    saturated = character()
  )
  # `tm_range = NULL` follows the declared limits, read here so a `limits`
  # override and a `tm_range` override cannot disagree
  tm_range <- check_window(tm_range %||% limits$as_tm, "tm_range")
  # the declared default is the only grid the multiplex-clean retry may widen
  stab_is_default <- identical(as_stab_ats, c(NA, 2L, 3L))
  call <- sys.call()
  if (contracts_enabled()) contract_assay_input(genome, snp, call)
  if (is.null(BPPARAM)) BPPARAM <- marker_bpparam(cores)
  mask <- normalise_diagnostic_positions(diagnostic_positions)
  # the scheme's own reaction conditions, so every dG this assay reports is
  # evaluated at the temperature the chemistry actually runs at (Z3)
  conditions <- scheme_conditions(scheme)
  # Y3: the specificity policy.  A `unique` chemistry never returns a marker whose
  # leading pairing fails the genome-level screen - it is doomed with the reason
  # (no silent warn-and-return); `multicopy`/`off`/`homeolog-aware` keep the
  # warned leader.  `on_offtarget` overrides the scheme's own policy; `NULL`
  # follows the scheme, resolved here so a scheme override is not stale.
  on_offtarget <- on_offtarget %||%
    if (marker_specificity(scheme) %in% KASP_SPECIFICITY_STRICT) "doom" else "warn"
  on_offtarget <- match.arg(on_offtarget, c("warn", "doom"))
  # one-line install UX: a missing tool is a hint (once per session), not a silent NA
  if (!has_oligoarrayaux() && !isTRUE(.marker_state$tool_hint_shown)) {
    .marker_state$tool_hint_shown <- TRUE
    cli::cli_inform(c(
      gettext("OligoArrayAux was not found: thermodynamic and structural checks will be NA."),
      i = gettext("run tidymarkers::marker_install_tools() once to build it.")
    ))
  }
  # the target's allele(s): a degenerate all-SNP site designs one consensus ALT primer
  alts <- marker_snp_alts(snp)
  alts_in <- alts$alts_in
  degenerate <- alts$degenerate
  alt_pass <- alts$alt_pass
  snp <- alts$snp
  tmpl <- snp_template(genome, snp$chrom, snp$pos, flank)
  # input QC: the REF allele must be the base the assembly carries at `pos`.
  # A complement match means the row is on the other strand; neither case can be
  # designed correctly by silently using the table's allele.
  obs_ref <- as.character(Biostrings::subseq(
    tmpl$seq, tmpl$snp_i, tmpl$snp_i + nchar(snp$ref) - 1L
  ))
  if (!identical(toupper(obs_ref), toupper(snp$ref))) {
    rc_ref <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(snp$ref)))
    if (identical(toupper(obs_ref), toupper(rc_ref))) {
      abort_msg(paste0(
        "Locus {snp$chrom}:{snp$pos} is on the reverse strand: REF {snp$ref} ",
        "is the reverse complement of the assembly base {toupper(obs_ref)}."
      ))
    }
    abort_msg(
      "Locus {snp$chrom}:{snp$pos}: REF {snp$ref} does not match the assembly base {toupper(obs_ref)}."
    )
  }
  hap <- NULL
  if (!is.null(haplotypes)) {
    hap <- haplotype_variants(haplotypes, snp)
    if (is.null(variants)) variants <- hap$variants
    if (is.null(linked)) linked <- hap$linked
  }
  off <- snp$pos - flank # template coordinate -> genomic coordinate
  # the variant table's alleles/weights, and the mapping to template coordinates
  vc <- marker_variant_alleles(variants, snp, tmpl$seq, off)
  vpos <- vc$vpos
  vweight <- vc$vweight
  vsub <- vc$vsub
  valt <- vc$valt
  ref_len <- nchar(snp$ref)
  alt_len <- nchar(snp$alt)
  kind <- options$kind %||% if (ref_len != alt_len) "indel" else "substitution"
  is_indel <- identical(kind, "indel")
  vblock <- seq.int(snp$pos, snp$pos + max(ref_len, alt_len) - 1L) # the target's own bases

  # one service for both critical zones (AS 3' window, COM footprint): DECIPHER
  # turns a footprint variant into an expected dropout (NA without it / on error)
  use_eff <- engine_has("pcr_efficiency", engines)
  batch_or_safe <- marker_dropout_batch(tmpl, off, vpos, valt, vweight, use_eff, BPPARAM)

  # co-segregating substitutions to bake into the ALT primer (see design_as_primers)
  lo <- marker_linked_offsets(linked, snp, vpos, valt, vsub, tmpl$seq, off, tmpl$snp_i, vblock)
  linked_off <- lo$linked_off
  linked_skipped <- lo$linked_skipped
  as_exclude <- lo$as_exclude

  # all primer geometry comes from the shared helpers (plus-strand coordinates)
  com_iv <- function(strand, L, gap) {
    primer_interval(as_anchor(snp$pos, ref_len, strand), strand, L, gap = gap, role = "COM")
  }

  # The AS search keeps the caller's window: an AS placement outside `limits$gc`
  # is the only placement a locus has in some AT/GC-rich flanks, and clamping the
  # search to the acceptance window turns a medium-risk design (`AS GC` reported,
  # `COM Tm >= AS Tm` relaxed) into a doom — measured on the batch fixture locus
  # 260, which T1c's first cut lost.  The acceptance table names the out-of-window
  # primer; it never hides it.
  # avoid variants arrive in genomic coordinates; the designer works in window
  # offsets, where the target SNP sits at `tmpl$snp_i`.  The table is judged
  # before the cast, so a fractional `pos` is refused, not truncated.
  avoid_win <- if (!is.null(avoid) && nrow(avoid)) {
    check_avoid(avoid)
    # an allele is not an off-target of its own target: a system hands one
    # union avoid set to every candidate, so the row at this target's own
    # site must not screen the ALT against itself (ADR 0230)
    self <- as.integer(avoid$pos) == snp$pos &
      toupper(as.character(avoid$alt)) == toupper(as.character(snp$alt))
    avoid <- avoid[!self, , drop = FALSE]
    if (nrow(avoid)) {
      tibble::tibble(
        pos = as.integer(avoid$pos) - off + 1L,
        alt = as.character(avoid$alt)
      )
    } else {
      NULL
    }
  } else {
    NULL
  }
  .p0 <- proc.time()[["elapsed"]]
  as_cand <- marker_as_candidates(
    tmpl, snp, alt_pass, is_indel, off, strands, tm_range, min_gc, max_gc,
    linked_off, ref_len, alt_len, BPPARAM,
    conditions = conditions, variant_offset = variant_offset, as_lengths = as_lengths,
    max_run = limits$max_run, stab_ats = as_stab_ats, avoid = avoid_win,
    max_seconds_per_locus = options$max_seconds_per_locus %||% Inf
  )
  perf_add("kasp_as_candidates", proc.time()[["elapsed"]] - .p0, 1L)
  if (is_kasp_doomed(as_cand)) {
    return(as_cand)
  }

  .p0 <- proc.time()[["elapsed"]]
  as_cand <- marker_as_zone_metrics(
    as_cand, clean_3p, vpos, vweight, as_exclude, batch_or_safe,
    max_footprint_variants, snp, tmpl,
    variant_offset = variant_offset
  )
  perf_add("kasp_zone_metrics", proc.time()[["elapsed"]] - .p0, 1L)
  if (is_kasp_doomed(as_cand)) {
    return(as_cand)
  }

  # prioritise with the shared grader: gate the grave sins, then rank
  # lexicographically on the margins (the genome 3'-seed screen is a tie-break)
  .p0 <- proc.time()[["elapsed"]]
  as_pick <- marker_pick_as(
    as_cand, genome, min_disc, BPPARAM, snp, tmpl,
    limits = limits, tm_target = as_tm_target,
    prefer_clean = !allow_palindromic_as,
    seed_screen = !isTRUE(options$defer_seed_screen)
  )
  perf_add("kasp_pick_as", proc.time()[["elapsed"]] - .p0, 1L)
  if (is_kasp_doomed(as_pick)) {
    return(as_pick)
  }
  best_as <- as_pick$best_as
  pick_as <- as_pick$pick_as
  screens$as_considered <- nrow(as_cand)
  screens$as_seed_screened <- as_pick$n_seed_screened %||% 0L
  screens$saturated <- c(screens$saturated, as_pick$saturated %||% character())
  # TRUE when the AS pick came from the palindrome-free subset: the pair stage
  # below can then retry once against the palindromic placements if every clean
  # pairing misses a hard gate (the checks would report the repeat, not the locus)
  as_clean_pick <- isTRUE(as_pick$used_clean)
  # the ranked candidate table for inspection, minus the grader's helper columns
  as_cand <- as_pick$as_cand

  # COM: design on the SAME strand as the winning AS primer so the amplicon
  # closes.  design_common_primers() works in TEMPLATE coordinates, so its
  # anchor is the template-local variant anchor (not the genomic one).
  # COM Tm has its own window (KASP wants it at or above the AS Tm).  Reusing the
  # AS window here made every COM candidate fail `gate_tm` whenever the AS Tm sat
  # at that window's upper bound, so no pairing could clear the pair gates.
  # The GC window is the caller's, clamped to the acceptance window: a plant
  # profile that widens the AS window but leaves COM at the textbook 0.40-0.60
  # dooms AT-rich flanks at the COM stage for no physical reason.  The clamp
  # matters too: a candidate outside `limits$gc` cannot pass the COM GC row, so
  # designing it only lets it displace a usable primer in the pair ranking.
  com_gc <- clamp_gc(min_gc, max_gc, limits)
  pair_for <- function(as_row) {
    common <- design_common_primers(tmpl$seq, as_anchor(tmpl$snp_i, ref_len, as_row$strand),
      strand = as_row$strand, gaps = com_gaps,
      lengths = com_lengths,
      tm_range = com_tm_range %||% limits$com_tm,
      min_gc = com_gc[[1L]], max_gc = com_gc[[2L]],
      conditions = conditions
    ) |>
      # the frozen cohort's COM bound (ADR 0232): the ranking below reads the
      # first 60 by Tm, and widening the pool moves the TAIR10 winner.  Kept
      # internal on purpose; not a public knob.
      dplyr::slice_head(n = 60L) |>
      dplyr::mutate(
        com_homodimer = if (engine_has("duplex_dg", engines)) {
          oligo_dg_vec(.data$com, .data$com, BPPARAM = BPPARAM)
        } else {
          NA_real_
        },
        com_hairpin = if (engine_has("hairpin_dg", engines)) {
          oligo_dg_vec(.data$com, BPPARAM = BPPARAM)
        } else {
          NA_real_
        }
      )

    as_tm_mean <- mean(as_row$tm)

    assays <- common |>
      dplyr::mutate(
        strand = as_row$strand,
        com_start = purrr::pmap_int(
          list(.data$strand, .data$len, .data$gap),
          function(st, L, g) IRanges::start(com_iv(st, L, g))
        ),
        com_end = purrr::pmap_int(
          list(.data$strand, .data$len, .data$gap),
          function(st, L, g) IRanges::end(com_iv(st, L, g))
        ),
        n_var = purrr::map2_int(.data$gap, .data$len, function(g, L) {
          count_variants_in(com_iv(as_row$strand, L, g), vpos, vblock)
        }),
        w_var = purrr::map2_dbl(.data$gap, .data$len, function(g, L) {
          variant_load_in(com_iv(as_row$strand, L, g), vpos, vweight, vblock)
        }),
        # expected dropout of the COM footprint (position- and identity-aware)
        com_dropout = batch_or_safe(
          .data$com, .data$com_start, .data$com_end,
          .data$strand != "+", .data$n_var, vblock
        ),
        # the COM primer's 3'-terminal dG (README section 3: a low 3'-end
        # stability), ranked by the pair stage's "COM 3' end weakness" tier
        com_dg_3p = terminal_dg(.data$com, BPPARAM = BPPARAM),
        as_ref = as_row$ref_primer, as_alt = as_row$alt_primer,
        # the stabilising mismatch is a declared field of the chosen row: the
        # shipped oligo carries it, so the gate must read it, not re-derive the
        # template-matched primer (ADR 0236; a tautology cannot fail)
        stab_at = as_row$stab_at, stab_base = as_row$stab_base,
        as_alt_degen = as_row$alt_degen, as_dropout = as_row$as_dropout,
        as_foot_dropout = as_row$as_foot_dropout,
        discrimination = as_row$discrimination, as_gc = as_row$gc,
        as_len = as_row$as_length, as_n_var = as_row$n_var, as_n_3p = as_row$n_3p,
        # worst-case product over both alleles (indels differ by delta)
        amplicon = pmax(
          pmax(as_row$as_end, .data$com_end) - pmin(as_row$as_start, .data$com_start) + 1L,
          pmax(as_row$as_alt_end, .data$com_end) - pmin(as_row$as_alt_start, .data$com_start) + 1L
        ),
        # store the geometry once, for the plots to read instead of recomputing
        as_start = as_row$as_start, as_end = as_row$as_end,
        as_alt_start = as_row$as_alt_start, as_alt_end = as_row$as_alt_end,
        win3p_start = as_row$win3p_start, win3p_end = as_row$win3p_end
      )

    # choose among the pairings: gate the grave sins, then rank lexicographically
    # on tier margins, relaxing gates one at a time only when nothing clears them.
    # An inverted repeat is an acceptance row, so a palindrome-free pairing is
    # preferred outright; when every clean pairing misses a hard gate, the full
    # pool is used and the checks report the failure instead of the locus dooming.
    assays$.row <- seq_len(nrow(assays))
    assays$palindrome <- purrr::pmap_lgl(
      list(assays$as_ref, assays$as_alt, assays$com),
      function(r, a, c) any(primer_palindrome(c(r, a, c)))
    )
    grade_and_pick <- function(d) {
      graded <- grade_assay_pairs(d, limits, as_tm_mean, com_tm_target = com_tm_target)
      list(
        graded = graded,
        pick = select_with_ladder(
          graded$data, graded$gates, KASP_RELAX_PAIR, graded$tiers, graded$ties,
          graded$gate_margin, graded$gate_floor
        )
      )
    }
    clean_pool <- if (any(!assays$palindrome)) dplyr::filter(assays, !.data$palindrome) else NULL
    sel <- if (is.null(clean_pool)) grade_and_pick(assays) else grade_and_pick(clean_pool)
    if (is.null(sel$pick$best) && !is.null(clean_pool)) {
      sel <- grade_and_pick(assays)
    }
    list(assays = assays, graded = sel$graded, pick = sel$pick, com_pool = common)
  }

  # The AS ladder ranks one placement by its own margins; when that placement's
  # Tm sits at the top of the window, no COM of the allowed lengths can reach
  # `COM Tm >= AS Tm`, and the locus would doom although a lower-ranked placement
  # pairs.  Walk the ranked survivors (a beam over placements, not a lowered
  # gate): each one is paired and graded by the same ladder, the first winner is
  # kept.  The AS search is not clamped to the acceptance window, so an
  # out-of-window placement stays in the beam: in some AT/GC-rich flanks it is
  # the only placement that pairs, and it designs as a reported `AS GC` medium
  # risk.  Clamping the search (the first cut of this beam) turned that medium
  # risk into a doom on the batch fixture locus 260.
  #
  # Tried and rejected: trying the in-window placements before the winner.  It
  # recovers the `AS GC` 0.38/0.40 locus (6:16409397) but hands a placement whose
  # 3'-mismatch class Kwok does not publish to loci where the out-of-window
  # winner is a warn, so batch fixture 218 reads `unknown`, not `built`.
  surv <- pick_as$survivors
  # No beam cap: the loop stops at the first trio-clean pairing, which is the
  # rule the beam documents ("the first clean pairing wins").  A placement that
  # cannot reach the COM Tm window is skipped before any engine call.
  n_beam <- if (is.null(surv)) 1L else nrow(surv)
  com_window <- com_tm_range %||% limits$com_tm
  sel <- NULL
  pair_err <- NULL
  for (i in seq_len(n_beam)) {
    as_row <- if (i == 1L) best_as else surv[i, , drop = FALSE]
    if (!pair_tm_reachable(as_row$tm, com_window)) {
      next
    }
    screens$pair_placements <- screens$pair_placements + 1L
    # `design_common_primers()` aborts when its filters leave nothing on that
    # strand/gap grid; that is a placement-level dead end, not a broken call, so
    # the beam moves on instead of propagating the abort out of the design.
    attempt <- tryCatch(pair_for(as_row), error = function(e) {
      if (grepl("No common primer passed the filters", conditionMessage(e), fixed = TRUE)) {
        return(e)
      }
      stop(e)
    })
    if (inherits(attempt, "error")) {
      if (is.null(pair_err)) pair_err <- attempt
      next
    }
    screens$pairs_graded <- screens$pairs_graded + nrow(attempt$assays)
    # A pairing whose trio fails the multiplex screen is a ranked pick, not a
    # clean one: `tier0` ranks that rule but does not gate it, so `best` is
    # non-NULL and the beam would stop at the first placement.  Keep walking the
    # beam for a trio-clean pairing; the first pick stays the fallback.
    if (is.null(sel) || is.null(sel$pick$best)) {
      sel <- attempt
      best_as <- as_row
    }
    if (!is.null(attempt$pick$best) && isTRUE(attempt$pick$best$tier0 > 0)) {
      sel <- attempt
      best_as <- as_row
      break
    }
  }
  if (is.null(sel)) {
    reason <- if (is.null(pair_err)) {
      gettext("No AS placement can pair: its Tm is above every accepted COM window.")
    } else {
      conditionMessage(pair_err)
    }
    return(marker_doomed(reason, "pair", snp, tmpl, as_cand))
  }
  graded <- sel$graded
  pick <- sel$pick
  assays <- sel$assays
  # R2-T.9: the beam can end on a ranked-dirty trio.  When the blocker is the AS
  # pair's own 6-mer that is its own reverse complement (a 3+3 palindrome that
  # the record's palindrome call does not report and no length or strand removes), the ARMS
  # -3/-2 mismatch cannot break it.  Retry once with the stabilising mismatch
  # allowed at any internal position; the default grid is tried first, so a
  # locus that is clean without it is unchanged.  The wider grid buys the screen
  # at a template mismatch the Tm model does not price, so it is a last resort,
  # never a preference.  R2-T.11: the R2-T.9 window stopped at 2..12, but the
  # primer's 5' half carries the offending run too (four panel AS pairs are
  # clean only at 10..19 from the 3' end), so the grid runs to the shortest
  # primer's 5'-penultimate base (see `as_stab_grid()`).
  if (stab_is_default && !is.null(pick$best) && !isTRUE(pick$best$tier0 > 0)) {
    retry <- options
    retry$as_stab_ats <- as_stab_grid(as_lengths)
    alt <- kasp_design_impl(genome, snp, retry)
    # the retry is a repair, not a preference: keep it only when it buys the
    # multiplex-clean trio, or it could trade a screen-dirty but otherwise sound
    # design for a clean-but-structurally-broken one (measured on the cohort).
    if (inherits(alt, "marker_assay")) {
      top <- alt$assay[1L, , drop = FALSE]
      if (trio_screen_clean(top$as_ref, top$as_alt, top$com) == 1L) {
        return(alt)
      }
    }
  }
  # name the soft failures and the linkage dependence (see marker_as_warnings())
  linked_dependent <- marker_as_warnings(best_as, snp, clean_3p, min_disc, lo$link_pos)

  # name the gate(s) that could not be evaluated at all (all margins NA), so a
  # missing engine is reported as unknown rather than as a plain gate failure
  unknown <- names(graded$gate_margin)[vapply(graded$gate_margin, function(col) {
    m <- graded$data[[col]]
    length(m) > 0L && all(is.na(m))
  }, logical(1))]
  if (length(unknown)) {
    cli::cli_inform(c(
      gettext("The assay pairing could not be graded: {paste(unknown, collapse = ', ')} has no value."),
      i = gettext("A gate whose margin is NA is unknown, not a pass; OligoArrayAux supplies the structure dG.")
    ))
  }
  if (is.null(pick$best)) {
    # An AS placement chosen from the palindrome-free subset may simply not pair
    # inside the gates (its Tm can sit at the window edge where no COM clears the
    # floor).  Before dooming, retry once with the palindromic placements allowed:
    # that is the behaviour the checks can report on (inverted repeat), and it
    # keeps a locus with a designable placement from dooming at the pair stage.
    if (as_clean_pick && !allow_palindromic_as) {
      retry <- options
      retry$allow_palindromic_as <- TRUE
      return(kasp_design_impl(genome, snp, retry))
    }
    # the doom must carry the reason: an unevaluable gate is not a plain failure
    reason <- if (length(unknown)) {
      glue::glue(gettext("No candidate assay could be graded: {paste(unknown, collapse = ', ')} has no value."))
    } else {
      gettext("No candidate assay survived even the relaxed constraints.")
    }
    return(marker_doomed(reason, "pair", snp, tmpl, as_cand))
  }
  best <- pick$best
  # keep the chosen pairing first: the rest of the package (checks, plots) reads
  # assay[1, ] as "the" assay, so the ranking must be reflected in the row order
  ord <- c(pick$best$.row, setdiff(seq_len(nrow(assays)), pick$best$.row))
  assays <- assays[ord, , drop = FALSE]
  assays$rank <- seq_len(nrow(assays))
  warn_relaxed(pick$violated)

  # The ladder ranks on genome-free margins, so a second tolerated in-silico PCR
  # product or an inverted repeat can still sit on the winner.  Those cost a
  # genome/PCR pass, so the gate-passing pairings are screened in rank order; the
  # first clean one wins.  A PCR-only failure is kept for the checks to warn on.
  # Only gate-passing survivors are screenable: the ladder's winner cleared the
  # gate bars, so swapping it for a lower-ranked row that did not would trade a
  # genome-clean pairing for a failed gate.
  if (!is.null(genome) && nrow(assays) > 1L) {
    screen_rows <- if (is.null(pick$survivors)) {
      seq_len(nrow(assays))
    } else {
      pick$survivors$.row
    }
    screen_table <- if (is.null(pick$survivors)) assays else pick$survivors
    n_screen <- length(screen_rows)
    # Specificity is decided by the mismatch-tolerant virtual PCR of the *pair*
    # ([pcr_gate()]'s rule), not by exact single-primer hits: in a hexaploid a
    # COM primer that also matches a homoeolog is harmless when the AS primer
    # still gives one REF product and no ALT product.  A middle mismatch can
    # still amplify, so the pooled PCR below scans at `PCR_GATE_RADIUS` and
    # counts only the products the chemistry tolerates.
    run_screen <- function(idx, max_hits = Inf) {
      screened <- screen_table[idx, , drop = FALSE]
      n <- length(idx)
      # the virtual PCR of every screened pairing is one scan of their pooled
      # patterns (`in_silico_pcr_pool()`), not one per pairing.  The pool scans
      # at the gate radius: a middle mismatch is a product the chemistry may
      # tolerate, so the verdict must count it, not hide it as an exact-mode miss.
      screen_pcr <- withCallingHandlers(
        tryCatch(
          lapply(seq_len(n), function(i) {
            list(assay = screened[i, ], template = tmpl, snp = snp)
          }) |>
            lapply(as_pcr_pairs) |>
            unlist(recursive = FALSE) |>
            stats::setNames(paste0(rep(c("AS_ref", "AS_alt"), n), "_", rep(seq_len(n), each = 2L))) |>
            in_silico_pcr_pool(genome,
              max_mismatch = PCR_GATE_RADIUS, scheme = "pcr",
              product_range = limits$amplicon, max_hits = max_hits,
              BPPARAM = BPPARAM
            ),
          error = function(e) NULL
        ),
        marker_screen_saturated = function(c) {
          screens$saturated <- c(screens$saturated, conditionMessage(c))
        }
      )
      # a screen verdict, not a bare pass/fail: an inverted repeat is an
      # acceptance row, so a pairing that fails only that screen is still worth
      # returning (the report then names the failed criterion); a second product
      # is not.
      screen_pair <- function(i) {
        row <- screened[i, ]
        # the pool names each pair's products by its pool position; rename the slice
        # back to the AS primers
        prod <- if (is.null(screen_pcr)) {
          NULL
        } else {
          stats::setNames(
            screen_pcr[paste0(c("AS_ref", "AS_alt"), "_", i)],
            c("AS_ref", "AS_alt")
          )
        }
        if (!is.null(prod) && !any(vapply(prod, is.null, logical(1)))) {
          # A primer that reached the scan cap has at least that many near
          # matches, so the pairing is not genome-specific whatever products
          # the truncated report would build.  Answer the discard before the
          # product count instead of pairing a partial hit set.
          if (isTRUE(attr(prod$AS_ref, "capped")) || isTRUE(attr(prod$AS_alt, "capped"))) {
            return("pcr")
          }
          # a product outside the designer's window would never be a marker
          # amplicon, tolerated or not
          in_window <- function(p) {
            p$tolerated & p$width >= limits$amplicon[[1L]] & p$width <= limits$amplicon[[2L]]
          }
          ref <- sum(in_window(prod$AS_ref))
          alt <- sum(in_window(prod$AS_alt))
          if (!(ref == 1L && alt == 0L)) {
            return("pcr")
          }
        }
        if (any(primer_palindrome(c(row$as_ref, row$as_alt, row$com)))) {
          return("inverted")
        }
        "clean"
      }
      purrr::map_chr(seq_len(n), screen_pair)
    }
    first <- seq_len(n_screen)
    screen <- run_screen(first)
    first_screen <- screen
    screens$pair_genome_screened <- length(screen)
    win <- which(screen == "clean")[1L]
    if (is.na(win) && length(screen_rows) > length(first)) {
      # The leading batch can be all off-target/inverted.  Keep looking through
      # the gate-passing survivors instead of returning a pairing the checks doom:
      # one extra pooled pass is cheaper than a doomed marker.
      # The leading batch is the historical unlimited scan; keep its verdicts
      # exactly and cap only the widened pass, so a clean pairing found there is
      # still compared the old way.  A finite cap needs the bowtie index: the
      # sequence scan reports every hit and must keep that path unchanged.
      screen_cap <- if (inherits(genome, "marker_genome") && !is.null(genome$bowtie_index)) {
        PCR_SCREEN_HIT_CAP
      } else {
        Inf
      }
      screen <- run_screen(seq_along(screen_rows), max_hits = screen_cap)
      screens$pair_genome_screened <- length(screen)
      screen[first] <- first_screen
      win <- which(screen == "clean")[1L]
      n_screen <- length(screen)
    }
    if (is.na(win)) {
      # An inverted repeat is still an acceptance row, so a pairing whose only
      # failure is that one is kept for the checks to name.
      win <- which(screen == "inverted")[1L]
    }
    if (is.na(win) && identical(on_offtarget, "doom")) {
      return(marker_doomed(
        gettext("No screened pairing is genome-specific (an off-target hit or a second product)."),
        "pair", snp, tmpl, as_cand
      ))
    }
    if (is.na(win)) {
      # PCR-dirty: keep it so the checks name the second product; it can be
      # warn, never pass.
      win <- which(screen == "pcr")[1L]
    }
    if (!is.na(win) && win > 1L) {
      cli::cli_warn(c(
        gettext(
          "Top-ranked pairing failed genome-level checks; kept the next clean one ({win} of {n_screen} screened)."
        ),
        i = gettext("Ranking is genome-free; off-target hits, in-silico PCR and inverted repeats are screened here.")
      ))
      win_row <- match(screen_rows[win], ord)
      ord <- c(win_row, setdiff(seq_len(nrow(assays)), win_row))
      assays <- assays[ord, , drop = FALSE]
      assays$rank <- seq_len(nrow(assays))
    }
  }
  # the bookkeeping columns are internal to this selection, not part of an assay
  assays$.row <- NULL
  assays$palindrome <- NULL
  best <- assays[1L, ]
  primers <- c(AS_ref = best$as_ref, AS_alt = best$as_alt, COM = best$com)

  # specificity uses the template-matched allele for the AS primers (no
  # deliberate mismatch): that answers "is the target site unique?".
  # make_as_primer() works in TEMPLATE coordinates, hence the template anchor.
  tmpl_anchor <- as_anchor(tmpl$snp_i, ref_len, best$strand, variant_offset)
  seed_primers <- c(
    AS_ref = make_as_primer(tmpl$seq, tmpl_anchor, best$as_len, snp$ref,
      strand = best$strand, variant_offset = variant_offset
    ),
    AS_alt = make_as_primer(tmpl$seq, tmpl_anchor, best$as_len, snp$alt,
      strand = best$strand, variant_offset = variant_offset
    ),
    COM = best$com
  )

  # in-silico PCR: the REF primer must give one product, the ALT primer none.
  # The products are computed once and reused for the amplicon counts, the
  # ideogram below and (via `out$ideogram`) the plots, so the genome is scanned
  # a single time per assay instead of three.
  stub <- list(assay = best, template = tmpl, snp = snp)
  pcr_products <- tryCatch(
    assay_pcr_products(stub, genome, BPPARAM = BPPARAM),
    error = function(e) {
      warn_msg("in-silico PCR failed: {conditionMessage(e)}")
      NULL
    }
  )
  amplicons <- if (is.null(pcr_products)) NULL else assay_amplicon_counts(pcr_products)

  # whole-primer genome scan (only when requested): an attached bowtie index is
  # queried first (index-based, flat cost in genome and primer count), otherwise
  # a BLAST database
  blast <- NULL
  if (isTRUE(run_blast)) {
    blast <- if (inherits(genome, "marker_genome") && !is.null(genome$bowtie_index)) {
      tryCatch(
        specificity_bowtie(primers, genome$bowtie_index,
          nthreads = if (is.null(BPPARAM)) 4L else 1L
        ),
        error = function(e) {
          warn_msg("bowtie scan failed: {conditionMessage(e)}")
          NULL
        }
      )
    } else {
      db <- tryCatch(build_blast_db(genome), error = function(e) {
        warn_msg("BLAST db unavailable: {conditionMessage(e)}")
        NULL
      })
      blast_primers(primers, db)
    }
    # whole-primer scan either way: the AS primers here carry their deliberate
    # mismatch, which the 3'-seed `specificity` table above does not (D3)
    if (!is.null(blast)) attr(blast, "scan") <- "whole-primer"
  }

  # a per-call `engines` override must reach the numbers the evaluation grades:
  # without the structure engine the dG columns are NA, not a silent pass
  thermo <- primer_thermo_records(primers, BPPARAM = BPPARAM)
  thermo$name <- names(primers)
  if (!engine_has("hairpin_dg", engines)) thermo$hairpin_dg <- NA_real_
  if (!engine_has("duplex_dg", engines)) thermo$terminal_dg <- NA_real_
  complementarity <- primer_complementarity(primers, conditions = conditions, BPPARAM = BPPARAM)
  if (!engine_has("duplex_dg", engines)) complementarity$dg <- NA_real_

  out <- list(
    scheme = scheme,
    kind = kind,
    snp = snp, template = tmpl, strand = best$strand, assay = assays,
    limits = limits, as_variant_offset = variant_offset,
    as_candidates = as_cand,
    efficiency = best_as |> dplyr::select("ref_on", "ref_off", "alt_on", "alt_off", "discrimination"),
    thermo = thermo,
    complementarity = complementarity,
    specificity = if (isTRUE(options$defer_specificity)) {
      NULL
    } else {
      specificity_of(seed_primers, genome, BPPARAM = BPPARAM)
    },
    amplicons = amplicons,
    selection = list(
      relaxed = pick$relaxed, violated = pick$violated, as = pick_as$violated,
      linked = linked_off, linked_skipped = linked_skipped,
      linked_dependent = linked_dependent
    ),
    blast = blast,
    haplotypes = if (is.null(hap)) NULL else hap$haplotypes,
    haplotype_hits = if (is.null(hap)) {
      NULL
    } else {
      haplotype_hits(
        haplotypes, snp, best$as_start, best$as_end,
        alt_hap = hap$alt,
        alt_start = best$as_alt_start, alt_end = best$as_alt_end,
        alt_baked = lo$link_pos
      )
    },
    tails = c(
      AS_ref = paste0(KASP_TAIL_FAM, best$as_ref),
      AS_alt = paste0(KASP_TAIL_HEX, best$as_alt),
      COM = best$com
    )
  )
  # (A) the candidate tables travel with the marker: the registry status is
  # written once here, and a rejected row keeps its reason
  if (!is.null(options$variants)) {
    out$variants <- options$variants
  }
  out$pair_candidates <- marker_pair_candidates(
    graded$data, out,
    relaxed = pick$violated
  )
  out$com_candidates <- marker_com_candidates(sel$com_pool, out$pair_candidates)
  # precompute the whole-genome ideogram inputs once, so plotting only reads the
  # object instead of rescanning the genome.  `primer_hits()` would scan each
  # primer and its reverse complement on its own genome pass; batching them into
  # one pass cuts the ideogram's six passes to one.
  ideogram_hits <- tryCatch(
    batch_primer_hits(primers, genome),
    error = function(e) NULL
  )
  out$ideogram <- tryCatch(
    assay_ideogram_data(out, genome, BPPARAM = BPPARAM, hits = ideogram_hits, products = pcr_products),
    error = function(e) {
      warn_msg("genome ideogram failed: {conditionMessage(e)}")
      NULL
    }
  )
  # the target site's KASP class (biallelic / degenerate / complementary / indel),
  # from every ALT seen at the position in the variant table
  site_alts <- alts_in
  if (!is.null(variants) && all(c("chrom", "pos") %in% names(variants))) {
    rows <- variants[variants$chrom == snp$chrom & variants$pos == snp$pos, , drop = FALSE]
    if (nrow(rows)) {
      a <- if ("ref_genome" %in% names(rows)) {
        # `ref_genome` is a LIST column (one allele vector per variant): unlist
        # first - `as.character()` on a list would stringify the whole vector
        as.character(unlist(rows$ref_genome, use.names = FALSE))
      } else if ("alt" %in% names(rows)) {
        as.character(rows$alt)
      } else {
        character(0)
      }
      a <- a[nzchar(a) & grepl("^[ACGT]+$", a)]
      if (length(a)) site_alts <- unique(c(site_alts, a))
    }
  }
  out$site <- marker_site_class(snp$ref, site_alts)
  # how many of the site's ALTs the single ALT primer actually covers: all of them
  # for a degenerate all-SNP site (one IUPAC primer), otherwise just the first
  out$site$alt_covered <- if (degenerate) out$site$n_alt[[1L]] else 1L
  # a multi-allelic site is reported as such.  When it is all-SNP it is designed
  # as a degenerate primer covering every ALT; otherwise the ALT primer still
  # covers the first ALT only - say so, do not pretend.
  if (out$site$n_alt[1L] > 1L) {
    if (degenerate) {
      cli::cli_inform(c(
        gettext(
          "Target {snp$chrom}:{snp$pos} is multi-allelic ({out$site$n_alt[1L]} ALTs, class {out$site$class[1L]})."
        ),
        i = gettext(
          "The ALT primer is degenerate (3' base {out$site$code[1L]}): it covers every ALT but cannot tell them apart."
        )
      ))
    } else {
      cli::cli_warn(c(
        gettext(
          "Target {snp$chrom}:{snp$pos} is multi-allelic ({out$site$n_alt[1L]} ALTs, class {out$site$class[1L]})."
        ),
        i = gettext(
          "The ALT primer is built for {snp$alt} only; the other ALTs are not covered."
        )
      ))
    }
  }
  # evaluate every registered acceptance check once, so plots/reports read the
  # results instead of recomputing them
  out$evaluation <- tryCatch(marker_design_checks(out, limits = limits, engines = engines), error = function(e) {
    # A failed evaluator is not "no opinion": say so, or the gap looks like a
    # design that has no checks.
    cli::cli_warn(c(
      gettext("The acceptance checks could not be evaluated: {conditionMessage(e)}"),
      i = gettext("assay$evaluation is NULL; the verdict is unknown, not usable.")
    ))
    NULL
  })
  # structural / specificity checks that the selection gates do not cover (they
  # need the genome or a PCR pass, computed only after the pair is chosen):
  # rather than return an ugly assay in silence, name the failures.  Which checks
  # those are is per-scheme (C10) - a scheme that already gates one is not told
  # it is ungated.
  if (!is.null(out$evaluation)) {
    bad <- ungated_failures(out$evaluation, scheme)
    if (length(bad)) {
      cli::cli_warn(c(
        gettext(
          "The chosen assay fails structural/specificity checks: {paste(bad, collapse = '; ')}."
        ),
        i = gettext("Selection does not gate these yet - inspect assay$evaluation and consider a trade-off.")
      ))
    }
  }
  # the selection policy of *this* scheme as a graph, with the assay's runtime
  # status stamped on (C12); the object carries the scheme, so a plot or a report
  # can rebuild/match it without guessing
  out$decision <- tryCatch(marker_decision_graph(out, scheme = scheme),
    error = function(e) NULL
  )
  # Y3.1: the two 3' axes, explicit.  The allele axis is structural (always
  # filled); the subgenome axis is read against the caller-supplied mask and is
  # never guessed from the one genome.
  out <- set_homeolog_axes(out, mask)
  # the design-time inputs this object was built from; the solver prepends the
  # plan's own chain, so a marker names what entered it end to end
  out$screens <- screens
  # a saturated screen is visible in the verdict path as a warning row (T13)
  if (!is.null(out$evaluation)) {
    out$evaluation <- marker_with_saturation(out$evaluation, screens)
    out$mismatch_evidence <- mismatch_evidence_from_eval(out$evaluation)
  }
  out$chain <- design_chain(options, screens = screens)
  contract_assay_output(structure(out, class = c("marker_assay", "marker")), call)
}
