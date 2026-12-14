# =============================================================================
#  marker_primer_record.R  --  a primer is a value
# =============================================================================
#  `primer_record()` is the one place a designer reads an oligo's GC, Tm,
#  structure and genome hits.  The value is keyed by its content (sequence and
#  reaction conditions), and the genome hit table has its own key
#  (sequence, chromosome, search parameters), so a design that re-asks for the
#  same primer does not pay for it twice (ADR 0232).
# =============================================================================

# The fields of `conditions` that describe the genome screen rather than the
# reaction.  Everything else is handed to `as_reaction_conditions()`, which
# rejects a typo instead of leaving the old value in place.
PRIMER_HIT_CONDITIONS <- c("genome", "max_mismatch", "scheme", "seed_len", "side")

#' Split primer conditions into reaction and genome-screen parts
#' @param conditions a reaction-conditions list, optionally carrying `genome`,
#'   `max_mismatch`, `scheme`, `seed_len` and `side`.
#' @return `list(reaction, hit)`.
#' @keywords internal
#' @noRd
primer_condition_parts <- function(conditions) {
  if (is.null(conditions)) {
    conditions <- list()
  }
  if (!is.list(conditions)) {
    abort_msg("`conditions` must be a named list, e.g. reaction_conditions().")
  }
  hit <- conditions[intersect(names(conditions), PRIMER_HIT_CONDITIONS)]
  reaction <- conditions[setdiff(names(conditions), PRIMER_HIT_CONDITIONS)]
  list(reaction = as_reaction_conditions(reaction), hit = hit)
}

#' A content key for a reaction-condition set
#' @keywords internal
#' @noRd
primer_conditions_key <- function(conditions) {
  conditions <- as_reaction_conditions(conditions)
  paste(names(conditions), format(unlist(conditions), digits = 17L), sep = "=", collapse = ";")
}

#' The hit-table cache key of one primer on one chromosome
#' @keywords internal
#' @noRd
primer_hit_key <- function(sequence, chrom, genome, max_mismatch, scheme, seed_len, side) {
  paste(
    sequence, chrom, genome_signature(genome), max_mismatch, scheme,
    if (is.na(seed_len)) "NA" else seed_len, side,
    sep = "\r"
  )
}

#' The empty hit-table schema (ADR 0140: a miss still has its columns)
#' @keywords internal
#' @noRd
empty_primer_hits <- function() {
  tibble::tibble(
    chrom = character(), start = integer(), end = integer(),
    n_mismatch = integer(), mismatch_positions = list(integer()),
    three_prime_mismatch = integer(), seed_mismatch = integer(),
    terminal_mismatch = integer(), three_prime_terminal = logical(),
    penalty = numeric()
  )
}

#' Genome hits of one primer, cached per chromosome and search parameters
#' @keywords internal
#' @noRd
primer_record_hits <- function(sequence, hit_conditions) {
  genome <- hit_conditions$genome
  if (is.null(genome)) {
    return(NULL)
  }
  max_mismatch <- hit_conditions$max_mismatch %||% 0L
  scheme <- hit_conditions$scheme %||% "pcr"
  seed_len <- hit_conditions$seed_len %||% NA_integer_
  side <- match.arg(hit_conditions$side %||% "f", c("f", "r"))
  chroms <- genome_chroms(genome)
  keys <- vapply(
    chroms,
    function(chrom) {
      primer_hit_key(sequence, chrom, genome, max_mismatch, scheme, seed_len, side)
    },
    character(1)
  )
  missing <- !vapply(keys, exists, logical(1), envir = .marker_state$primer_hits, inherits = FALSE)
  if (any(missing)) {
    # one call answers every chromosome, so a miss scans once and caches each
    # chromosome's slice under its own key
    table <- primer_hit_table(
      sequence, genome, max_mismatch, scheme,
      seed_len = seed_len, side = side
    )
    for (chrom in chroms) {
      assign(
        primer_hit_key(sequence, chrom, genome, max_mismatch, scheme, seed_len, side),
        table[table$chrom == chrom, , drop = FALSE],
        envir = .marker_state$primer_hits
      )
    }
  }
  out <- purrr::list_rbind(lapply(keys, get, envir = .marker_state$primer_hits, inherits = FALSE))
  if (is.null(out) || !nrow(out)) empty_primer_hits() else out
}

#' Structural profile of one primer, cached by sequence and conditions
#' @keywords internal
#' @noRd
primer_record_one <- function(sequence, reaction, BPPARAM = NULL) {
  key <- paste(sequence, primer_conditions_key(reaction), sep = "\r")
  if (exists(key, envir = .marker_state$primers, inherits = FALSE)) {
    return(get(key, envir = .marker_state$primers, inherits = FALSE))
  }
  # T17: the thermo record already carries Tm (under these conditions) and GC;
  # a second primer_tm() call was pure duplicate work
  thermo <- primer_thermo(sequence, BPPARAM = BPPARAM, conditions = reaction)
  dimer <- dimer_thermo(
    stats::setNames(sequence, "p"),
    BPPARAM = BPPARAM, conditions = reaction
  )
  rec <- list(
    len = nchar(sequence),
    tm = thermo$tm[[1L]],
    gc = thermo$gc[[1L]],
    hairpin_dg = thermo$hairpin_dg[[1L]],
    terminal_dg = thermo$terminal_dg[[1L]],
    homodimer = dimer$dg[dimer$a == "p" & dimer$b == "p"][[1L]],
    run = has_run(sequence),
    palindrome = has_palindrome(sequence)
  )
  # FIFO eviction through the shared cache helper, never ls()
  cache_put(
    .marker_state$primers, .marker_state$primer_keys, key, rec, 20000L
  )
  rec
}

#' The value of one or more primers under one condition set
#'
#' GC, Tm, hairpin and 3'-terminal dG, homodimer dG, a 4-base run and a
#' palindrome call, one row per oligo.  The genome hit table is added when
#' `conditions` carries a `genome` (plus optional `max_mismatch`, `scheme`,
#' `seed_len`, `side`); it is cached per sequence, chromosome and search
#' parameters, so the same oligo is never scanned twice for one genome.
#' @param sequence oligo(s), 5'->3'.
#' @param conditions reaction conditions from [reaction_conditions()], optionally
#'   carrying the genome-screen fields above.
#' @return a tibble with `sequence`, `len`, `tm`, `gc`, `hairpin_dg`,
#'   `terminal_dg`, `homodimer`, `run`, `palindrome` and a list-column `hits`.
#' @examples
#' primer_record("GAAGGTGACCAAGTTCATGCT")
#' @family thermodynamics
#' @export
primer_record <- function(sequence, conditions = reaction_conditions()) {
  sequence <- as.character(sequence)
  parts <- primer_condition_parts(conditions)
  records <- lapply(
    sequence,
    function(one) primer_record_one(one, parts$reaction)
  )
  out <- tibble::tibble(
    sequence = sequence,
    len = vapply(records, `[[`, integer(1), "len"),
    tm = vapply(records, `[[`, numeric(1), "tm"),
    gc = vapply(records, `[[`, numeric(1), "gc"),
    hairpin_dg = vapply(records, `[[`, numeric(1), "hairpin_dg"),
    terminal_dg = vapply(records, `[[`, numeric(1), "terminal_dg"),
    homodimer = vapply(records, `[[`, numeric(1), "homodimer"),
    run = vapply(records, `[[`, logical(1), "run"),
    palindrome = vapply(records, `[[`, logical(1), "palindrome"),
    hits = lapply(sequence, primer_record_hits, hit_conditions = parts$hit)
  )
  out
}

#' The `primer_thermo()` columns, read from the record cache
#' @param primers named character vector of oligos.
#' @param conditions reaction conditions.
#' @param BPPARAM optional `BiocParallel` backend.
#' @return a tibble like [primer_thermo()]: `primer`, `len`, `tm`, `gc`,
#'   `hairpin_dg`, `terminal_dg`.
#' @keywords internal
#' @noRd
primer_thermo_records <- function(primers, conditions = reaction_conditions(), BPPARAM = NULL) {
  out <- lapply(
    primers,
    function(one) primer_record_one(one, conditions, BPPARAM = BPPARAM)
  )
  tibble::tibble(
    primer = as.character(primers),
    len = vapply(out, `[[`, integer(1), "len"),
    tm = vapply(out, `[[`, numeric(1), "tm"),
    gc = vapply(out, `[[`, numeric(1), "gc"),
    hairpin_dg = vapply(out, `[[`, numeric(1), "hairpin_dg"),
    terminal_dg = vapply(out, `[[`, numeric(1), "terminal_dg")
  )
}

#' A TRUE/FALSE palindrome call from the record cache
#' @param primers oligo(s).
#' @param conditions reaction conditions.
#' @return a logical vector, one per oligo.
#' @keywords internal
#' @noRd
primer_palindrome <- function(primers, conditions = reaction_conditions()) {
  # T17: the palindrome call is a sequence property; reading it through
  # primer_record_one() paid for thermo + dimer on every oligo for one boolean
  unname(vapply(as.character(primers), has_palindrome, logical(1)))
}

#' The duplex dG table, read through the record layer
#' @param primers named character vector of oligos.
#' @param conditions reaction conditions.
#' @param BPPARAM optional `BiocParallel` backend.
#' @return the [dimer_thermo()] table.
#' @keywords internal
#' @noRd
primer_complementarity <- function(primers, conditions = reaction_conditions(), BPPARAM = NULL) {
  dimer_thermo(primers, BPPARAM = BPPARAM, conditions = conditions)
}
