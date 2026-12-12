# =============================================================================
#  marker_object.R  --  assay predicates, print method, batch design
# =============================================================================
#' Is `x` a KASP assay object?
#'
#' @param x object to test.
#' @return a single logical.
#' @family utilities
is_marker_assay <- function(x) inherits(x, "marker_assay")

#' Do all acceptance checks pass?
#'
#' @param assay assembled assay.
#' @param limits thresholds (see [marker_design_checks()]).
#' @return a single logical, `TRUE` when every check passes.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' assay <- marker_solve(
#'   marker_plan(genome) + marker_targets(loci[1, ]) + marker_tech(schemes = "hrm"),
#'   progress = FALSE
#' )$report$marker[[1]]
#' # FALSE here: the off-target checks are `unknown` without a BLAST index
#' passes_all(assay)
#' @family checks
#' @export
passes_all <- function(assay, limits = KASP_LIMITS) {
  all(marker_design_checks(assay, limits)$pass)
}

#' AS-alt oligo sequence as ordered (the degenerate consensus of a multi-allelic
#' site), falling back to the concrete member for assays built before
#' `as_alt_degen` existed.
#' @param assay assembled assay.
#' @return a single sequence string.
#' @keywords internal
#' @noRd
as_alt_sequence <- function(assay) {
  aa <- assay$assay
  if ("as_alt_degen" %in% names(aa)) aa$as_alt_degen[1] else aa$as_alt[1]
}

#' Print a KASP assay
#'
#' Compact one-screen summary: target, the three oligos, amplicon size,
#' discrimination and the verdict (see `evaluation_verdict()`), so the first thing
#' a user reads already answers "did this design work?".
#'
#' @param x a [assemble_kasp_assay()] result.
#' @param ... unused.
#' @return `x`, invisibly.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' \dontrun{
#' assay <- design_asq_marker(genome, loci)
#' print(assay)
#' }
#' @family utilities
#' @noRd
marker_print_assay <- function(x, ...) {
  a <- x$assay[1L, ]
  cat(
    "<marker_assay>",
    glue::glue("{x$snp$chrom}:{x$snp$pos} {x$snp$ref}>{x$snp$alt} (strand {x$strand})"), "\n"
  )
  cat("  AS-ref ", a$as_ref, "\n")
  cat("  AS-alt ", as_alt_sequence(x), "\n")
  cat("  COM    ", a$com, "\n")
  cat(" ", glue::glue("amplicon {a$amplicon} bp | discrimination {round(x$efficiency$discrimination[1L], 3)}"), "\n")
  cat(" ", glue::glue("verdict {evaluation_verdict(x)}"), "\n")
  invisible(x)
}

#' Print a doomed target
#' @param x a `marker_doomed` object (see [assemble_kasp_assay()]).
#' @param ... unused.
#' @return `x`, invisibly.
#' @examples
#' genome <- marker_genome(system.file("extdata", "example_region.fa", package = "tidymarkers"))
#' loci <- utils::read.csv(
#'   system.file("extdata", "example_region_targets.csv", package = "tidymarkers"),
#'   colClasses = "character"
#' )[, c("chrom", "pos", "ref", "alt")]
#' loci$pos <- as.integer(loci$pos)
#' # no candidate KASP pair survives this AT-rich window, so the target comes
#' # back doomed rather than as an error: the design is returned, not thrown away
#' \dontrun{
#' print(assemble_kasp_assay(genome, loci))
#' }
#' @family utilities
#' @noRd
marker_print_doomed <- function(x, ...) {
  cat(
    "<marker_doomed>",
    glue::glue("{x$snp$chrom}:{x$snp$pos} {x$snp$ref}>{x$snp$alt} (stage {x$stage})"), "\n"
  )
  cat(" ", x$reason, "\n")
  invisible(x)
}


# =============================================================================
#  7b. Batch design over many loci
# =============================================================================

#' Classify a variant by its REF/ALT strings
#' @param ref,alt allele strings (recycled).
#' @return a character vector: `"SNP"`, `"MNP"`, `"insertion"` or `"deletion"`.
#' @examples
#' variant_type("A", "G") # SNP
#' variant_type("ACGT", "TCGA") # MNP
#' variant_type("A", "ACGT") # insertion
#' @family design
#' @export
variant_type <- function(ref, alt) {
  dplyr::if_else(
    nchar(ref) == nchar(alt),
    dplyr::if_else(nchar(ref) == 1L, "SNP", "MNP"),
    dplyr::if_else(nchar(alt) > nchar(ref), "insertion", "deletion")
  )
}

#' The machine-readable reason a batch verdict is not a pass
#'
#' One place decides the `reason` / `reason_kind` pair, so the batch row and
#' [marker_design_summary()] cannot disagree.  The order is the decisive cause:
#' a failed check beats an unevaluated one, and a trap that changed the verdict
#' beats a build warning.  A `"pass"` with nothing to report carries `NA` in
#' both.
#' @param failed,unknown criterion labels from `evaluation_row_status()`.
#' @param trap_hits a `homolog_trap_hits()` table, or `NULL`.
#' @param verdict the verdict already decided by the checks and trap policy.
#' @param trap_scope the resolved trap layer state; `"empty"` means a declared
#'   layer screened zero copies and is the decisive reason.
#' @return list with `reason` and `reason_kind`.
#' @keywords internal
#' @noRd
verdict_cause <- function(failed = character(), unknown = character(),
                          trap_hits = NULL, verdict = "pass",
                          trap_scope = "unchecked") {
  if (identical(trap_scope, "empty") && !identical(verdict, "fail")) {
    return(list(
      reason = gettext("homolog trap: declared set is empty (0 copies); not screened"),
      reason_kind = "trap_empty"
    ))
  }
  if (length(failed)) {
    kind <- if (all(grepl("off-target", failed, fixed = TRUE))) "offtarget" else "checks"
    return(list(
      reason = paste0("failed check: ", paste(failed, collapse = "; ")),
      reason_kind = kind
    ))
  }
  if (identical(verdict, "fail") && !is.null(trap_hits) && nrow(trap_hits)) {
    return(list(reason = homolog_trap_note(trap_hits), reason_kind = "trap"))
  }
  if (length(unknown)) {
    return(list(
      reason = paste0("not evaluated: ", paste(unknown, collapse = "; ")),
      reason_kind = "unevaluated"
    ))
  }
  # `"report"` records a hit without moving the verdict: a pass stays a pass
  # and carries no reason
  if (!identical(verdict, "pass") && !is.null(trap_hits) && nrow(trap_hits)) {
    return(list(reason = homolog_trap_note(trap_hits), reason_kind = "trap"))
  }
  list(reason = NA_character_, reason_kind = NA_character_)
}

#' Design KASP markers for a table of loci, with a per-locus verdict
#'
#' Runs [assemble_kasp_assay()] independently over every row of `loci`, so one
#' hard locus cannot abort the batch: an error is captured as
#' `verdict = "error"` (a design that ran and failed is `"fail"`), warnings or
#' failing acceptance checks give `verdict = "warn"`, a fully passing assay
#' gives `verdict = "pass"`, and an assay whose checks ran only partly (some
#' criteria `unknown`) gives `verdict = "unknown"` - an unevaluated check is
#' not a failure, so it is counted in `n_unknown` and named `not evaluated:`
#' in `note` instead of in `n_fail`.  `loci` needs columns
#' `chrom`, `pos`, `ref`, `alt` (as in [read_variants_vcf()]).
#'
#' The verdict carries its reason, so a report never has to guess why a row is
#' not a pass: `reason_kind` is one of `"checks"` (a failed acceptance check),
#' `"offtarget"` (the failed check is an off-target one), `"unevaluated"` (no
#' check could run), `"trap"` (a homolog trap moved the verdict),
#' `"trap_empty"` (a declared trap layer held zero copies, so nothing was
#' screened) or `"build_warning"` (the assembly warned; no check failed), and
#' `reason` names that evidence in words.  The invariants are literal:
#' `verdict != "pass"` implies a non-empty `reason`; `reason_kind = "checks"`
#' implies `n_fail > 0`; `"build_warning"` implies `n_fail = 0` with the
#' warning text in `reason`; `"unevaluated"` implies `n_unknown > 0`; `"trap"`
#' implies a trap hit; `"trap_empty"` implies `trap_scope = "empty"` and
#' `trap_n = 0`.
#' [marker_design_summary()] projects these columns.
#'
#' This is the KASP batch: it runs the full KASP assembly and acceptance checks,
#' so it returns the per-locus verdict columns (`type`, `strand`, `amplicon`,
#' `discrimination`, `n_fail`, `n_unknown`, `verdict`, `note`, `reason`,
#' `reason_kind`).  For "which chemistry fits this locus", use
#' [design_auto_marker()]; for a thin one-row-per-locus summary across any
#' chemistry, use [design_markers()].
#'
#' @section Homolog traps:
#' In a polyploid, a near-identical copy (homeolog or paralog) can anneal a
#' primer designed on the target copy.  Pass the output of
#' [competitive_homologs()] as `traps` to screen every assay primer against
#' those copies.  A primer that lands on a trap with at most
#' `trap_max_mismatch` mismatches is handled by `trap_policy`: `"reject"` makes
#' the locus `"fail"` with the reason in `note`, `"penalise"` downgrades a
#' `"pass"` to `"warn"`, and `"report"` only records the hit.  The default
#' `traps = NULL` leaves the mechanism off, so earlier results are unchanged.
#' A declared set with zero copies is not a clean screen: `trap_scope` is
#' `"empty"`, `trap_n` is `0`, and a non-error verdict becomes `"unknown"` with
#' `reason_kind = "trap_empty"`.
#' The same policy is available as plan layers, [marker_traps()] +
#' [marker_trap_policy()]; the three arguments here are a compatibility wrapper
#' over them and are soft-deprecated for new code (ADR 0224).
#'
#' @param genome DNAStringSet.
#' @param loci tibble of loci (`chrom`, `pos`, `ref`, `alt`).
#' @param variants variant table for footprint accounting; defaults to `loci`.
#' @param BPPARAM optional `BiocParallel` backend; when given, loci are processed
#'   in parallel (a forked backend avoids copying the genome).  The per-locus
#'   subprocess work is then forced serial, so cores are not oversubscribed; with
#'   no backend, `cores` is forwarded to [assemble_kasp_assay()] instead.
#' @param ... passed on to [assemble_kasp_assay()].
#' @param traps optional `homolog_set` from [competitive_homologs()] (or any
#'   data frame with a `sequence` column).  `NULL` (the default) disables the
#'   homolog-trap screen.
#' @param trap_policy what a trap hit does: `"reject"` makes the verdict
#'   `"fail"`, `"penalise"` downgrades `"pass"` to `"warn"`, `"report"` only
#'   records the hit in `note`.
#' @param trap_max_mismatch largest number of mismatches still counted as a
#'   trap hit (default `1`).
#' @return tidy tibble, one row per locus, with `reason` (character) and
#'   `reason_kind` (character) beside the verdict, and `trap_scope`
#'   (`unchecked`/`empty`/`plan`), `trap_n` (copies screened) and
#'   `trap_hits_n`.  `reason` is `NA` only on a `"pass"` row; an `"error"` or
#'   doomed row is `"unevaluated"` with `n_unknown = 1`.
#' @examples
#' \dontrun{
#' genome <- ath_genome()
#' loci <- tibble::tibble(chrom = "Chr4", pos = 269090L, ref = "G", alt = "A")
#' design_kasp_markers(genome, loci)
#' }
#' @family design
#' @export
design_kasp_markers <- function(genome, loci, variants = loci, BPPARAM = NULL, ...,
                                traps = NULL, avoid = NULL,
                                trap_policy = c("reject", "penalise", "report"),
                                trap_max_mismatch = 1L) {
  lifecycle::deprecate_warn(
    "0.4.1",
    "tidymarkers::design_kasp_markers()",
    details = "Use marker_plan() + marker_tech() + marker_solve() instead.",
    id = "tidymarkers-0.4.1-design_kasp_markers"
  )

  need_cols(loci, c("chrom", "pos", "ref", "alt"), arg = "loci")
  # the flags are a compatibility wrapper over the plan layers: build the same
  # layer stack a user would, then read the resolved policy off it
  cfg <- marker_plan(genome) +
    marker_traps(traps, trap_max_mismatch) +
    marker_context(avoid = avoid) +
    marker_trap_policy(trap_policy)
  # ADR 0226 keeps this entry point global: target-scoped sets are unioned and
  # every locus sees the same screen, exactly like the historical `traps=`.
  traps <- global_traps(cfg$traps)
  trap_policy <- cfg$trap_policy
  trap_max_mismatch <- cfg$trap_max_mismatch
  trap_scope <- if (is.null(traps)) "unchecked" else if (!nrow(traps)) "empty" else "plan"
  trap_n <- if (is.null(traps)) 0L else as.integer(nrow(traps))
  one <- function(ch, pos, ref, alt, cores) {
    # `locus_row()` judges the position, so a bad row becomes an error verdict
    # below instead of aborting the whole batch (ZV105).
    snp <- NULL
    # one schema for every verdict, so the doomed/ok/error rows cannot drift
    row <- function(strand = NA_character_, amplicon = NA_integer_, discrimination = NA_real_,
                    n_fail = NA_integer_, n_unknown = NA_integer_,
                    verdict = "fail", note = NA_character_,
                    reason = NA_character_, reason_kind = NA_character_,
                    trap_hits_n = 0L) {
      chrom_v <- if (is.null(snp)) as.character(ch) else snp$chrom
      pos_v <- if (is.null(snp)) NA_integer_ else snp$pos
      ref_v <- if (is.null(snp)) as.character(ref) else snp$ref
      alt_v <- if (is.null(snp)) as.character(alt) else snp$alt
      tibble::tibble(
        chrom = chrom_v, pos = pos_v, ref = ref_v, alt = alt_v,
        type = variant_type(ref_v, alt_v),
        strand = strand, amplicon = amplicon, discrimination = discrimination,
        n_fail = n_fail, n_unknown = n_unknown,
        trap_scope = trap_scope, trap_n = trap_n, trap_hits_n = as.integer(trap_hits_n),
        verdict = verdict, note = note,
        reason = reason, reason_kind = reason_kind
      )
    }
    cap <- new.env(parent = emptyenv())
    cap$warns <- character(0)
    dots <- rlang::list2(...)
    dots$cores <- cores
    res <- withCallingHandlers(
      tryCatch(
        {
          snp <- locus_row(tibble::tibble(chrom = ch, pos = pos, ref = ref, alt = alt))
          a <- rlang::exec(assemble_kasp_assay, genome, snp, variants = variants, !!!dots)
          if (is_kasp_doomed(a)) {
            # a doomed design ran and produced no candidate: no acceptance
            # check was evaluated, so it is one unevaluated unit with the
            # assembly's own reason, not a failed check (T-VERDICT-REASON)
            doomed_reason <- if (length(a$reason) && nzchar(a$reason[[1L]])) {
              a$reason[[1L]]
            } else {
              "design doomed"
            }
            list(
              row = row(
                n_fail = 0L, n_unknown = 1L, verdict = "fail",
                note = doomed_reason, reason = doomed_reason,
                reason_kind = "unevaluated"
              ),
              marker = NULL
            )
          } else {
            chk <- marker_design_checks(a)
            # the table is three-valued: an `unknown` row is a check nobody ran,
            # so it is counted and named apart from a failure (ZV271, ADR 0205)
            status <- evaluation_row_status(chk)
            failed <- status == "fail"
            unevaluated <- status == "unknown"
            notes <- c(
              chk$criterion[failed],
              if (any(unevaluated)) paste0("not evaluated: ", chk$criterion[unevaluated])
            )
            trap_hits <- homolog_trap_hits(a, traps, trap_max_mismatch)
            if (nrow(trap_hits)) {
              notes <- c(notes, homolog_trap_note(trap_hits))
            }
            if (identical(trap_scope, "empty")) {
              notes <- c(notes, gettext("homolog trap: declared set is empty (0 copies); not screened"))
            } else if (!is.null(traps) && nrow(traps)) {
              # the plan path ends its trap note with the same suffix, so the
              # batch wrapper and a one-target plan stay byte-identical
              notes <- c(notes, "trap_scope = plan")
            }
            verdict <- if (any(failed)) {
              "warn"
            } else if (any(unevaluated)) {
              "unknown"
            } else {
              "pass"
            }
            judged <- apply_trap_verdict(verdict, sum(failed), trap_hits, trap_policy)
            n_fail <- judged$n_fail
            verdict <- judged$verdict
            # a declared but empty layer screened nothing: the verdict cannot
            # stay a pass/warn and cannot claim a scope that ran
            if (identical(trap_scope, "empty") && verdict %in% c("pass", "warn", "unknown")) {
              verdict <- "unknown"
            }
            cause <- verdict_cause(
              failed = chk$criterion[failed],
              unknown = chk$criterion[unevaluated],
              trap_hits = trap_hits,
              verdict = verdict,
              trap_scope = trap_scope
            )
            if (!is.null(traps) && nrow(traps)) {
              # the plot draws the same set the verdict screened
              attr(a, "traps") <- traps
            }
            list(
              row = row(
                strand = a$strand, amplicon = a$assay$amplicon[1],
                discrimination = a$efficiency$discrimination[1],
                n_fail = n_fail,
                n_unknown = sum(unevaluated),
                verdict = verdict,
                note = if (length(notes)) paste(notes, collapse = "; ") else NA_character_,
                reason = cause$reason, reason_kind = cause$reason_kind,
                trap_hits_n = nrow(trap_hits)
              ),
              marker = a
            )
          }
        },
        error = function(e) {
          msg <- conditionMessage(e)
          # the design threw before any check ran: one unevaluated unit, and
          # the error message is the reason (T-VERDICT-REASON)
          list(
            row = row(
              n_fail = 0L, n_unknown = 1L, verdict = "error",
              note = msg, reason = msg, reason_kind = "unevaluated"
            ),
            marker = NULL
          )
        }
      ),
      warning = function(w) {
        cap$warns <- c(cap$warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    # surface any assembly warnings on an otherwise built assay
    if (length(cap$warns) && res$row$verdict %in% c("pass", "warn", "unknown")) {
      res$row$verdict <- if (res$row$verdict == "pass") "warn" else res$row$verdict
      res$row$note <- paste(c(res$row$note[!is.na(res$row$note)], cap$warns), collapse = "; ")
      # A warning is the reason only when no check, trap or unevaluated row
      # already explains the verdict; otherwise it stays in `note` (the machine
      # reason names the decisive cause).  `is.na(reason_kind)` here means the
      # row was a pass, so a build warning always has `n_fail = 0`.
      if (is.na(res$row$reason_kind)) {
        res$row$reason_kind <- "build_warning"
        res$row$reason <- paste(cap$warns, collapse = "; ")
      }
    }
    res
  }

  if (is.null(BPPARAM)) {
    n <- nrow(loci)
    id <- cli::cli_progress_bar(gettext("Designing KASP markers"), total = n)
    parts <- purrr::imap(seq_len(n), function(i, ...) {
      cli::cli_progress_update(id = id)
      one(loci$chrom[i], loci$pos[i], loci$ref[i], loci$alt[i],
        cores = getOption("tidymarkers.cores", 1L)
      )
    })
    cli::cli_progress_done(id = id)
  } else {
    # one parent build, then every worker only opens an existing shard
    index_prebuild(genome)
    parts <- bp_lapply(seq_len(nrow(loci)), function(i) {
      worker_biostrings()
      one(loci$chrom[i], loci$pos[i], loci$ref[i], loci$alt[i], cores = 1L)
    }, BPPARAM)
  }
  # the assays travel as an attribute: the verdict schema stays exactly the one
  # callers already parse, while `as_marker_solved()` can still reach the designs
  out <- purrr::list_rbind(lapply(parts, `[[`, "row"))
  attr(out, "markers") <- lapply(parts, `[[`, "marker")
  class(out) <- c("marker_batch", class(out))
  out
}

#' One row per locus: the verdict and its machine-readable reason
#'
#' A report prints the verdict, so it must print *why*: this projects
#' [design_kasp_markers()] into the columns that answer "why is this row not a
#' pass?", without guessing from `n_fail` alone.  A build warning has
#' `reason_kind = "build_warning"` and `n_fail = 0`; a failed check has
#' `"checks"` / `"offtarget"` and `n_fail > 0`; a trap hit has `"trap"`; a
#' declared but empty trap layer has `"trap_empty"`, `trap_scope = "empty"` and
#' `trap_n = 0`; an unevaluated row has `"unevaluated"` and `n_unknown > 0`.
#'
#' @param x a `marker_batch` report from [design_kasp_markers()].
#' @return a tibble with `marker`, `verdict`, `n_fail`, `n_unknown`,
#'   `trap_scope`, `trap_n`, `trap_hits_n`, `reason_kind`, `reason`.
#'   `marker` is `chrom:pos:ref>alt`, the same label [as_marker_solved()] uses.
#' @examples
#' \dontrun{
#' genome <- ath_genome()
#' loci <- tibble::tibble(chrom = "Chr4", pos = 269090L, ref = "G", alt = "A")
#' marker_design_summary(design_kasp_markers(genome, loci))
#' }
#' @family design
#' @export
marker_design_summary <- function(x) {
  need_cols(
    x,
    c(
      "chrom", "pos", "ref", "alt", "verdict", "n_fail", "n_unknown",
      "trap_scope", "trap_n", "trap_hits_n", "reason_kind", "reason"
    ),
    arg = "x"
  )
  tibble::tibble(
    marker = paste0(x$chrom, ":", x$pos, ":", x$ref, ">", x$alt),
    verdict = x$verdict,
    n_fail = x$n_fail,
    n_unknown = x$n_unknown,
    trap_scope = x$trap_scope,
    trap_n = x$trap_n,
    trap_hits_n = x$trap_hits_n,
    reason_kind = x$reason_kind,
    reason = x$reason
  )
}
