# =============================================================================
#  panel_primers.R  --  design the primers a candidate panel needs to screen
# =============================================================================
#  `panel_from_gwas()` deliberately stops at candidate loci: it does not touch a
#  genome.  A one-pot claim needs the cross-dimer screen, and that needs primers,
#  so this is the bridge from a candidate panel to `optimize_panel()` input.
#
#  A locus is designed only when the genome has its chromosome and the requested
#  flank lies inside it.  Every locus is reported in `design` as `designed`,
#  `failed` (every allowed chemistry returned a verdict and none designed),
#  `budget_exceeded` (the locus crossed its screen budget) or `no_sequence`
#  (chromosome or flank unavailable), so a missing genome cannot read as a clean
#  panel and one dead chemistry cannot read as a dead locus.
# =============================================================================

#' Design primers for a candidate panel
#'
#' Runs each candidate locus through the plan's whole chemistry ladder
#' ([plan_schemes()] + [solve_one()]), cheapest chemistry first, and returns the
#' `assays` data frame [optimize_panel()] needs, including the `primers`
#' list-column that turns on its cross-dimer screen.
#'
#' @param panel A `marker_panel_candidates` (from [panel_from_gwas()]) or a data
#'   frame with `locus`, `chrom`, `pos`, `ref` and `alt`.
#' @param genome A `marker_genome` (or `DNAStringSet`) covering every `chrom`.
#' @param flank Flanking bases on each side handed to the designers.
#' @param on_failure What to do when the first locus cannot be designed
#'   (`failed`, `budget_exceeded` or `no_sequence`): `"stop"` (default) aborts
#'   with the locus, reason and counts so far; `"collect"` records it and
#'   continues, which is only appropriate when the caller wants the full table.
#' @param max_seconds_per_locus Wall-clock screen budget for one locus, in
#'   seconds (`Inf` disables it).  The locus is recorded as `budget_exceeded` -
#'   a separate status from `failed` - when it crosses the budget before a
#'   chemistry designs; the arms designer also charges its projected screens up
#'   front, so a hopeless ladder stops early instead of being paid in full.
#' @param schemes Chemistries the ladder may use (see [marker_schemes()]);
#'   `NULL` (default) means every designable scheme, walked cheapest-first.
#' @param haplotypes Optional merged callset (a tidy haplotype table with
#'   `haplotype`, `freq`, `chrom`, `pos`, `ref`, `alt`, see
#'   [assemble_kasp_assay()]).  When given, a locus every chemistry refused is
#'   retried on a linked proxy variant at `r2 >= ld_min`, and the assay records
#'   which variant it was designed on.  Without it, `failed` means exactly what
#'   it says.
#' @param ld_min Lower bound on the proxy's `r2` with the target locus.
#' @param ld_window Half-width, in bp, of the callset window searched for a
#'   proxy.  The distance is recorded, never inferred.
#' @param ... Further arguments passed to every designer (see
#'   [marker_design_at()]).
#' @return An S3 `marker_panel_assays` list:
#' * `assays` - one row per designed locus: `label`, `locus`, `chrom`, `pos`,
#'   `ref`, `alt`, `scheme`, `tm`, `amplicon`, `cost`, the `primers`
#'   list-column, and `proxy`/`ld_r2`/`ld_distance` for a proxy design;
#' * `design` - one row per input locus: `locus`, `status` (`designed`,
#'   `failed`, `budget_exceeded`, `no_sequence`), `reason`, `scheme` (the
#'   chemistry that designed it), `elapsed` seconds, `screens` (genome-wide PCR
#'   scans this locus paid, see `genome_screen_count()`) and the proxy columns;
#' * `counts` - named counts of `designed`, `failed`, `budget_exceeded` and
#'   `no_sequence`;
#' * `by_scheme` - designed loci per chemistry;
#' * `attempts` - every (locus, scheme) verdict with its cost and cause;
#' * `genome` - the genome `build` and `path` when known.
#' @details A locus whose chromosome or flank is absent is `no_sequence`, not a
#'   failed design: the difference says whether another genome could help.  A
#'   panel `build` that disagrees with `genome$build` is an error.  The default
#'   `on_failure = "stop"` makes a systematic design failure fail fast instead of
#'   dissolving into a long `design` table; pass `"collect"` explicitly to keep
#'   going.  Each locus prints `locus i/n status=... scheme=... reason=... s=...`
#'   so a slow run leaves a progress trail.  A locus is `failed` only after
#'   every allowed chemistry returned a verdict and (when a callset was given)
#'   no proxy cleared `ld_min`.
#' @examples
#' genome <- read_genome_fasta(
#'   system.file("extdata", "example_region.fa", package = "tidymarkers")
#' )
#' panel <- data.frame(
#'   locus = "missing", chrom = "Chr9", pos = 100L, ref = "A", alt = "G"
#' )
#' panel_design_primers(panel, genome, flank = 300L, on_failure = "collect")$counts
#' @family plan
#' @export
panel_design_primers <- function(panel, genome, flank = 300L,
                                 on_failure = c("stop", "collect"),
                                 max_seconds_per_locus = 21600,
                                 schemes = NULL, haplotypes = NULL,
                                 ld_min = 0.8, ld_window = 50000L, ...) {
  on_failure <- match.arg(on_failure)
  budget_ok <- is.numeric(max_seconds_per_locus) &&
    length(max_seconds_per_locus) == 1L &&
    !is.na(max_seconds_per_locus) &&
    max_seconds_per_locus > 0
  if (!budget_ok) {
    abort_msg("`max_seconds_per_locus` must be one positive number or `Inf`.")
  }
  ld_ok <- is.numeric(ld_min) && length(ld_min) == 1L && !is.na(ld_min) &&
    ld_min > 0 && ld_min <= 1
  if (!ld_ok) {
    abort_msg("`ld_min` must be one number in (0, 1].")
  }
  if (!is_whole_number(ld_window) || ld_window < 1L) {
    abort_msg("`ld_window` must be one positive whole number of bases.")
  }
  ld_window <- as.integer(ld_window)
  if (inherits(panel, "marker_panel_candidates")) {
    panel <- panel$candidates
  }
  if (!is.data.frame(panel)) {
    abort_msg("`panel` must be a data frame or a `marker_panel_candidates`.")
  }
  need_cols(
    panel, c("locus", "chrom", "pos", "ref", "alt"),
    arg = "panel",
    i = gettext("A candidate locus needs {.field locus}, {.field chrom}, {.field pos}, {.field ref} and {.field alt}.")
  )
  if (!is_whole_number(flank) || flank < 0L) {
    abort_msg("`flank` must be one non-negative whole number, not {.val {flank}}.")
  }
  flank <- as.integer(flank)
  if (!inherits(genome, "marker_genome") && !inherits(genome, "DNAStringSet")) {
    abort_msg("`genome` must be a `marker_genome` or a `DNAStringSet`.")
  }
  check_build <- "build" %in% names(panel) && inherits(genome, "marker_genome")
  if (check_build && !is.null(genome$build)) {
    bad <- unique(panel$build[!is.na(panel$build) & panel$build != genome$build])
    if (length(bad)) {
      abort_msg(
        "`panel` build {.val {bad}} is not the genome build {.val {genome$build}}.",
        i = "Design the panel against the genome it was called on."
      )
    }
  }

  targets_tbl <- tibble::tibble(
    locus = as.character(panel$locus),
    chrom = as.character(panel$chrom),
    pos = as.integer(panel$pos),
    ref = toupper(as.character(panel$ref)),
    alt = toupper(as.character(panel$alt))
  )
  plan <- marker_plan(genome, targets = targets_tbl)
  plan <- plan + marker_tech(schemes = schemes)
  if (!is.null(haplotypes)) {
    plan <- plan + marker_context(haplotypes = haplotypes)
  }
  # every allowed chemistry, cheapest first: the ladder is the policy, not the
  # arms designer, so a locus is `failed` only when the whole ladder is
  ladder <- plan_schemes(plan)
  dots <- list(...)
  # the arms designer is the only one that takes a screen budget; handing it to
  # another designer's own `...` surfaces as an unused argument in an inner call
  dots$max_seconds <- max_seconds_per_locus
  cache <- new.env(parent = emptyenv())

  n <- nrow(panel)
  assays <- vector("list", n)
  status <- rep(NA_character_, n)
  reason <- rep(NA_character_, n)
  designed_by <- rep(NA_character_, n)
  elapsed_s <- rep(NA_real_, n)
  screens_s <- rep(0L, n)
  proxy_s <- rep(FALSE, n)
  ld_r2_s <- rep(NA_real_, n)
  ld_distance_s <- rep(NA_real_, n)
  attempt_rows <- vector("list", n)

  for (i in seq_len(n)) {
    t0 <- proc.time()[["elapsed"]]
    screens_before <- genome_screen_count(genome)
    row <- targets_tbl[i, , drop = FALSE]
    locus <- row$locus
    chrom <- row$chrom
    pos <- check_coord(row$pos, "pos")
    len <- tryCatch(genome_length(genome, chrom), error = function(e) NULL)
    if (is.null(len)) {
      status[[i]] <- "no_sequence"
      reason[[i]] <- paste0("unknown sequence ", chrom)
    } else if (pos - flank < 1L || pos + flank > len) {
      status[[i]] <- "no_sequence"
      reason[[i]] <- paste0("flank ", flank, " outside ", chrom, " (", len, " bp)")
    } else {
      target <- plan$targets[i, , drop = FALSE]
      # a designer's message is the only place a refusal names its threshold
      design_msgs <- character()
      res <- withCallingHandlers(
        solve_one(plan, target, ladder, dots, cache),
        message = function(m) {
          design_msgs <<- c(design_msgs, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      attempts <- res$attempts
      designed <- NULL
      proxy <- NULL
      if (isTRUE(res$ok)) {
        designed <- res$marker
        designed_by[[i]] <- res$scheme
      } else if (!is.null(haplotypes)) {
        # chemistry is exhausted: a linked variant is still a locus a lab can
        # genotype, but only when the callset measures the link - never assumed
        proxy <- panel_ld_proxy(row, haplotypes, ld_min, ld_window)
        if (!is.null(proxy)) {
          proxy_target <- tibble::tibble(
            locus = locus, chrom = proxy$chrom, pos = proxy$pos,
            ref = proxy$ref, alt = proxy$alt
          )
          proxy_plan <- plan
          proxy_plan$targets <- normalise_targets(proxy_target)
          pres <- solve_one(proxy_plan, proxy_plan$targets, ladder, dots, cache)
          attempts <- dplyr::bind_rows(attempts, pres$attempts)
          if (isTRUE(pres$ok)) {
            designed <- pres$marker
            designed_by[[i]] <- pres$scheme
            proxy_s[[i]] <- TRUE
            ld_r2_s[[i]] <- as.numeric(proxy$r2)
            ld_distance_s[[i]] <- as.numeric(proxy$distance)
          } else {
            proxy <- NULL
          }
        }
      }
      elapsed_now <- proc.time()[["elapsed"]] - t0
      if (!is.null(designed)) {
        built <- tryCatch(
          panel_assay_row(
            locus = locus, marker = designed, scheme = designed_by[[i]],
            variant = if (is.null(proxy)) row else proxy,
            ldp = proxy
          ),
          error = function(e) e
        )
        if (inherits(built, "error")) {
          status[[i]] <- "failed"
          reason[[i]] <- conditionMessage(built)
          designed_by[[i]] <- NA_character_
        } else {
          assays[[i]] <- built
          status[[i]] <- "designed"
        }
      } else if (elapsed_now > max_seconds_per_locus) {
        status[[i]] <- "budget_exceeded"
        reason[[i]] <- paste0(
          "crossed max_seconds_per_locus (", max_seconds_per_locus, " s)"
        )
      } else {
        status[[i]] <- "failed"
        reason[[i]] <- panel_exhausted_reason(attempts, design_msgs, haplotypes, ld_min)
      }
      if (!is.null(attempts) && nrow(attempts)) {
        attempts$locus <- locus
        attempt_rows[[i]] <- attempts
      }
    }
    elapsed <- round(proc.time()[["elapsed"]] - t0, 1)
    elapsed_s[[i]] <- elapsed
    screens_s[[i]] <- genome_screen_count(genome) - screens_before
    cat(sprintf(
      "locus %d/%d %s status=%s scheme=%s reason=%s s=%.1f\n",
      i, n, locus, status[[i]],
      if (is.na(designed_by[[i]])) "-" else designed_by[[i]],
      if (is.na(reason[[i]])) "-" else reason[[i]], elapsed
    ))
    if (!identical(status[[i]], "designed") && identical(on_failure, "stop")) {
      counts <- panel_counts(status[seq_len(i)])
      abort_msg(sprintf(
        paste0(
          "`panel_design_primers()` stopped at locus %d/%d (%s): %s - %s. ",
          "Counts so far: designed=%d, failed=%d, budget_exceeded=%d, ",
          "no_sequence=%d. Use `on_failure = \"collect\"` to continue."
        ),
        i, n, locus, status[[i]], sub("[.]+$", "", reason[[i]]),
        counts[["designed"]], counts[["failed"]], counts[["budget_exceeded"]],
        counts[["no_sequence"]]
      ))
    }
  }

  designed <- status == "designed"
  attempts_tbl <- if (any(vapply(
    attempt_rows,
    function(x) if (is.null(x)) 0L else nrow(x), integer(1)
  ) > 0L)) {
    dplyr::bind_rows(attempt_rows) |>
      dplyr::select(dplyr::any_of(c("locus", "scheme", "cost", "ok", "cause")))
  } else {
    tibble::tibble(
      locus = character(), scheme = character(), cost = numeric(),
      ok = logical(), cause = character()
    )
  }
  structure(
    list(
      assays = if (any(designed)) purrr::list_rbind(assays[designed]) else empty_panel_assays(),
      design = tibble::tibble(
        locus = targets_tbl$locus, status = status, reason = reason,
        scheme = designed_by, elapsed = elapsed_s, screens = screens_s,
        proxy = proxy_s, ld_r2 = ld_r2_s, ld_distance = ld_distance_s
      ),
      counts = panel_counts(status),
      by_scheme = table(designed_by[designed]),
      attempts = attempts_tbl,
      genome = list(
        build = if (inherits(genome, "marker_genome")) genome$build else NA_character_,
        path = if (inherits(genome, "marker_genome")) genome$path else NA_character_
      )
    ),
    class = c("marker_panel_assays", "list")
  )
}

#' One assay row for a designed panel locus
#' @keywords internal
#' @noRd
panel_assay_row <- function(locus, marker, scheme, variant, ldp = NULL) {
  primers <- marker_primers(marker)
  tm <- tryCatch(
    mean(primer_tm(primers, conditions = scheme_conditions(scheme)), na.rm = TRUE),
    error = function(e) NA_real_
  )
  variant <- tibble::as_tibble(variant)
  tibble::tibble(
    label = as.character(locus),
    locus = as.character(locus),
    chrom = as.character(variant$chrom),
    pos = as.integer(variant$pos),
    ref = as.character(variant$ref),
    alt = as.character(variant$alt),
    scheme = as.character(scheme),
    tm = tm,
    amplicon = panel_amplicon_bp(marker),
    cost = unname((KASP_TECH_COSTS[scheme] %||% NA_real_)),
    primers = list(primers),
    proxy = !is.null(ldp),
    ld_r2 = if (is.null(ldp)) NA_real_ else as.numeric(ldp$r2),
    ld_distance = if (is.null(ldp)) NA_real_ else as.numeric(ldp$distance)
  )
}

#' Amplicon length a designed marker implies, where it records one
#' @keywords internal
#' @noRd
panel_amplicon_bp <- function(marker) {
  bp <- tryCatch(
    {
      a <- marker$amplicon
      if (is.data.frame(a) && all(c("start", "end") %in% names(a))) {
        as.numeric(a$end[1L] - a$start[1L] + 1L)
      } else if (is.numeric(a) && length(a)) {
        as.numeric(a[1L])
      } else if (is.numeric(marker$outer$product) && length(marker$outer$product)) {
        as.numeric(marker$outer$product[1L])
      } else if (is.numeric(marker$primers$product) && length(marker$primers$product)) {
        as.numeric(marker$primers$product[1L])
      } else {
        NA_real_
      }
    },
    error = function(e) NA_real_
  )
  bp
}

#' Why a locus has no assay after the whole ladder returned a verdict
#' @keywords internal
#' @noRd
panel_exhausted_reason <- function(attempts, design_msgs, haplotypes, ld_min) {
  detail <- if (!is.null(attempts) && nrow(attempts)) {
    paste0(
      attempts$scheme, ": ",
      ifelse(is.na(attempts$cause), "no marker", attempts$cause)
    )
  } else {
    character(0)
  }
  lead <- if (length(detail)) {
    paste0("all ", nrow(attempts), " schemes exhausted: ", paste(unique(detail), collapse = "; "))
  } else {
    "no scheme was available"
  }
  if (length(design_msgs)) {
    lead <- paste0(lead, "; designer said: ", paste(unique(trimws(design_msgs)), collapse = "; "))
  }
  if (is.null(haplotypes)) {
    lead
  } else {
    paste0(lead, "; no proxy at r2 >= ", ld_min)
  }
}

#' The best linked proxy for a locus in the merged callset
#'
#' Measures `r2` from the phased carrier dosages ([panel_dosage()]) between the
#' locus and every other callset variant inside `ld_window`, and returns the
#' best one clearing `ld_min` (higher `r2` first, then shorter distance).  A
#' locus the callset does not carry has no measured `r2`, so it is not proxied:
#' an invented link is worse than an honest failure.
#' @keywords internal
#' @noRd
panel_ld_proxy <- function(locus, haplotypes, ld_min, ld_window) {
  need <- c("haplotype", "chrom", "pos", "alt")
  if (!is.data.frame(haplotypes) || !all(need %in% names(haplotypes))) {
    return(NULL)
  }
  haps <- tibble::as_tibble(haplotypes)
  haps$pos <- as.integer(haps$pos)
  lead <- tibble::tibble(
    chrom = as.character(locus$chrom), pos = as.integer(locus$pos),
    alt = as.character(locus$alt)
  )
  carriers <- unique(haps$haplotype[
    haps$chrom == lead$chrom & haps$pos == lead$pos & haps$alt == lead$alt
  ])
  if (!length(carriers)) {
    return(NULL)
  }
  cols <- intersect(c("chrom", "pos", "ref", "alt"), names(haps))
  cand <- unique(haps[haps$chrom == lead$chrom, cols])
  cand <- cand[
    cand$pos >= lead$pos - ld_window & cand$pos <= lead$pos + ld_window, ,
    drop = FALSE
  ]
  cand <- cand[!(cand$pos == lead$pos & cand$alt == lead$alt), , drop = FALSE]
  if (!nrow(cand)) {
    return(NULL)
  }
  best <- NULL
  for (j in seq_len(nrow(cand))) {
    pair <- dplyr::bind_rows(lead, cand[j, c("chrom", "pos", "alt")])
    dosage <- panel_dosage(pair, haps)
    if (ncol(dosage) < 2L || stats::sd(dosage[, 1L]) == 0) {
      next
    }
    r2 <- suppressWarnings(stats::cor(dosage[, 1L], dosage[, 2L])^2)
    if (is.na(r2) || r2 < ld_min) {
      next
    }
    distance <- abs(cand$pos[j] - lead$pos)
    if (is.null(best) || r2 > best$r2 || (r2 == best$r2 && distance < best$distance)) {
      best <- list(
        chrom = as.character(cand$chrom[j]), pos = as.integer(cand$pos[j]),
        ref = if ("ref" %in% names(cand)) as.character(cand$ref[j]) else NA_character_,
        alt = as.character(cand$alt[j]), r2 = r2, distance = distance
      )
    }
  }
  best
}

#' Named counts of the four locus statuses
#' @keywords internal
#' @noRd
panel_counts <- function(status) {
  c(
    designed = sum(status == "designed", na.rm = TRUE),
    failed = sum(status == "failed", na.rm = TRUE),
    budget_exceeded = sum(status == "budget_exceeded", na.rm = TRUE),
    no_sequence = sum(status == "no_sequence", na.rm = TRUE)
  )
}

empty_panel_assays <- function() {
  tibble::tibble(
    label = character(), locus = character(), chrom = character(), pos = integer(),
    ref = character(), alt = character(), scheme = character(), tm = numeric(),
    amplicon = numeric(), cost = numeric(), primers = list(),
    proxy = logical(), ld_r2 = numeric(), ld_distance = numeric()
  )
}

#' @export
#' @method print marker_panel_assays
print.marker_panel_assays <- function(x, ...) {
  cat(glue::glue(
    "<marker_panel_assays> {x$counts[['designed']]} designed, ",
    "{x$counts[['failed']]} failed, {x$counts[['budget_exceeded']]} budget exceeded, ",
    "{x$counts[['no_sequence']]} no sequence"
  ), "\n", sep = "")
  if (length(x$by_scheme) && sum(x$by_scheme)) {
    used <- x$by_scheme[x$by_scheme > 0L]
    cat("designed by:", paste0(names(used), "=", as.integer(used), collapse = ", "), "\n")
  }
  exceeded <- x$design$locus[x$design$status == "budget_exceeded"]
  if (length(exceeded)) {
    cat("budget exceeded:", paste(exceeded, collapse = ", "), "\n")
  }
  invisible(x)
}
