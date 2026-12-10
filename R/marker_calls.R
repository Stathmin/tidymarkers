# =============================================================================
#  marker_calls.R  --  wet-lab genotype calls, the evidence a design cannot make
# =============================================================================
#  A designed KASP assay is a hypothesis about DNA.  The only thing that turns
#  it into a validated marker is a plate of calls from a laboratory: which
#  sample, which marker, and what the readout said.  This file is that door.
#
#  Four rules, and they are deliberately small:
#    * a call is ordinal and named ("REF", "HET", "ALT", "UNCALLED"), never a
#      fluorescence number or a probability;
#    * call rate is per (plate, marker), because a plate that failed is not a
#      marker that failed, and pooling plates hides the difference;
#    * concordance needs a truth genotype (sample, marker, genotype).  Without
#      one it is `NA`, not a zero and not a one;
#    * a marker is validated only when a call rate, a truth genotype and no
#      discordant call exist.  A call rate alone says the readout produced a
#      call, not that the call is right.
#
#  Nothing here aggregates across markers or plates into a single success rate.
#  The report keeps one row per marker and plate, so a failure has an address.
# =============================================================================

#' The four call classes a KASP readout may report
#'
#' `UNCALLED` is the absence of a call, not a genotype.  It stays in the table
#' so the call-rate denominator keeps every loaded sample; dropping the row
#' would turn a plate that failed into a plate that was never run.
#' @keywords internal
#' @noRd
marker_call_classes <- function() {
  c("REF", "HET", "ALT", "UNCALLED")
}

#' Normalise a call or truth genotype, refusing an unknown word
#'
#' Laboratory exports spell the same class differently (`A/A`, `AA`, `0` for a
#' reference homozygote; `NC`, `N/A` and an empty cell for a no-call).  The
#' accepted spellings are listed here once, so the importer does not guess.
#' @param x the values to normalise.
#' @param what `"call"` or `"genotype"` for the message.
#' @param allow_uncalled whether an empty or `NA` value means `UNCALLED`.
#' @keywords internal
#' @noRd
normalise_marker_call <- function(x, what = "call", allow_uncalled = TRUE) {
  key <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(key))
  out[key %in% c("ref", "hom_ref", "ref/ref", "a/a", "a:a", "x:x", "aa", "0")] <- "REF"
  out[key %in% c("het", "het/het", "a/b", "a:b", "x:y", "ab", "1")] <- "HET"
  out[key %in% c("alt", "hom_alt", "alt/alt", "b/b", "b:b", "y:y", "bb", "2")] <- "ALT"
  if (allow_uncalled) {
    out[key %in% c("uncalled", "no_call", "nocall", "nc", "na", "n/a", "") | is.na(key)] <- "UNCALLED"
  }
  bad <- is.na(out)
  if (any(bad)) {
    values <- unique(key[bad])
    values <- values[!is.na(values)]
    abort_msg(
      "Unknown {what} value(s): {paste(utils::head(values, 10L), collapse = ', ')}.",
      i = "Accepted calls: {paste(marker_call_classes(), collapse = ', ')}.",
      i = "First bad row(s): {paste(utils::head(which(bad), 10L), collapse = ', ')}."
    )
  }
  out
}

#' Check the identifying columns of a call table
#'
#' @keywords internal
#' @noRd
check_call_ids <- function(x, cols, what) {
  for (col in cols) {
    v <- trimws(as.character(x[[col]]))
    bad <- is.na(v) | !nzchar(v)
    if (any(bad)) {
      abort_msg(
        "`{what}` has an empty {col} on row(s) {paste(utils::head(which(bad), 10L), collapse = ', ')}."
      )
    }
    x[[col]] <- v
  }
  x
}

#' Turn a data frame into the call table the report reads
#'
#' Required columns are `plate`, `sample`, `marker` and `call`; `well` is
#' optional.  With `well`, a plate may not load the same well twice; without
#' it, a plate may not carry two rows for the same sample and marker.  The same
#' sample on two different wells is kept: a re-run is an observation, not a
#' duplicate.
#' @keywords internal
#' @noRd
as_marker_calls <- function(x, what = "calls") {
  if (!is.data.frame(x)) {
    abort_msg("`{what}` must be a data frame or a path to a CSV file.")
  }
  need <- c("plate", "sample", "marker", "call")
  missing <- setdiff(need, names(x))
  if (length(missing)) {
    abort_msg(
      "`{what}` is missing column(s): {paste(missing, collapse = ', ')}.",
      i = "Required: {paste(need, collapse = ', ')}; optional: well."
    )
  }
  x <- check_call_ids(x, c("plate", "sample", "marker"), what)
  well <- if ("well" %in% names(x)) trimws(as.character(x$well)) else rep(NA_character_, nrow(x))
  call <- normalise_marker_call(x$call, what = "call")
  out <- tibble::tibble(
    plate = as.character(x$plate),
    well = well,
    sample = as.character(x$sample),
    marker = as.character(x$marker),
    call = call
  )
  key <- if ("well" %in% names(x) && !anyNA(well)) {
    paste(out$plate, out$well, sep = "\r")
  } else {
    paste(out$plate, out$sample, out$marker, sep = "\r")
  }
  dup <- unique(key[duplicated(key)])
  if (length(dup)) {
    abort_msg(
      "`{what}` repeats a well/sample {length(dup)} time(s): {paste(utils::head(dup, 10L), collapse = '; ')}.",
      i = "With `well`, unique (plate, well); without it, unique (plate, sample, marker)."
    )
  }
  out
}

#' Read one CSV with every column as text
#'
#' The two input tables are small and their identifiers must stay text (`01`
#' is not sample 1).  One reader keeps the call and truth imports on the same
#' `NA` rules.
#' @keywords internal
#' @noRd
read_marker_table <- function(path, what) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    abort_msg("`{what}` must be one file name.")
  }
  if (!fs::file_exists(path)) {
    abort_msg("`{what}` does not name a file: {path}.")
  }
  readr::read_csv(
    path,
    col_types = readr::cols(.default = readr::col_character()),
    na = c("", "NA"),
    progress = FALSE,
    show_col_types = FALSE
  )
}

#' Import a wet-lab KASP call ledger
#'
#' Reads one row per loaded sample well from a CSV: `plate`, `sample`, `marker`
#' and `call`, plus an optional `well`.  `call` accepts `REF`/`HET`/`ALT`/
#' `UNCALLED` and the common spellings (`A/A`, `AA`, `0`; `A/B`, `AB`, `1`;
#' `B/B`, `BB`, `2`; the KASP cluster forms `A:A`/`A:B`/`B:B` and
#' `X:X`/`X:Y`/`Y:Y`; `NC`, `N/A`, empty) listed in the message for an unknown
#' value.  The table is returned as character columns and validated; no call
#' rate or concordance is computed until [marker_validation_report()] joins a
#' truth genotype.
#'
#' Control wells (NTC) must not be exported into this table: an NTC is not a
#' sample and would sit in the call-rate denominator.  A plate whose export
#' includes controls must drop them before import, or the call rate will be
#' low for a reason that has nothing to do with the assay.
#' @param path a CSV file.
#' @return a tibble with `plate`, `well`, `sample`, `marker` and `call`.
#' @examples
#' calls <- data.frame(
#'   plate = "P1", sample = c("S1", "S2"), marker = "M1",
#'   call = c("REF", "HET")
#' )
#' path <- tempfile(fileext = ".csv")
#' utils::write.csv(calls, path, row.names = FALSE)
#' marker_calls_import(path)
#' @family plan
#' @export
marker_calls_import <- function(path) {
  raw <- read_marker_table(path, "path")
  as_marker_calls(raw, what = "calls")
}

#' Check a truth-genotype table
#'
#' Truth is one row per (sample, marker): the genotype the sample is known to
#' carry, from a control line, a parent-derived allele or another platform.
#' `UNCALLED` is not a truth and is refused.
#' @keywords internal
#' @noRd
as_marker_truth <- function(x) {
  if (!is.data.frame(x)) {
    abort_msg("`truth` must be a data frame with `sample`, `marker` and `genotype`.")
  }
  need <- c("sample", "marker", "genotype")
  missing <- setdiff(need, names(x))
  if (length(missing)) {
    abort_msg(
      "`truth` is missing column(s): {paste(missing, collapse = ', ')}.",
      i = "Required: {paste(need, collapse = ', ')}."
    )
  }
  x <- check_call_ids(x, c("sample", "marker"), "truth")
  out <- tibble::tibble(
    sample = as.character(x$sample),
    marker = as.character(x$marker),
    genotype = normalise_marker_call(x$genotype, what = "truth genotype", allow_uncalled = FALSE)
  )
  key <- paste(out$sample, out$marker, sep = "\r")
  dup <- unique(key[duplicated(key)])
  if (length(dup)) {
    abort_msg(
      "`truth` repeats a (sample, marker) {length(dup)} time(s): {paste(utils::head(dup, 10L), collapse = '; ')}.",
      i = "Use one truth genotype per sample and marker."
    )
  }
  out
}

#' The designed markers the report has to account for
#' @keywords internal
#' @noRd
designed_marker_ids <- function(designed) {
  if (is.data.frame(designed)) {
    if (!"marker" %in% names(designed)) {
      abort_msg("`designed` data frame has no `marker` column.")
    }
    ids <- as.character(designed$marker)
  } else {
    ids <- as.character(designed)
  }
  ids <- trimws(ids)
  bad <- is.na(ids) | !nzchar(ids)
  if (any(bad)) {
    abort_msg("`designed` contains an empty marker id.")
  }
  unique(ids)
}

#' The empty call table, for a design with no laboratory run
#' @keywords internal
#' @noRd
empty_marker_calls <- function() {
  tibble::tibble(
    plate = character(0), well = character(0), sample = character(0),
    marker = character(0), call = character(0)
  )
}

#' Report designed, called and concordant markers per plate
#'
#' Joins the designed marker ids to a call ledger and, when supplied, to a
#' truth-genotype table.  Every designed marker gets a row even when no
#' laboratory has run it: `wells = 0`, `call_rate = NA` and
#' `missing_input` naming the file and columns that are absent.  A marker that
#' appears in the calls but not in `designed` is kept with `designed = FALSE`,
#' so a stray marker is visible rather than silently dropped.
#'
#' `validated` is `TRUE` only when a call rate, a truth genotype and no
#' discordant call exist for that marker and plate.  A call rate without truth
#' is not validation, a truth with no calls is not validation, and one
#' disagreeing call refuses validation rather than hiding behind a percentage.
#' `validation` names the state (`no_call_rate`, `no_calls`, `no_truth`,
#' `discordant`, `validated`) so the boolean never travels without its reason.
#' The counts stay visible (`wells`, `called`, `comparable`, `concordant`) so a
#' reader can see the denominator behind the rate; no minimum sample size is
#' invented here.
#' @param designed marker ids (character) or a data frame with a `marker`
#'   column, e.g. the designed rows of a panel table.
#' @param calls a call table from [marker_calls_import()], a CSV path, or
#'   `NULL` for "no laboratory run yet".
#' @param truth a data frame with `sample`, `marker` and `genotype` (`REF`,
#'   `HET` or `ALT`), a CSV path, or `NULL` when no truth genotypes exist.
#' @return a tibble with `marker`, `plate`, `designed`, `wells`, `called`,
#'   `call_rate`, `concordant`, `comparable`, `concordance`, `validation`,
#'   `validated` and `missing_input`.
#' @examples
#' calls <- data.frame(
#'   plate = "P1", sample = c("S1", "S2", "S3"), marker = "M1",
#'   call = c("REF", "HET", "UNCALLED")
#' )
#' truth <- data.frame(sample = c("S1", "S2"), marker = "M1", genotype = c("REF", "ALT"))
#' marker_validation_report(c("M1", "M2"), calls, truth)
#' @family plan
#' @export
marker_validation_report <- function(designed, calls = NULL, truth = NULL) {
  ids <- designed_marker_ids(designed)
  if (is.null(calls)) {
    calls <- empty_marker_calls()
  } else if (is.character(calls) && length(calls) == 1L) {
    calls <- marker_calls_import(calls)
  } else {
    calls <- as_marker_calls(calls)
  }
  truth <- if (is.null(truth)) {
    NULL
  } else if (is.character(truth) && length(truth) == 1L) {
    as_marker_truth(read_marker_table(truth, "truth"))
  } else {
    as_marker_truth(truth)
  }

  # call rate per (marker, plate): every loaded well is a denominator entry
  if (nrow(calls)) {
    calls$.called <- calls$call != "UNCALLED"
    rate <- calls |>
      dplyr::group_by(.data$marker, .data$plate) |>
      dplyr::summarise(
        wells = dplyr::n(),
        called = sum(.data$.called),
        .groups = "drop"
      )
  } else {
    rate <- tibble::tibble(
      marker = character(0), plate = character(0),
      wells = integer(0), called = integer(0)
    )
  }

  # concordance only over called rows that have a truth genotype
  if (nrow(calls) && !is.null(truth)) {
    called_rows <- calls[calls$call != "UNCALLED", , drop = FALSE]
    joined <- merge(called_rows, truth, by = c("sample", "marker"), all.x = TRUE)
    joined$comparable <- !is.na(joined$genotype)
    joined$concordant <- joined$comparable & joined$call == joined$genotype
    conc <- joined |>
      dplyr::group_by(.data$marker, .data$plate) |>
      dplyr::summarise(
        concordant = sum(.data$concordant),
        comparable = sum(.data$comparable),
        .groups = "drop"
      )
  } else {
    conc <- tibble::tibble(
      marker = character(0), plate = character(0),
      concordant = integer(0), comparable = integer(0)
    )
  }

  # one row per designed marker and plate; a marker with no call gets plate NA
  plate_of <- split(calls$plate, calls$marker)
  markers <- unique(c(ids, calls$marker))
  grid <- lapply(markers, function(m) {
    p <- plate_of[[m]]
    if (is.null(p)) NA_character_ else unique(p)
  })
  grid <- tibble::tibble(
    marker = rep(markers, lengths(grid)),
    plate = unlist(grid, use.names = FALSE)
  )
  key <- function(m, p) paste(m, p, sep = "\r")
  i_rate <- match(key(grid$marker, grid$plate), key(rate$marker, rate$plate))
  i_conc <- match(key(grid$marker, grid$plate), key(conc$marker, conc$plate))

  out <- tibble::tibble(
    marker = grid$marker,
    plate = grid$plate,
    designed = grid$marker %in% ids,
    wells = ifelse(is.na(i_rate), 0L, rate$wells[i_rate]),
    called = ifelse(is.na(i_rate), 0L, rate$called[i_rate]),
    call_rate = ifelse(is.na(i_rate), NA_real_, rate$called[i_rate] / rate$wells[i_rate]),
    concordant = ifelse(is.na(i_conc), 0L, conc$concordant[i_conc]),
    comparable = ifelse(is.na(i_conc), 0L, conc$comparable[i_conc]),
    concordance = ifelse(
      is.na(i_conc) | conc$comparable[i_conc] == 0L,
      NA_real_,
      conc$concordant[i_conc] / conc$comparable[i_conc]
    )
  )
  out$validation <- ifelse(
    out$wells == 0L,
    "no_call_rate",
    ifelse(
      out$called == 0L,
      "no_calls",
      ifelse(
        out$comparable == 0L,
        "no_truth",
        ifelse(out$concordant < out$comparable, "discordant", "validated")
      )
    )
  )
  out$validated <- out$validation == "validated"
  out$missing_input <- ifelse(
    out$validation == "no_call_rate",
    "calls: plate, sample, marker, call",
    ifelse(
      out$validation == "no_calls",
      "genotype calls: plate, sample, marker, call (this marker produced only UNCALLED)",
      ifelse(
        out$validation == "no_truth",
        "truth genotypes: sample, marker, genotype for the called samples",
        NA_character_
      )
    )
  )
  out <- out[order(!out$designed, out$marker, out$plate), , drop = FALSE]
  rownames(out) <- NULL
  out
}
