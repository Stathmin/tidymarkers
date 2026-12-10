#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-panel-yield.R  --  a panel-level yield is 53 loci, or it is a pilot
# =============================================================================
#  `PANEL-53-YIELD-UNMEASURED` is the number every panel claim depends on, and
#  its acceptance ("a measured artefact, or a named blocker") let a 3-locus
#  pilot (2 designed / 1 failed / 0 no_sequence) stand while the published
#  report carried a 53-locus 22/31/0 table.  This gate makes the scope explicit:
#
#    - every `locus | status | seconds` row (and every probe line
#      `locus i/n <locus> status=<...> reason=<...> s=<...>`) must carry one of
#      `designed`, `failed`, `no_sequence`, and a numeric number of seconds;
#    - with 53 rows the split must sum to 53, and the loci must be exactly the
#      fixture's 53 (a deleted row is reported as `missing locus <id>`);
#    - with fewer rows the document is a pilot: it must state `n = <rows>` and
#      name the command that would produce the rest, and it may not claim a
#      panel-level yield (`53 loci`, `full panel`, `n = 53`) while a fixture
#      locus is missing;
#    - with 53 rows the published panel report must carry the measured designed
#      and failed counts, so a stale panel-level number cannot sit alone.
#
#  Run:  Rscript dev/check-panel-yield.R [artifact] [panel-report]
#  Exit 1 on any failure.
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})

status_levels <- c("designed", "failed", "no_sequence")
locus_pattern <- "^((shared|all):[a-z_]+:L[0-9]+|L[0-9]+)$"
target_loci <- 53L

read_text <- function(path) {
  if (!file.exists(path)) stop("cannot read ", path)
  paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

split_cells <- function(line) {
  cells <- strsplit(line, "|", fixed = TRUE)[[1L]]
  # a pipe table starts and ends with `|`; drop the empty edges
  if (length(cells) && !nzchar(trimws(cells[[1L]]))) cells <- cells[-1L]
  if (length(cells) && !nzchar(trimws(cells[[length(cells)]]))) cells <- cells[-length(cells)]
  trimws(gsub("`", "", cells, fixed = TRUE))
}

empty_rows <- function() {
  data.frame(
    locus = character(), status = character(), seconds = numeric(),
    screens = numeric(), stringsAsFactors = FALSE
  )
}

parse_md_rows <- function(text) {
  lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
  pipe <- grepl("^\\s*\\|", lines)
  out <- list()
  i <- 1L
  while (i <= length(lines)) {
    if (!pipe[[i]]) {
      i <- i + 1L
      next
    }
    j <- i
    while (j <= length(lines) && pipe[[j]]) j <- j + 1L
    block <- lines[i:(j - 1L)]
    i <- j
    if (length(block) < 3L) next
    sep <- split_cells(block[[2L]])
    if (!length(sep) || !all(grepl("^:?-{3,}:?$", sep))) next
    header <- split_cells(block[[1L]])
    body <- lapply(block[-(1:2)], split_cells)
    body <- body[lengths(body) == length(header)]
    if (!length(body)) next
    cells <- do.call(rbind, body)
    locus_col <- which(tolower(header) %in% c("locus", "локус"))
    if (!length(locus_col)) {
      looks_like_locus <- vapply(
        seq_along(header),
        function(k) mean(grepl(locus_pattern, cells[, k])) > 0.8,
        logical(1)
      )
      locus_col <- which(looks_like_locus)
    }
    status_col <- which(tolower(header) %in% c("status", "статус"))
    seconds_col <- which(grepl("second|время", tolower(header)))
    screens_col <- which(grepl("screen|скрин", tolower(header)))
    if (length(locus_col) != 1L || length(status_col) != 1L || length(seconds_col) != 1L) next
    out[[length(out) + 1L]] <- data.frame(
      locus = cells[, locus_col],
      status = cells[, status_col],
      seconds = cells[, seconds_col],
      screens = if (length(screens_col) == 1L) cells[, screens_col] else NA_character_,
      stringsAsFactors = FALSE
    )
  }
  if (!length(out)) {
    return(empty_rows())
  }
  do.call(rbind, out)
}

parse_probe_rows <- function(text) {
  lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
  hits <- regmatches(
    lines,
    regexec("^locus [0-9]+/[0-9]+ (\\S+) status=(\\S+) reason=.* s=([0-9.]+)$", lines)
  )
  hits <- hits[lengths(hits) > 0L]
  if (!length(hits)) {
    return(empty_rows())
  }
  data.frame(
    locus = vapply(hits, `[[`, character(1), 2L),
    status = vapply(hits, `[[`, character(1), 3L),
    seconds = as.numeric(vapply(hits, `[[`, character(1), 4L)),
    screens = NA_real_,
    stringsAsFactors = FALSE
  )
}

collect_rows <- function(text) {
  rows <- rbind(parse_md_rows(text), parse_probe_rows(text))
  rows <- rows[!duplicated(rows$locus), , drop = FALSE]
  rows$seconds <- suppressWarnings(as.numeric(rows$seconds))
  rows$screens <- suppressWarnings(as.numeric(rows$screens))
  rows
}

fixture_loci <- function(root) {
  path <- file.path(root, "tests", "testthat", "fixtures", "gwas", "g-kasp-export.tsv")
  if (!file.exists(path)) {
    return(character())
  }
  unique(utils::read.delim(path, check.names = FALSE)$locus)
}

missing_message <- function(missing) {
  shown <- paste(utils::head(missing, 3L), collapse = ", ")
  if (length(missing) > 3L) {
    shown <- paste0(shown, " (+", length(missing) - 3L, " more)")
  }
  paste0("missing locus ", shown)
}

ledger_paths <- function(root) {
  list(
    csv = file.path(root, "docs", "metrics", "panel-yield-ledger-2026-12-10.csv"),
    script = file.path(root, "dev", "panel-yield-ledger.R"),
    fixture = file.path(root, "tests", "testthat", "fixtures", "gwas", "g-kasp-export.tsv")
  )
}

recorded_sha <- function(text, label) {
  pattern <- paste0(label, "[^0-9a-f]*([0-9a-f]{64})")
  hit <- regmatches(text, regexpr(pattern, text))
  if (!length(hit)) NA_character_ else sub(pattern, "\\1", hit)
}

# The table region is a pure function of the committed CSV: this is the check
# that a hand-edited number cannot pass, and that a stale publisher is refused.
check_ledger_region <- function(root, text) {
  paths <- ledger_paths(root)
  problems <- character()
  recorded <- c(
    fixture = recorded_sha(text, "fixture sha256"),
    csv = recorded_sha(text, "ledger csv sha256")
  )
  for (kind in names(recorded)) {
    path <- paths[[kind]]
    if (!file.exists(path)) {
      problems <- c(problems, paste0("cannot read ", path))
      next
    }
    actual <- digest::digest(file = path, algo = "sha256")
    if (is.na(recorded[[kind]])) {
      problems <- c(problems, paste0("the artifact does not record the ", kind, " sha256"))
    } else if (!identical(actual, recorded[[kind]])) {
      problems <- c(problems, paste0(
        "the recorded ", kind, " sha256 does not match the shipped file (", actual, ")"
      ))
    }
  }

  lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
  start <- which(lines == "<!-- ledger:start -->")
  end <- which(lines == "<!-- ledger:end -->")
  if (length(start) != 1L || length(end) != 1L || end <= start + 1L) {
    return(c(problems, "the 53-row artifact has no `ledger:start` / `ledger:end` region"))
  }
  actual <- lines[(start + 1L):(end - 1L)]
  expected <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"), c("--vanilla", paths$script, "--table"),
    stdout = TRUE, stderr = FALSE
  ))
  status <- attr(expected, "status")
  if (!is.null(status) && status != 0L) {
    return(c(problems, "`dev/panel-yield-ledger.R --table` failed; the table cannot be regenerated"))
  }
  if (!identical(actual, expected)) {
    first <- which(actual != expected)[1L]
    if (is.na(first)) first <- min(length(actual), length(expected)) + 1L
    return(c(problems, paste0("the ledger table is not the committed measurement (line ", first, ")")))
  }
  problems
}

check_panel_yield <- function(artifact, panel, expected = character()) {
  art_text <- read_text(artifact)
  panel_text <- read_text(panel)
  rows <- collect_rows(art_text)
  panel_rows <- collect_rows(panel_text)
  problems <- character()

  if (!nrow(rows)) {
    return(list(problems = "no `locus | status | seconds` row found", rows = rows, counts = NULL))
  }

  bad <- setdiff(unique(c(rows$status, panel_rows$status)), status_levels)
  if (length(bad)) {
    problems <- c(problems, paste0(
      "status outside designed/failed/no_sequence: ", paste(unique(bad), collapse = ", ")
    ))
  }
  no_seconds <- rows$locus[is.na(rows$seconds)]
  if (length(no_seconds)) {
    problems <- c(problems, paste0("no numeric seconds for: ", paste(no_seconds, collapse = ", ")))
  }

  n <- nrow(rows)
  counts <- table(factor(rows$status, levels = status_levels))
  if (sum(counts) != n) {
    problems <- c(problems, paste0("counts sum to ", sum(counts), ", not the ", n, " row(s)"))
  }

  full_claim <- grepl(
    paste0("\\b", target_loci, " loci\\b|\\bfull panel\\b|n\\s*=\\s*", target_loci),
    art_text,
    ignore.case = TRUE
  )
  if (n < target_loci && full_claim && length(expected)) {
    missing <- setdiff(expected, rows$locus)
    if (length(missing)) {
      problems <- c(problems, missing_message(missing))
    }
  }

  if (n == target_loci) {
    if (length(expected)) {
      missing <- setdiff(expected, rows$locus)
      extra <- setdiff(rows$locus, expected)
      if (length(missing)) problems <- c(problems, missing_message(missing))
      if (length(extra)) {
        problems <- c(problems, paste0("locus outside the fixture panel: ", paste(extra, collapse = ", ")))
      }
    }
    if (any(is.na(rows$screens))) {
      problems <- c(problems, "53 locus rows need a numeric `screens` column")
    } else if (any(rows$screens < 0 | rows$screens != floor(rows$screens))) {
      problems <- c(problems, "`screens` must be a non-negative integer")
    } else if (any(rows$screens > 8)) {
      problems <- c(problems, "a locus exceeds the 8-screen budget")
    }
    if (any(rows$seconds > 600)) {
      problems <- c(problems, "a locus exceeds the 600 s per-locus budget")
    }
    problems <- c(problems, check_ledger_region(root, art_text))
    measured <- paste0(counts[["designed"]], " designed")
    if (!grepl(measured, panel_text, fixed = TRUE)) {
      problems <- c(problems, paste0("the panel report does not carry the measured `", measured, "`"))
    }
    measured_failed <- paste0(counts[["failed"]], " failed")
    if (!grepl(measured_failed, panel_text, fixed = TRUE)) {
      problems <- c(problems, paste0("the panel report does not carry the measured `", measured_failed, "`"))
    }
  } else {
    if (!grepl(paste0("n\\s*=\\s*", n, "\\b"), art_text)) {
      problems <- c(problems, paste0("pilot artifact must state `n = ", n, "`"))
    }
    if (!grepl("panel-primers-(shard|run)\\.R", art_text)) {
      problems <- c(problems, "pilot artifact must name the command that produces the remaining loci")
    }
    if (!grepl("pilot|Пилот", panel_text, ignore.case = TRUE)) {
      problems <- c(problems, "the panel report must say `pilot` when the table is not 53 loci")
    }
    if (!grepl("panel-primers-(shard|run)\\.R", panel_text)) {
      problems <- c(problems, "the panel report must name the command for the remaining loci")
    }
  }

  list(problems = problems, rows = rows, counts = counts)
}

main <- function(args) {
  artifact <- if (length(args) >= 1L) {
    args[[1L]]
  } else {
    file.path(root, "docs", "metrics", "panel-yield-ledger-2026-12-10.md")
  }
  panel <- if (length(args) >= 2L) {
    args[[2L]]
  } else {
    file.path(root, "docs", "metrics", "t-panel-primers-2026-12-09.md")
  }
  result <- check_panel_yield(artifact, panel, fixture_loci(root))
  if (length(result$problems)) {
    for (problem in result$problems) message("  fail ", problem)
    message("fail: panel yield contract (", nrow(result$rows), " locus row(s))")
    return(1L)
  }
  counts <- result$counts
  if (nrow(result$rows) == target_loci) {
    message(
      "  ok   ", target_loci, " loci: designed=", counts[["designed"]],
      " failed=", counts[["failed"]], " no_sequence=", counts[["no_sequence"]]
    )
  } else {
    message(
      "  ok   pilot n=", nrow(result$rows), ": designed=", counts[["designed"]],
      " failed=", counts[["failed"]], " no_sequence=", counts[["no_sequence"]]
    )
  }
  0L
}

if (sys.nframe() == 0L) {
  quit(status = main(commandArgs(trailingOnly = TRUE)))
}
