#!/usr/bin/env Rscript
# Re-run the designer on the panel sets that fail their own primer screen.
#
#   Rscript dev/panel-redesign.R [loci.csv] [redesign.csv] [out.csv] [cache-dir]
#
# For every locus already listed in `redesign.csv` (the R2-T.2 wave), this
# re-designs it at the current HEAD on the same cached 4 kb window.  Profiles are
# tried in order (`default`, `plant_m`, then the wider `wide` grid) until one
# yields a set that passes the panel's own `primer_set_compatibility()` screen;
# the first clean set that differs from the panel's is adopted.  Output keeps the
# wave's columns and is consumed by
# dev/bench-panel-multiplex.R.  No network: the window cache must already exist
# (dev/validation-panel-2026-12-01.R fills it).
#
# The cache lives outside the repo (/root/development/.tmp-epic/...); pass a
# different directory as the fourth argument on another machine.

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
panel_path <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "docs/metrics/validation-panel-2026-12-01/loci.csv"
}
redesign_path <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "docs/metrics/panel-redesign-2026-12-05/redesign.csv"
}
out_path <- if (length(args) >= 3L) {
  args[[3L]]
} else {
  "docs/metrics/panel-redesign-2026-12-05/redesign.csv"
}
cache_dir <- if (length(args) >= 4L) {
  args[[4L]]
} else {
  "/root/development/.tmp-epic/validation-panel-windows"
}

panel <- utils::read.csv(panel_path, stringsAsFactors = FALSE)
wave <- utils::read.csv(redesign_path, stringsAsFactors = FALSE)
flank <- 2000L

plant_m <- list(
  flank = 800L, min_gc = 0.30, max_gc = 0.70, tm_range = c(52, 64),
  as_tm_target = 58, as_lengths = 18:30L, com_gaps = 10:150,
  com_tm_range = c(55, 66),
  limits = utils::modifyList(KASP_LIMITS, list(
    gc = c(0.30, 0.70), as_tm = c(52, 64), com_tm = c(55, 66),
    amplicon = c(50, 150), max_run = 5L
  ))
)
profiles <- list(
  default = list(as_beam = 32L),
  plant_m = plant_m,
  # R2-T.8: the same gates, a wider candidate grid.  Two of the 14 sets the
  # default/plant_m grids left dirty (a COM self-run and an AS-COM cross-run)
  # clear here; the 11 allele-specific palindromes do not - no AS primer length
  # in 16:36 removes the repeat.
  wide = list(
    as_beam = 64L, as_lengths = 16:36L, com_lengths = 16:36L, com_gaps = 8:250L
  )
)

parse_snp <- function(index_snp) {
  parts <- strsplit(index_snp, "_", fixed = TRUE)[[1L]]
  n <- length(parts)
  if (n < 4L) stop("bad index_snp: ", index_snp)
  list(
    accession = paste(parts[seq_len(n - 3L)], collapse = "_"),
    bp = as.integer(parts[[n - 2L]]),
    ref = toupper(parts[[n - 1L]]),
    alt = toupper(parts[[n]])
  )
}

read_window <- function(s) {
  path <- file.path(cache_dir, sprintf("%s_%d_%d.fa", s$accession, s$bp, flank))
  if (!file.exists(path)) {
    stop("missing cached window: ", path, call. = FALSE)
  }
  paste(readLines(path, warn = FALSE), collapse = "")
}

design_one <- function(i, profile) {
  s <- parse_snp(panel$index_snp[[i]])
  win <- read_window(s)
  start <- max(1L, s$bp - flank)
  m <- tryCatch(
    suppressWarnings(do.call(assemble_kasp_assay, c(
      list(
        genome = Biostrings::DNAStringSet(stats::setNames(win, panel$locus[[i]])),
        snp = data.frame(
          chrom = panel$locus[[i]], pos = s$bp - start + 1L,
          ref = s$ref, alt = s$alt
        )
      ),
      profiles[[profile]]
    ))),
    error = function(e) e
  )
  if (!inherits(m, "marker_assay")) {
    return(NULL)
  }
  p <- marker_primers(m)
  amp <- m$amplicons
  list(
    locus = panel$locus[[i]], profile = profile, designed = TRUE,
    AS_ref = unname(p[["AS_ref"]]), AS_alt = unname(p[["AS_alt"]]),
    COM = unname(p[["COM"]]),
    com_tm = suppressWarnings(as.numeric(m$assay$com_tm[[1L]])),
    amplicon_ref_bp = if (nrow(amp)) {
      as.integer(amp$width[amp$primer == "AS_ref"][1L])
    } else {
      NA_integer_
    }
  )
}

screen <- function(x) {
  all(primer_set_compatibility(c(
    AS_ref = x$AS_ref, AS_alt = x$AS_alt, COM = x$COM
  ))$pass)
}

rows <- lapply(unique(wave$locus), function(id) {
  i <- match(id, panel$locus)
  if (is.na(i)) stop("wave locus not in panel: ", id, call. = FALSE)
  old <- c(
    AS_ref = panel$AS_ref[[i]], AS_alt = panel$AS_alt[[i]],
    COM = panel$COM[[i]]
  )
  base <- data.frame(
    locus = id, profile = NA_character_, designed = FALSE,
    AS_ref = NA_character_, AS_alt = NA_character_, COM = NA_character_,
    com_tm = NA_real_, amplicon_ref_bp = NA_integer_, self_pass = NA,
    changed = NA, old_AS_ref = old[["AS_ref"]],
    old_AS_alt = old[["AS_alt"]], old_COM = old[["COM"]],
    adopt = FALSE, stringsAsFactors = FALSE
  )
  changed_from_old <- function(x) {
    !identical(
      c(x$AS_ref, x$AS_alt, x$COM),
      unname(old[c("AS_ref", "AS_alt", "COM")])
    )
  }
  shown <- NULL
  picked <- NULL
  for (profile in names(profiles)) {
    new <- design_one(i, profile)
    if (is.null(new)) next
    if (is.null(shown)) shown <- new
    if (screen(new) && changed_from_old(new)) {
      picked <- new
      break
    }
  }
  new <- if (is.null(picked)) shown else picked
  if (is.null(new)) {
    return(base)
  }
  out <- base
  out$profile <- new$profile
  out$designed <- TRUE
  out$AS_ref <- new$AS_ref
  out$AS_alt <- new$AS_alt
  out$COM <- new$COM
  out$com_tm <- new$com_tm
  out$amplicon_ref_bp <- new$amplicon_ref_bp
  out$self_pass <- screen(new)
  out$changed <- changed_from_old(new)
  out$adopt <- !is.null(picked)
  out
})

out <- do.call(rbind, rows)
utils::write.csv(out, out_path, row.names = FALSE)
message(
  "re-designed ", nrow(out), " loci; adopted ", sum(out$adopt, na.rm = TRUE),
  "; now screen-clean ", sum(out$self_pass %in% TRUE), " -> ", out_path
)
