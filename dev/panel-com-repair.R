#!/usr/bin/env Rscript
# Repair a failing KASP set with one internal COM substitution (R2-T.12).
#
#   Rscript dev/panel-com-repair.R [loci.csv] [redesign.csv] [out.csv] [cache-dir]
#
# The R2-T.11 wave left five sets failing their own primer screen.  For each
# designed one, this tries every single internal COM substitution and keeps a
# variant only when
#   * the whole trio passes `primer_set_compatibility()`, and
#   * a virtual PCR that tolerates one mismatch on the COM side only still gives
#     exactly one REF product and no ALT product.
# The mismatch is internal (not the 3' base) and its Tm stays in the COM window
# closest to the original.  Rows that cannot be repaired are copied unchanged,
# so the output is the next cumulative wave for dev/bench-panel-multiplex.R.
# The cache lives outside the repo; pass it as the fourth argument elsewhere.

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
  "docs/metrics/panel-redesign-2026-12-06/redesign-r2t11.csv"
}
out_path <- if (length(args) >= 3L) {
  args[[3L]]
} else {
  "docs/metrics/panel-redesign-2026-12-07/redesign-r2t12.csv"
}
cache_dir <- if (length(args) >= 4L) {
  args[[4L]]
} else {
  "/root/development/.tmp-epic/validation-panel-windows"
}
flank <- 2000L
bases <- c("A", "C", "G", "T")

panel <- utils::read.csv(panel_path, stringsAsFactors = FALSE)
wave <- utils::read.csv(redesign_path, stringsAsFactors = FALSE)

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
  if (!file.exists(path)) stop("missing cached window: ", path, call. = FALSE)
  paste(readLines(path, warn = FALSE), collapse = "")
}

pairs_for <- function(x, com, strand) {
  if (identical(strand, "+")) {
    list(ref = c(F = x$AS_ref, R = com), alt = c(F = x$AS_alt, R = com))
  } else {
    list(ref = c(F = com, R = x$AS_ref), alt = c(F = com, R = x$AS_alt))
  }
}

# products whose AS side is exact and whose COM side has at most one mismatch
as_exact <- function(tbl, strand) {
  if (!nrow(tbl)) {
    return(tbl)
  }
  if (identical(strand, "+")) {
    tbl[lengths(tbl$f_mismatch_positions) == 0L &
      lengths(tbl$r_mismatch_positions) <= 1L, ]
  } else {
    tbl[lengths(tbl$r_mismatch_positions) == 0L &
      lengths(tbl$f_mismatch_positions) <= 1L, ]
  }
}

# the strand that amplifies the reference with the original COM at radius 0
strand_of <- function(x, com, genome) {
  ok <- vapply(c("+", "-"), function(st) {
    nrow(in_silico_pcr_pool(pairs_for(x, com, st), genome, max_mismatch = 0L)$ref) >= 1L
  }, logical(1))
  if (!any(ok)) NA_character_ else c("+", "-")[which(ok)[[1L]]]
}

repair_one <- function(x, genome) {
  if (!isTRUE(x$designed)) {
    return(NULL)
  }
  strand <- strand_of(x, x$COM, genome)
  if (is.na(strand)) {
    return(NULL)
  }
  com <- x$COM
  n <- nchar(com)
  cand <- list()
  for (pos in seq.int(2L, n - 1L)) {
    for (b in bases) {
      if (substr(com, pos, pos) == b) next
      v <- com
      substring(v, pos, pos) <- b
      trio <- c(AS_ref = x$AS_ref, AS_alt = x$AS_alt, COM = v)
      if (!all(primer_set_compatibility(trio)$pass)) next
      pr <- in_silico_pcr_pool(pairs_for(x, v, strand), genome, max_mismatch = 1L)
      ref <- as_exact(pr$ref, strand)
      alt <- as_exact(pr$alt, strand)
      if (nrow(ref) != 1L || nrow(alt) != 0L) next
      tm <- primer_tm(v)
      cand[[length(cand) + 1L]] <- list(
        com = v, tm = tm, width = ref$width[[1L]], pos = pos,
        dtm = abs(tm - x$com_tm)
      )
    }
  }
  if (!length(cand)) {
    return(NULL)
  }
  # nearest Tm first, then the mismatch closest to the 5' end
  ord <- order(vapply(cand, `[[`, numeric(1), "dtm"), vapply(cand, `[[`, integer(1), "pos"))
  cand[[ord[[1L]]]]
}

for (i in seq_len(nrow(wave))) {
  if (!isTRUE(wave$designed[[i]]) || isTRUE(wave$self_pass[[i]])) next
  j <- match(wave$locus[[i]], panel$locus)
  if (is.na(j)) stop("wave locus not in panel: ", wave$locus[[i]], call. = FALSE)
  s <- parse_snp(panel$index_snp[[j]])
  genome <- Biostrings::DNAStringSet(stats::setNames(read_window(s), wave$locus[[i]]))
  fix <- repair_one(wave[i, ], genome)
  if (is.null(fix)) {
    message("no COM repair: ", wave$locus[[i]])
    next
  }
  wave$COM[[i]] <- fix$com
  wave$com_tm[[i]] <- fix$tm
  wave$amplicon_ref_bp[[i]] <- as.integer(fix$width)
  wave$self_pass[[i]] <- TRUE
  wave$changed[[i]] <- TRUE
  wave$adopt[[i]] <- TRUE
  wave$profile[[i]] <- paste0(wave$profile[[i]], "+com_repair")
  message("COM repair: ", wave$locus[[i]], " pos ", fix$pos, " Tm ", round(fix$tm, 2))
}

# The COM model is the only repair this wave validates.  Record whether a
# single AS substitution could even clear the screen, so the remainder is not
# re-probed by hand.
for (i in seq_len(nrow(wave))) {
  if (!isTRUE(wave$designed[[i]]) || isTRUE(wave$self_pass[[i]])) next
  clean <- 0L
  for (which in c("AS_ref", "AS_alt")) {
    seq0 <- wave[[which]][[i]]
    n <- nchar(seq0)
    for (pos in seq.int(2L, n - 1L)) {
      for (b in bases) {
        if (substr(seq0, pos, pos) == b) next
        v <- seq0
        substring(v, pos, pos) <- b
        trio <- c(AS_ref = wave$AS_ref[[i]], AS_alt = wave$AS_alt[[i]], COM = wave$COM[[i]])
        trio[[which]] <- v
        if (all(primer_set_compatibility(trio)$pass)) clean <- clean + 1L
      }
    }
  }
  message("single AS substitutions that pass the screen: ", wave$locus[[i]], " = ", clean)
}

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(wave, out_path, row.names = FALSE)
message("wrote ", out_path, "; adopted ", sum(wave$adopt, na.rm = TRUE))
