# =============================================================================
#  dev/check-wheat.R  --  the Rht-B1 system's matrix invariants, not a picture
# =============================================================================
#  The KASP allele x arm matrix says which primer pair products on which
#  allele.  Its contract is five statements:
#
#    * the REF arm products on the reference allele (Rht-B1a);
#    * each ALT arm products on its own allele and on no other (no
#      cross-products in the matrix);
#    * no allele is uncovered;
#    * every allele reports the COM its pair ships (a single shared COM is a
#      suite outcome, not a design guarantee; `shared_com` reports it);
#    * the whole system uses one BLAST call.
#
#  A picture cannot fail.  This gate re-runs dev/rht-system.R on the real
#  wheat genome and asserts those five statements, so a matrix that silently
#  lost its REF column turns the design-path gate red.
#
#  The genome is an input, not an assumption: without
#  TIDYMARKERS_WHEAT_GENOME the gate prints a named SKIP and checks nothing.
#  It never reads green in silence.
#
#  Run:  TIDYMARKERS_WHEAT_GENOME=/root/genomes/iwgsc_v1.0.fna \
#          Rscript dev/check-wheat.R
#  Exit 1 on any violated invariant.
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) {
  dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]]))))
} else {
  getwd()
}
setwd(root)

env <- "TIDYMARKERS_WHEAT_GENOME"
genome <- Sys.getenv(env, "")
if (!nzchar(genome) || !file.exists(genome)) {
  cat(
    "SKIP wheat system: ", env, " is not set to an existing FASTA; ",
    "the matrix invariants were not checked.\n",
    sep = ""
  )
  quit(save = "no", status = 78L)
}

status <- system2(
  file.path(R.home("bin"), "Rscript"),
  args = c("dev/rht-system.R", "kasp,caps"),
  env = paste0(env, "=", genome)
)
if (!identical(as.integer(status), 0L)) {
  stop("dev/rht-system.R failed (status ", status, ")", call. = FALSE)
}

sys <- readRDS(file.path("dev", "out", "rht-system.rds"))
m <- sys$allele_matrix[["kasp"]]
if (!is.matrix(m) || !nrow(m) || !"REF" %in% colnames(m)) {
  stop("the KASP allele x arm matrix has no REF column", call. = FALSE)
}

rows <- sys$system[sys$system$scheme == "kasp", , drop = FALSE]
ref <- unique(rows$allele[rows$role == "ref"])
if (length(ref) != 1L) {
  stop("the system does not name exactly one KASP reference allele", call. = FALSE)
}
if (!ref %in% rownames(m)) {
  stop("the KASP reference allele ", ref, " has no matrix row", call. = FALSE)
}
ref_width <- m[ref, "REF"]
if (is.na(ref_width) || ref_width <= 0) {
  stop(
    "the REF arm does not product on the reference allele ", ref,
    " (matrix cell is ", ref_width, ")",
    call. = FALSE
  )
}

alt_cols <- grep("^ALT_", colnames(m), value = TRUE)
if (!length(alt_cols)) {
  stop("the KASP matrix has no ALT arm column", call. = FALSE)
}
for (col in alt_cols) {
  allele <- sub("^ALT_", "", col)
  if (!allele %in% rownames(m)) {
    stop("ALT arm ", col, " names no allele row", call. = FALSE)
  }
  own <- m[allele, col]
  if (is.na(own) || own <= 0) {
    stop("ALT arm ", col, " does not product on its own allele", call. = FALSE)
  }
  others <- setdiff(rownames(m), allele)
  cross <- others[!is.na(m[others, col])]
  if (length(cross)) {
    stop(
      "ALT arm ", col, " products on another allele: ",
      paste(cross, collapse = ", "),
      call. = FALSE
    )
  }
}

if (length(sys$uncovered)) {
  stop(
    "the system leaves alleles uncovered: ",
    paste(sys$uncovered, collapse = ", "),
    call. = FALSE
  )
}
coms <- sys$com[["kasp"]]
if (!length(coms) || !all(nzchar(coms))) {
  stop("the KASP chemistry reports no COM per allele", call. = FALSE)
}

if (!identical(as.integer(sys$screen$blast_calls), 1L)) {
  stop(
    "the system made ", sys$screen$blast_calls, " BLAST call(s), not 1",
    call. = FALSE
  )
}
# the design pays no genome screen of its own: the one screen is the system's
screens <- sys$screen$design_screens
if (is.null(screens) || !identical(as.integer(screens), 0L)) {
  stop(
    "a design scanned the genome ", if (is.null(screens)) "?" else screens,
    " time(s) inside the system; the one screen owns every pass",
    call. = FALSE
  )
}

# the REF arm is one oligo: it may product on the reference haplotype only
others <- setdiff(rownames(m), ref)
cross_ref <- others[!is.na(m[others, "REF"])]
if (length(cross_ref)) {
  stop(
    "the REF arm products on non-reference alleles: ",
    paste(cross_ref, collapse = ", "),
    call. = FALSE
  )
}

# every designed allele keeps its column, in every chemistry, and a column with
# no product must be explained by that allele's row cause
alts <- unique(sys$system$allele[sys$system$role == "alt"])
for (sc in names(sys$allele_matrix)) {
  mm <- sys$allele_matrix[[sc]]
  missing_cols <- setdiff(paste0("ALT_", alts), colnames(mm))
  if (length(missing_cols)) {
    stop(
      "the ", sc, " matrix dropped designed allele columns: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  rows_sc <- sys$system[sys$system$scheme == sc, , drop = FALSE]
  for (a in alts) {
    own <- mm[a, paste0("ALT_", a)]
    if (!is.na(own) && own > 0) next
    cause <- rows_sc$cause[rows_sc$allele == a]
    if (!length(cause) || all(is.na(cause) | !nzchar(cause))) {
      stop(
        "the ", sc, " matrix has no product for ", a,
        " and its system row records no cause",
        call. = FALSE
      )
    }
  }
}

# the suite chooses one candidate per ALT allele and the signal vectors must
# tell every allele apart (D)
if (is.null(sys$suite) || !nrow(sys$suite$table)) {
  stop("the system carries no suite", call. = FALSE)
}
suite <- sys$suite$table
if (!setequal(suite$allele, alts)) {
  stop(
    "the suite does not cover every ALT allele: ",
    paste(setdiff(alts, suite$allele), collapse = ", "),
    call. = FALSE
  )
}
sig <- vapply(suite$signal, function(x) paste(x, collapse = ","), character(1))
if (anyDuplicated(sig)) {
  stop(
    "the suite cannot tell the alleles apart: ",
    paste(sig[duplicated(sig)], collapse = " / "),
    call. = FALSE
  )
}

# no row may be unusable without a recorded cause
if (any(!sys$system$ok & (is.na(sys$system$cause) | !nzchar(sys$system$cause)))) {
  bad <- sys$system$allele[!sys$system$ok &
    (is.na(sys$system$cause) | !nzchar(sys$system$cause))]
  stop(
    "markers were dropped without a cause: ", paste(unique(bad), collapse = ", "),
    call. = FALSE
  )
}

# the run names its own directory: a run that starts before midnight writes
# yesterday's date, so recomputing `Sys.Date()` here would look in the wrong day
latest <- file.path("dev", "out", "profile-latest.txt")
profile_dir <- if (file.exists(latest)) {
  trimws(readLines(latest, warn = FALSE)[[1L]])
} else {
  file.path(
    "docs", "metrics", "profile",
    paste0(format(Sys.Date(), "%Y-%m-%d"), "-rht-kasp-caps-codominant")
  )
}
counters <- file.path(profile_dir, "counters.json")
stages <- file.path(profile_dir, "stages.csv")
if (!file.exists(counters) || !file.exists(stages)) {
  stop("the run wrote no stage counters under ", profile_dir, call. = FALSE)
}
recorded <- jsonlite::read_json(counters, simplifyVector = TRUE)
if (!is.null(recorded$error)) {
  stop(
    "the profiled run failed (", recorded$error, "); counters are under ",
    profile_dir,
    call. = FALSE
  )
}
if (!identical(as.integer(recorded$counters$blast_calls), 1L)) {
  stop("the stage counters do not record one BLAST call", call. = FALSE)
}
# memory travels with time: the peak RSS and the five largest stage deltas
peak <- recorded$peak_rss_bytes
if (is.null(peak) || !is.finite(as.numeric(peak)) || as.numeric(peak) <= 0) {
  stop("counters.json carries no peak_rss_bytes", call. = FALSE)
}
mem <- recorded$mem_by_stage
if (is.null(mem) || !length(mem)) {
  stop("counters.json carries no mem_by_stage", call. = FALSE)
}
delta <- vapply(mem, function(row) {
  as.numeric(row$mem_after[[1L]]) - as.numeric(row$mem_before[[1L]])
}, numeric(1))
ord <- order(delta, decreasing = TRUE)
cat(
  "memory: peak_rss_bytes=", format(as.numeric(peak), scientific = FALSE),
  " (", round(as.numeric(peak) / 1024^2, 1), " MB); largest stage deltas: ",
  paste(
    vapply(utils::head(ord, 5L), function(i) {
      sprintf("%s %+.1f MB", as.character(mem[[i]]$stage[[1L]]), delta[[i]] / 1024^2)
    }, character(1)),
    collapse = ", "
  ),
  "\n",
  sep = ""
)

cat("VERIFIED wheat REF arm products on ", ref, ": ", ref_width, " bp\n", sep = "")
cat("VERIFIED wheat REF arm products on no other allele\n")
cat("VERIFIED wheat ALT arms product only on their own allele: ",
  paste(alt_cols, collapse = ", "), "\n",
  sep = ""
)
cat("VERIFIED wheat suite distinguishes ", nrow(suite), " alleles: ",
  paste(suite$allele, suite$scheme, sep = "=", collapse = ", "), "\n",
  sep = ""
)
cat("VERIFIED wheat every designed allele keeps a matrix column in: ",
  paste(names(sys$allele_matrix), collapse = ", "), "\n",
  sep = ""
)
cat("VERIFIED wheat no marker row was dropped without a cause\n")
cat(
  "VERIFIED wheat uncovered: none; blast_calls: 1; shared_com: ",
  paste(names(sys$shared_com), sys$shared_com, sep = "="), "\n",
  sep = ""
)
cat("VERIFIED wheat stage counters: ", counters, "\n", sep = "")
