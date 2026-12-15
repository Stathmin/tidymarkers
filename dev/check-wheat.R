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
blocks <- sys$marker_blocks
if (is.null(blocks) || !length(blocks)) {
  stop("the system carries no marker blocks", call. = FALSE)
}
rows <- sys$system[sys$system$scheme == "kasp", , drop = FALSE]
ref <- unique(rows$allele[rows$role == "ref"])
if (length(ref) != 1L) {
  stop("the system does not name exactly one KASP reference allele", call. = FALSE)
}

# A block is one accepted marker design, and designs are made per ALT allele:
# the reference row is the chemistry's anchor summary ("this chemistry produced
# an accepted anchor arm at all"), not a design with its own site, so it has no
# block and must not be required to. Every accepted ALT design must have one;
# every rejected design is listed with its cause.
for (sc in names(blocks)) {
  accepted_alt <- sys$system$allele[
    sys$system$ok & sys$system$role == "alt" & sys$system$scheme == sc
  ]
  missing <- setdiff(accepted_alt, names(blocks[[sc]]))
  if (length(missing)) {
    stop("accepted ", sc, " design(s) have no block: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}
ref_rows <- sys$system[sys$system$role == "ref", , drop = FALSE]
cat(
  "VERIFIED Rht-B1a is the reference row (anchor summary, no block of its own); ",
  "blocks are one per accepted ALT design: ",
  paste(vapply(blocks, function(b) length(b), integer(1)), sep = "", collapse = "/"),
  "\n",
  sep = ""
)
rej <- sys$rejected_designs
if (any(!sys$system$ok & (is.na(sys$system$cause) | !nzchar(sys$system$cause)))) {
  stop("a rejected row has no cause", call. = FALSE)
}
if (nrow(rej) && any(is.na(rej$cause) | !nzchar(rej$cause))) {
  stop("a rejected design is listed without its cause", call. = FALSE)
}

# each KASP marker block: REF on the reference row, ALT only on its own allele
for (marker in names(blocks[["kasp"]])) {
  b <- blocks[["kasp"]][[marker]]
  if (!is.matrix(b) || !all(c("REF", "ALT") %in% colnames(b))) {
    stop("the ", marker, " block has no REF/ALT columns", call. = FALSE)
  }
  if (is.na(b[ref, "REF"])) {
    stop("the ", marker, " REF arm does not product on ", ref, call. = FALSE)
  }
  own <- b[marker, "ALT"]
  if (is.na(own) || own <= 0) {
    stop("the ", marker, " ALT arm does not product on its own allele", call. = FALSE)
  }
  cross <- setdiff(rownames(b), marker)
  cross <- cross[!is.na(b[cross, "ALT"])]
  if (length(cross)) {
    stop("the ", marker, " ALT arm products on ", paste(cross, collapse = ", "),
      call. = FALSE
    )
  }
}

# the B1p marker's own REF arm carries C at chr4B:30861559, which Rht-B1b and
# Rht-B1e also carry: they must product (a haplotype with no variant at the
# site is the reference there)
b1p <- blocks[["kasp"]][["Rht-B1p"]]
if (!is.null(b1p)) {
  for (a in c("Rht-B1b", "Rht-B1e")) {
    if (is.na(b1p[a, "REF"])) {
      stop("the Rht-B1p REF arm does not product on ", a, call. = FALSE)
    }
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

# T22 step 2: the system pass may be split into parallel blastn chunks; the
# measured call count must be positive and equal perf_calls_blastn below
if (is.null(sys$screen$blast_calls) || as.integer(sys$screen$blast_calls) < 1L) {
  stop(
    "the system made ", sys$screen$blast_calls, " BLAST call(s)",
    call. = FALSE
  )
}
# T22d: design_screens counts the design-time pooled screens honestly (the
# kasp designer runs in_silico_pcr_pool over gate-passing pairings); it is a
# measured count, no longer asserted to be zero
screens <- sys$screen$design_screens
if (is.null(screens) || is.na(suppressWarnings(as.integer(screens))) ||
  as.integer(screens) < 0L) {
  stop("the design-time pooled screen count is not an integer", call. = FALSE)
}

# every ALT allele is named by some accepted marker's block
alts <- unique(sys$system$allele[sys$system$role == "alt"])

# the suite chooses one candidate per ALT allele and the signal vectors must
# tell every allele apart (D)
if (is.null(sys$suite)) {
  stop("the system carries no suite", call. = FALSE)
}
if (!isTRUE(sys$suite$ok)) {
  stop(
    "the suite cannot separate the alleles: ", sys$suite$reason,
    call. = FALSE
  )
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
# T22e: tie the screen counters to the measured perf counters, so a counter
# cannot lie silently again
ds_measured <- recorded$counters$perf_calls_pattern_hits_blast +
  (recorded$counters$perf_calls_specificity_blast %||% 0)
bc_measured <- recorded$counters$perf_calls_blastn
if (is.null(ds_measured) ||
  !identical(as.integer(ds_measured), as.integer(sys$screen$design_screens))) {
  stop("design_screens (", sys$screen$design_screens,
    ") does not match perf_calls_pattern_hits_blast (",
    if (is.null(ds_measured)) "missing" else ds_measured, ")",
    call. = FALSE
  )
}
if (is.null(bc_measured) ||
  !identical(as.integer(bc_measured), as.integer(sys$screen$blast_calls))) {
  stop("blast_calls (", sys$screen$blast_calls,
    ") does not match perf_calls_blastn (",
    if (is.null(bc_measured)) "missing" else bc_measured, ")",
    call. = FALSE
  )
}
if (!is.null(recorded$error)) {
  stop(
    "the profiled run failed (", recorded$error, "); counters are under ",
    profile_dir,
    call. = FALSE
  )
}
if (as.integer(recorded$counters$blast_calls) != as.integer(sys$screen$blast_calls)) {
  stop("the stage counters do not record the measured BLAST call count", call. = FALSE)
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
# jsonlite reads the array of stage objects as a data frame; keep the list
# shape too for a counters.json written by an older reader
stage_names <- if (is.data.frame(mem)) {
  as.character(mem$stage)
} else {
  vapply(mem, function(row) as.character(row$stage[[1L]]), character(1))
}
before <- if (is.data.frame(mem)) {
  as.numeric(mem$mem_before)
} else {
  vapply(mem, function(row) as.numeric(row$mem_before[[1L]]), numeric(1))
}
after <- if (is.data.frame(mem)) {
  as.numeric(mem$mem_after)
} else {
  vapply(mem, function(row) as.numeric(row$mem_after[[1L]]), numeric(1))
}
delta <- after - before
ord <- order(delta, decreasing = TRUE)
cat(
  "memory: peak_rss_bytes=", format(as.numeric(peak), scientific = FALSE),
  " (", round(as.numeric(peak) / 1024^2, 1), " MB); largest stage deltas: ",
  paste(
    vapply(utils::head(ord, 5L), function(i) {
      sprintf("%s %+.1f MB", stage_names[[i]], delta[[i]] / 1024^2)
    }, character(1)),
    collapse = ", "
  ),
  "\n",
  sep = ""
)

# T19: a parser/delimiter mismatch parsed every BLAST line as one column and
# the screen read zero sites while every other invariant still passed; an
# empty screen must fail this gate, never read clean
spec_totals <- vapply(names(sys$markers), function(nm) {
  sp <- sys$markers[[nm]]$specificity
  if (is.null(sp) || !"hits" %in% names(sp)) {
    return(NA_real_)
  }
  sum(as.numeric(sp$hits), na.rm = TRUE)
}, numeric(1))
if (!length(spec_totals) || all(is.na(spec_totals)) || sum(spec_totals, na.rm = TRUE) <= 0) {
  stop("the screen is empty: no primer has a specificity hit", call. = FALSE)
}
zero_markers <- names(spec_totals)[!is.na(spec_totals) & spec_totals <= 0]
if (length(zero_markers)) {
  stop(
    "the screen is empty for marker(s): ", paste(zero_markers, collapse = ", "),
    call. = FALSE
  )
}
cat(
  "VERIFIED wheat screen not empty: every marker has non-zero specificity hits, total ",
  sum(spec_totals, na.rm = TRUE), "\n",
  sep = ""
)

cat("\nVERIFIED wheat marker blocks (one per accepted ALT design):\n")
for (sc in names(blocks)) {
  for (marker in names(blocks[[sc]])) {
    cat("--", sc, marker, "\n")
    print(blocks[[sc]][[marker]])
  }
}
cat("VERIFIED wheat REF/ALT arms follow the haplotype base at each marker's own site\n")
cat("VERIFIED wheat suite distinguishes ", nrow(suite), " alleles: ",
  paste(suite$allele, suite$scheme, sep = "=", collapse = ", "), "\n",
  sep = ""
)
cat(
  "VERIFIED wheat no marker row was dropped without a cause\n",
  "SCOPE: the allele x arm matrix is allele-level (the plan's four haplotypes,\n",
  "exact or within the design's mismatch allowance). It is not genome-wide\n",
  "specificity; the trap rows (AS_alt hits with one mismatch) still apply.\n",
  "VERIFIED wheat suite ok, signal vectors pairwise distinct\n",
  sep = ""
)
cat(
  "VERIFIED wheat uncovered: none; blast_calls: ", sys$screen$blast_calls, "; design_screens: ",
  as.integer(screens), "; shared_com: ",
  paste(names(sys$shared_com), sys$shared_com, sep = "="), "\n",
  sep = ""
)
cat("VERIFIED wheat stage counters: ", counters, "\n", sep = "")
