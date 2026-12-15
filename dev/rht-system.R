#!/usr/bin/env Rscript
# =============================================================================
#  rht-system.R  --  a marker system for the Rht-B1 alleles on wheat
# =============================================================================
#  Same inputs as dev/rht-haplotypes.R (the four Rht-B1 alleles of Porotnikov
#  et al. 2022) and the same plan syntax: the layer stack is written out with
#  `+`, the whole target gene is the search region, and the answer is a system
#  over two chemistries rather than one assay.
#
#    Rht-B1a  A at 30 861 562          (reference)
#    Rht-B1b  C>T at 30 861 571        CAG>UAG
#    Rht-B1e  A>T at 30 861 562        AAG>UAG
#    Rht-B1p  C>T at 30 861 559        CAG>UAG
#  Rht-D1b is another locus (chr4D) and belongs to a second system.
#
#  Run:  Rscript dev/rht-system.R [kasp,caps] [codominant|dominant]
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  pkgload::load_all(".", quiet = TRUE)
  library(ggplot2)
})

GENOME <- Sys.getenv("TIDYMARKERS_WHEAT_GENOME", "/root/genomes/iwgsc_v1.0.fna")
# the gene body plus both flanks: any zone inside it is a valid search zone.
# marker_plan(region=) takes a data frame (or GRanges), not a "chr:start-end"
# string (normalise_region() is the gate that said so)
REGION <- data.frame(chrom = "chr4B", start = 30860000L, end = 30863000L)
OUT_DIR <- file.path("dev", "out")

args <- commandArgs(trailingOnly = TRUE)
CHEM <- if (length(args) >= 1L) strsplit(args[[1L]], ",", fixed = TRUE)[[1L]] else c("kasp", "caps")
TASK <- if (length(args) >= 2L) args[[2L]] else "codominant"

# ---- always-on measurement (stage timers, counters, Rprof at 5 ms) ----------
source(file.path("dev", "profile-record.R"))
prof <- profile_begin(paste(c("rht", CHEM, TASK), collapse = "-"))

# ---- the alleles ------------------------------------------------------------
alleles <- data.frame(
  allele = c("Rht-B1a", "Rht-B1b", "Rht-B1e", "Rht-B1p"),
  chrom = "chr4B",
  pos = c(30861562L, 30861571L, 30861562L, 30861559L),
  ref = c("A", "C", "A", "C"),
  alt = c("A", "T", "T", "T"),
  role = c("ref", "alt", "alt", "alt"),
  stringsAsFactors = FALSE
)
# the haplotype layer: the same four rows, in the shape marker_context() reads
haplotypes <- data.frame(
  haplotype = alleles$allele, freq = NA_real_, chrom = alleles$chrom,
  pos = alleles$pos, ref = alleles$ref, alt = alleles$alt,
  stringsAsFactors = FALSE
)

# ---- genome and traps -------------------------------------------------------
genome <- profile_stage(prof, "genome", marker_genome(GENOME, build = "IWGSCv1.0"))
genome$blast_db <- profile_stage(prof, "blast_index", tidymarkers:::index_build(
  genome_index(genome, strategy = "blast", dir = "/root/genomes", threads = 4L)
))
traps <- profile_stage(prof, "traps", competitive_homologs(
  REGION, genome,
  method = "blast", min_identity = 0.90
))

# ---- the plan: the same `+` chain as the single-assay script ----------------
plan <- profile_stage(prof, "plan", marker_plan(genome, region = REGION) +
  marker_context(haplotypes = haplotypes) +
  marker_tech(schemes = CHEM, task = TASK) +
  marker_traps(traps) +
  marker_trap_policy("penalise"))

# ---- the system -------------------------------------------------------------
# T22: serial is faster than 8 tiny bplapply forks on this system
CORES <- as.integer(Sys.getenv("TIDYMARKERS_CORES", "1"))
perf_reset()
started <- proc.time()[["elapsed"]]
sys <- profile_stage(prof, "design_system", design_system(
  alleles,
  context = plan, flank = 150L, cores = CORES, progress = TRUE
))
profile_counter(prof, "design_screens", sys$screen$design_screens %||% NA_integer_)
wall <- proc.time()[["elapsed"]] - started

cat("\n== system\n")
print(sys$system)
cat("\nwall:", round(wall, 1), "s\n")
perf <- perf_snapshot()
cat("\n== wall sinks (elapsed s, calls)\n")
if (length(perf)) {
  for (nm in names(perf)) {
    cat(sprintf("  %-28s %8.1f s  %6d calls\n", nm, perf[[nm]]$seconds, perf[[nm]]$calls))
  }
} else {
  cat("  (none recorded)\n")
}
profile_counter(prof, "cores", CORES)
for (nm in names(perf)) {
  profile_counter(prof, paste0("perf_seconds_", nm), round(perf[[nm]]$seconds, 2))
  profile_counter(prof, paste0("perf_calls_", nm), perf[[nm]]$calls)
}

cat("\nref arms:", paste(names(sys$ref_arm), sys$ref_arm, sep = "="), "\n")
cat("COMs:", paste(names(sys$com), sys$com, sep = "="), "\n")
cat(
  "shared COM:",
  paste(names(sys$shared_com), sys$shared_com, sep = "="), "\n"
)
cat("uncovered:", if (length(sys$uncovered)) paste(sys$uncovered, collapse = ", ") else "none", "\n")
cat("avoid unread by:", if (length(sys$avoid_unread)) paste(sys$avoid_unread, collapse = ", ") else "none", "\n")
cat("\n== marker blocks (REF and ALT at each marker's own site)\n")
print(sys$marker_blocks %||% sys$allele_matrix)
cat("\n== separation (which alleles each marker separates)\n")
print(as.data.frame(sys$separation %||% tibble::tibble()))
cat("rejected designs:\n")
print(as.data.frame(sys$rejected_designs))
cat("matrix notes:", paste(names(sys$matrix_notes), sys$matrix_notes, sep = "="), "\n")
cat("\n== suite\n")
print(sys$suite$table[, c("allele", "scheme", "candidate", "rank", "com", "gate_status", "reason")])

# ---- feature annotation (committed data, no network at run time) -----------
# Ensembl Plants REST, IWGSC v1.0: the gene model for Rht-B1.  The GFF3 under
# data-raw/annotations/ carries the REST URL and the assembly note; the figure
# reads the file, never the network.
annotation_file <- file.path("data-raw", "annotations", "rht-b1-iwgsc.gff3")
features <- if (file.exists(annotation_file)) {
  marker_features(annotation_file, chrom = "chr4B")
} else {
  NULL
}
if (!is.null(features)) {
  cat(
    "\n== feature row\n",
    sep = ""
  )
  print(as.data.frame(features)[, intersect(
    c("chrom", "start", "end", "strand", "name", "type"),
    names(as.data.frame(features))
  )])
} else {
  cat("\nfeature row: no annotation file (", annotation_file, ")\n", sep = "")
}

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
profile_stage(prof, "write", {
  saveRDS(sys, file.path(OUT_DIR, "rht-system.rds"))
  utils::write.csv(as.data.frame(sys$system), file.path(OUT_DIR, "rht-system.csv"), row.names = FALSE)
  blocks <- sys$marker_blocks %||% sys$allele_matrix
  for (sc in names(blocks)) {
    for (marker in names(blocks[[sc]])) {
      utils::write.csv(
        as.data.frame(blocks[[sc]][[marker]]),
        file.path(OUT_DIR, paste0("rht-system-block-", sc, "-", marker, ".csv"))
      )
    }
  }
  utils::write.csv(
    as.data.frame(sys$separation),
    file.path(OUT_DIR, "rht-system-separation.csv"),
    row.names = FALSE
  )
  utils::write.csv(as.data.frame(sys$compatibility), file.path(OUT_DIR, "rht-system-dimers.csv"), row.names = FALSE)
  ggplot2::ggsave(file.path(OUT_DIR, "rht-system.png"), plot(sys), width = 12, height = 8, dpi = 110)
  b1p <- sys$markers[["Rht-B1p|kasp"]]
  if (!is.null(b1p)) {
    ggplot2::ggsave(
      file.path(OUT_DIR, "rht-b1p-kasp.png"),
      plot(b1p, genome = genome, features = features),
      width = 10, height = 6, dpi = 110
    )
  }
  caps_plots <- c(
    "Rht-B1b|caps" = "rht-b1b-caps.png",
    "Rht-B1p|caps" = "rht-b1p-caps.png"
  )
  for (key in names(caps_plots)) {
    m <- sys$markers[[key]]
    if (!is.null(m)) {
      ggplot2::ggsave(
        file.path(OUT_DIR, caps_plots[[key]]),
        plot(m, genome = genome, features = features),
        width = 20, height = 12, dpi = 150
      )
    }
  }
})

# ---- counters and object sizes the profile is read against ------------------
screen <- sys$screen %||% list()
profile_counter(prof, "genome_screens", screen$genome_screens %||% NA_integer_)
profile_counter(prof, "blast_calls", screen$blast_calls %||% NA_integer_)
profile_counter(prof, "unique_primers", screen$unique_primers %||% NA_integer_)
profile_counter(prof, "dropped", screen$dropped %||% NA_integer_)
profile_counter(prof, "dropped_primers", screen$dropped_primers %||% NA_integer_)
profile_counter(prof, "duplicates", screen$duplicates %||% NA_integer_)
profile_counter(prof, "cache_hits", attr(sys$cache, "hits") %||% 0L)
profile_size(prof, "genome_handle", genome)
profile_size(prof, "template", sys$plan$genome %||% sys$plan)
profile_size(prof, "design_cache", sys$cache)
profile_end(prof)

cat("\nwritten:", file.path(OUT_DIR, "rht-system.rds"), "and rht-system.png\n")
