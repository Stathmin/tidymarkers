#!/usr/bin/env Rscript
# =============================================================================
#  rht-pair-b1b.R  --  Rht-B1b on the frozen Rht-B1e common primer + the pair's compatibility
# =============================================================================
#  Step 1 (dev/rht-haplotypes.R Rht-B1e) leaves the design in
#  dev/out/rht-b1e-design.rds.  Only the Rht-B1b AS pair is missing: the COM is
#  frozen, the window is the same, so nothing re-runs the plan.
#
#    design_as_primers()     -> the AS grid on the stored window (seconds, no genome)
#    assemble_primer_assay() -> only the finalists, because the genome-side
#                               checks (off-target, in-silico PCR) are the cost
#
#  It then writes the second marker (RDS + figure) and the one-tube chemistry of
#  the pair: `primer_set_compatibility()` for cross-dimers, `dimer_thermo()` for
#  the dG behind them.
#
#  Run: Rscript dev/rht-pair-b1b.R [genome.fna] [n_finalists]
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(tidymarkers)
})

args <- commandArgs(trailingOnly = TRUE)
GENOME <- if (length(args) >= 1L) args[[1L]] else "/root/genomes/iwgsc_v1.0.fna"
# one finalist by default: each `assemble_primer_assay()` scans the 14.5 Gb
# genome, so three candidates cost three scans for one answer
N_FINAL <- if (length(args) >= 2L) as.integer(args[[2L]]) else 1L
OUT_DIR <- file.path("dev", "out")

source("dev/rht-alleles.R")

# ---- what step 1 already decided -------------------------------------------
b1e <- readRDS(file.path(OUT_DIR, "rht-b1e-design.rds"))
frozen_com <- b1e$assay$com[[1L]]
window <- b1e$template$seq # the XString the first designer worked on
snp_e_i <- b1e$template$snp_i
snp_e <- b1e$snp$pos[[1L]]
snp_b <- snp_e + 9L # 30861571, the Rht-B1b C>T

cat("window", nchar(window), "bp | Rht-B1e at", snp_e, "| Rht-B1b at", snp_b, "\n")
cat("frozen COM:", frozen_com, "\n")

# ---- the missing pair, window-local ----------------------------------------
# the same GC/Tm windows the first design was graded on, from its own RDS:
# without them the grid returns 30-mers at 73 C
as_pairs <- tidymarkers:::design_as_primers(
  window, snp_e_i + 9L,
  ref = "C", alt = "T", strands = "+",
  gc_range = b1e$limits$gc, tm_range = b1e$limits$as_tm
)
cat("\nAS configurations for Rht-B1b:", nrow(as_pairs), "\n")
as_pairs <- as_pairs[order(-as_pairs$discrimination), ]
print(
  utils::head(as_pairs[, c("as_length", "ref_primer", "alt_primer", "discrimination", "tm")], 5L),
  row.names = FALSE
)

# ---- grade the finalists on the frozen COM --------------------------------
genome <- marker_genome(GENOME, build = "IWGSCv1.0", blast_db = GENOME)
snp_b1b <- data.frame(chrom = "chr4B", pos = snp_b, ref = "C", alt = "T")

grade <- function(ref_arm, alt_arm) {
  done <- try(
    assemble_primer_assay(
      genome, snp = snp_b1b,
      primers = c(AS_ref = ref_arm, AS_alt = alt_arm, COM = frozen_com),
      flank = 150L
    ),
    silent = TRUE
  )
  if (inherits(done, "try-error")) {
    return(NULL)
  }
  ch <- as.data.frame(marker_design_checks(done))
  list(
    marker = done,
    row = data.frame(
      as_length = nchar(alt_arm), ref_arm = ref_arm, alt_arm = alt_arm,
      amplicon = if (length(done$assay$amplicon)) done$assay$amplicon[[1L]] else NA_integer_,
      com_tm = if (length(done$assay$com_tm)) done$assay$com_tm[[1L]] else NA_real_,
      discrimination = if (length(done$efficiency$discrimination)) {
        done$efficiency$discrimination[[1L]]
      } else {
        NA_real_
      },
      fails = sum(ch$status == "fail"),
      failed = paste(ch$criterion[ch$status == "fail"], collapse = "; "),
      stringsAsFactors = FALSE
    )
  )
}

finals <- utils::head(as_pairs, N_FINAL)
graded <- lapply(seq_len(nrow(finals)), function(i) grade(finals$ref_primer[[i]], finals$alt_primer[[i]]))
graded <- graded[!vapply(graded, is.null, logical(1))]
tab <- do.call(rbind, lapply(graded, `[[`, "row"))
tab <- tab[order(tab$fails, -tab$discrimination), , drop = FALSE]
cat("\n== finalists on the frozen COM\n")
print(tab[, c("as_length", "alt_arm", "amplicon", "com_tm", "discrimination", "fails")],
  row.names = FALSE
)
cat("\nfailed rows:\n")
for (i in seq_len(nrow(tab))) {
  cat(sprintf("  %s: %s\n", tab$alt_arm[[i]], tab$failed[[i]]))
}

best_i <- which(tab$fails == min(tab$fails))[1L]
# the export is the object; the figure is a one-liner from it
# (plot(readRDS(...)) needs no genome: the template and the layers are inside)
best <- graded[[best_i]]$marker
# the fixed-primer constructor knows nothing about the layers the first design
# screened, so they are attached the way the design path attaches them: fields,
# with the trap set and the allele table the pair actually shares
tgt <- data.frame(chrom = "chr4B", pos = snp_b, ref = "C", alt = "T", label = "Rht-B1b")
best$traps <- b1e$traps
best$avoid <- allele_differences(ALLELE_TABLE, tgt, 150L)
best$haplotypes <- data.frame(
  haplotype = "Rht-B1b", freq = NA_real_, chrom = "chr4B",
  pos = snp_b, ref = "C", alt = "T"
)
best$layer_provenance <- data.frame(
  layer = c("traps", "avoid"),
  source = c("blast", "marker_context(avoid = )"),
  target = c("chr4B:30861412-30861712", "chr4B"),
  n = c(nrow(best$traps), nrow(best$avoid)),
  policy = c("penalise", NA_character_), max_mismatch = c(1L, NA_integer_)
)
# and it is graded on the coordinate the COM was designed on, not on the
# textbook window `assemble_primer_assay()` carries by default
best$evaluation <- marker_design_checks(best, limits = b1e$limits)
saveRDS(best, file.path(OUT_DIR, "rht-b1b-design.rds"))
cat("\nsecond marker:", file.path(OUT_DIR, "rht-b1b-design.rds"), "\n")

# ---- one tube: both markers on one COM -------------------------------------
pool <- c(
  `B1e REF` = b1e$assay$as_ref[[1L]],
  `B1e ALT` = b1e$assay$as_alt[[1L]],
  `B1b REF` = tab$ref_arm[[best_i]],
  `B1b ALT` = tab$alt_arm[[best_i]],
  COM = frozen_com
)
compat <- primer_set_compatibility(pool)
cat("\n== primer_set_compatibility (both markers, one tube)\n")
print(as.data.frame(compat), row.names = FALSE)

dg <- as.data.frame(dimer_thermo(pool))
cat("\n== dimer dG (UNAFold hybrid-min, antiparallel), strongest first\n")
print(utils::head(dg[order(dg$dg), ], 6L), row.names = FALSE)

utils::write.csv(dg, file.path(OUT_DIR, "rht-pair-dimers.csv"), row.names = FALSE)

utils::write.csv(tab, file.path(OUT_DIR, "rht-pair-b1b-arms.csv"), row.names = FALSE)
utils::write.csv(as.data.frame(compat), file.path(OUT_DIR, "rht-pair-compatibility.csv"), row.names = FALSE)
cat("\nwritten:", file.path(OUT_DIR, "rht-pair-compatibility.csv"), "+ rht-pair-dimers.csv\n")
