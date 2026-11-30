# =============================================================================
#  soybean_locus_crate_claims.R  --  the committed claims of the soybean crate
# =============================================================================
#  The crate writes claims.tsv into its RO-Crate, which is a temp path.  This
#  runs the real build on the committed fixture and keeps the one table a
#  reader asks for, so a claim in the package can be diffed against the code
#  that made it.
#
#  Run: Rscript data-raw/soybean_locus_crate_claims.R
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
setwd(root)
suppressMessages(pkgload::load_all(root, quiet = TRUE))

fixture <- fs::path(root, "inst", "extdata", "locus-crate", "soybean")
genome <- read_genome_fasta(fs::path(fixture, "soybean_windows.fa"))
crate <- marker_locus_crate(
  fixture, genome,
  dir = tempfile("soybean-locus-crate-"), created = "2026-11-29T00:00:00Z"
)

out <- fs::path(root, "inst", "extdata", "soybean_locus_crate_claims.tsv")
readr::write_tsv(crate$claims, out, na = "")
message("wrote ", out, " (", nrow(crate$claims), " claim(s))")
