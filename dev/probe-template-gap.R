#  Does one reference gap in the flank abort any designer?  (ADR 0156, ZV209)
#
#  `primer_candidates()` used to hand every window to the Tm boundary, so a
#  single `N` in the scanned flank aborted the design.  The fix drops the
#  unreadable rows in the shared grid, which every designer inherits; this
#  probe is the evidence that the rule holds across the scheme list, not just
#  for the designer the report came from.
#
#  Usage: Rscript dev/probe-template-gap.R
#
#  For each scheme it prints the elapsed time and either the class the
#  designer answered or the abort.  A scheme that refuses the fixture (`NULL`,
#  "no haplotype", "not an InDel size polymorphism") is run a second time on
#  the un-gapped template: identical output means the gap was not the reason.
suppressMessages(pkgload::load_all(".", helpers = FALSE, quiet = TRUE))
source("tests/testthat/helper-sequences.R")

W <- as.character(bseq(1200L, 2L))
# two gaps far from the SNP, inside every plausible flank
gapped <- paste0(substr(W, 1L, 120L), "N", substr(W, 122L, 900L), "N", substr(W, 902L, 1200L))

snp_for <- function(seq) {
  ref <- substr(seq, 600L, 600L)
  list(
    genome = Biostrings::DNAStringSet(c(Chr1 = seq)),
    snp = tibble::tibble(
      chrom = "Chr1", pos = 600L, ref = ref,
      alt = setdiff(c("A", "C", "G", "T"), ref)[1L]
    )
  )
}

schemes <- c(
  "snp", "indel", "multi", "lax", "duplex", "asq", "caps", "arms", "hrm",
  "indel_size", "ssr", "sanger", "taqman", "dpcr", "crispr", "castpcr",
  "rpa", "lamp", "snapshot"
)

answer <- function(genome, snp, sc) {
  tryCatch(
    {
      m <- tidymarkers:::marker_design_at(genome, snp, sc)
      if (is.null(m)) "NULL" else class(m)[1L]
    },
    error = function(e) paste0("ERROR  ", conditionMessage(e))
  )
}

for (sc in schemes) {
  t0 <- Sys.time()
  g <- snp_for(gapped)
  r <- answer(g$genome, g$snp, sc)
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("%-11s %5.1fs  %s\n", sc, seconds, r))
  if (identical(r, "NULL")) {
    u <- snp_for(W)
    cat(sprintf("%-11s %11s  without the gap: %s\n", "", "", answer(u$genome, u$snp, sc)))
  }
  flush.console()
}
