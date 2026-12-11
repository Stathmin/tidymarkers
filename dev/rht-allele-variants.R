#!/usr/bin/env Rscript
# =============================================================================
#  rht-allele-variants.R  --  What separates Rht-B1e from the other Rht-B1 alleles?
# =============================================================================
#  Records (dev/genomes/ann/gb/b1.fa):
#    FR668586  Rht-B1a      MG681100  Rht-B1b      KT013263  Rht-B1p
#    JX993606  Rht-B1e      FM878945  Rht-B1e      JF930280  Rht-B1e
#
#  The records differ in structure (genomic vs mRNA, different UTR lengths), so a
#  whole-record MSA is noise.  This takes the exon segment around the causal site
#  - anchored on the AS-ref primer motif, which every record carries - and
#  compares only that, which is the sequence the KASP pair actually reads.
#
#  Run:  Rscript dev/rht-allele-variants.R [records.fa] [flank]
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(DECIPHER)
})

args <- commandArgs(trailingOnly = TRUE)
# every record of the gene, however the FASTA files are split; duplicates are
# dropped by accession so the same record in two files counts once
RECORDS <- if (length(args) >= 1L) args else "/root/genomes/ann/gb/b1.fa"
FLANK <- 120L
OUT_CSV <- file.path("dev", "out", "rht-allele-variants.csv")
AS_REF <- "ATGGCGGACGTGGCGCAG" # the AS-ref primer minus its 3' base

allele_of <- function(acc) {
  switch(sub("\\..*$", "", acc),
    FR668586 = "Rht-B1a",
    MG681100 = "Rht-B1b",
    KT013263 = "Rht-B1p",
    JX993606 = "Rht-B1e",
    FM878945 = "Rht-B1e",
    JF930280 = "Rht-B1e",
    acc
  )
}

seqs <- do.call(c, lapply(RECORDS, readDNAStringSet))
names(seqs) <- vapply(strsplit(names(seqs), " ", fixed = TRUE), `[[`, character(1), 1L)
seqs <- seqs[!duplicated(names(seqs))]

segments <- lapply(names(seqs), function(acc) {
  s <- seqs[[acc]]
  hit <- matchPattern(DNAString(AS_REF), s, max.mismatch = 1L)
  if (!length(hit)) {
    warning(acc, ": the AS-ref motif is missing, skipped")
    return(NULL)
  }
  snp <- end(hit)[[1L]] + 1L
  # a DNAString has length(), not width(): width() is the XStringSet accessor
  lo <- max(1L, snp - FLANK)
  hi <- min(length(s), snp + FLANK)
  Biostrings::subseq(s, lo, hi)
})
# lapply() drops the names, so they are put back before filtering: the allele
# label is what the table and the reference row are keyed on
names(segments) <- names(seqs)
keep <- !vapply(segments, is.null, logical(1))
segments <- DNAStringSet(segments[keep])
names(segments) <- vapply(names(segments), allele_of, character(1))

msa <- AlignSeqs(segments, verbose = FALSE)
mat <- as.matrix(msa)
rownames(mat) <- names(segments)
# offset 0 = the causal base: the segment starts FLANK bases before it, and the
# alignment may have inserted gaps, so the anchor is found again in the MSA
# every segment starts FLANK bases before its own SNP, so the causal base is the
# (FLANK + 1)-th base of the reference row; the alignment inserted gaps, so the
# column is found by counting non-gap bases, not by searching the motif again
ref_bases <- mat[grep("^Rht-B1a", rownames(mat))[1L], ]
snp_col <- which(cumsum(ref_bases != "-") == FLANK + 1L)[[1L]]

variable <- which(apply(mat, 2L, function(col) {
  b <- col[col != "-"]
  length(unique(b)) > 1L || (length(b) > 0L && length(b) < length(col))
}))

cat("records:", nrow(mat), "| segment columns:", ncol(mat), "| variable sites:", length(variable), "\n")
cat("offset 0 = the Rht-B1e causal base\n\n")

if (length(variable)) {
  tab <- data.frame(
    offset = variable - snp_col,
    allele = vapply(variable, function(j) paste0(mat[, j], collapse = ""), character(1)),
    stringsAsFactors = FALSE
  )
  names(tab)[[2L]] <- "bases"
  print(tab, row.names = FALSE)
} else {
  cat("the segments are identical - no other substitution in this window\n")
}

cat("\n== per accession, differences from Rht-B1a in this window\n")
ref_row <- mat[grep("^Rht-B1a", rownames(mat))[1L], ]
for (i in seq_len(nrow(mat))) {
  if (grepl("^Rht-B1a", rownames(mat)[[i]])) next
  d <- sum(mat[i, ] != ref_row)
  cat(sprintf("%-9s %d\n", rownames(mat)[[i]], d))
}

dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
out <- data.frame(
  column = variable,
  offset = variable - snp_col,
  t(mat[, variable, drop = FALSE]),
  check.names = FALSE
)
utils::write.csv(out, OUT_CSV, row.names = FALSE)
cat("\nwritten:", OUT_CSV, "\n")
