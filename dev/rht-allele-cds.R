#!/usr/bin/env Rscript
# =============================================================================
#  rht-allele-cds.R  --  What separates Rht-B1e from the other Rht-B1 alleles, across the whole CDS?
# =============================================================================
#  Records (dev/genomes/ann/gb/b1.fa + b1e_all.fa):
#    FR668586  Rht-B1a   MG681100  Rht-B1b   KT013263  Rht-B1p
#    JX993606  Rht-B1e   FM878945  Rht-B1e   JF930280  Rht-B1e
#
#  The records differ in structure (genomic with introns vs mRNA, different
#  UTRs), so a whole-record MSA is noise.  This projects every record onto the
#  Rht-B1b mRNA (MG681100, CDS only) by pairwise local alignment and reports:
#    1. every position where all three Rht-B1e records share a base that no
#       other allele has  -> the sites a B1e-specific assay could anchor on;
#    2. the per-allele difference count over the CDS.
#
#  Run:  Rscript dev/rht-allele-cds.R [records.fa ...]
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(DECIPHER)
})

args <- commandArgs(trailingOnly = TRUE)
RECORDS <- if (length(args)) args else c(
  "/root/genomes/ann/gb/b1.fa",
  "/root/genomes/ann/gb/b1e_all.fa"
)
OUT_CSV <- file.path("dev", "out", "rht-allele-cds.csv")
AS_REF <- "ATGGCGGACGTGGCGCAG" # anchors the causal site on the CDS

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
alleles <- vapply(names(seqs), allele_of, character(1))

# the CDS frame: the Rht-B1b mRNA is coding sequence only
ref_acc <- names(seqs)[grep("^Rht-B1b$", alleles)[1L]]
ref <- seqs[[ref_acc]]
ref_len <- length(ref)

# project each record onto the reference coordinates: a base for every reference
# position it covers, NA where the record has no base there
# DECIPHER aligns the pair; `pwalign` is not installed here and Biostrings no
# longer carries pairwiseAlignment, so the two-sequence MSA is the local route
project <- function(rec) {
  aln <- AlignSeqs(DNAStringSet(c(ref = ref, rec = rec)), verbose = FALSE)
  m <- as.matrix(aln)
  p <- m["ref", ]
  s <- m["rec", ]
  out <- rep(NA_character_, ref_len)
  pos <- 0L
  # `p` is one element per alignment column, so the loop is over columns, not
  # over the characters of its first string
  for (i in seq_along(p)) {
    pb <- p[[i]]
    if (pb == "-") next
    pos <- pos + 1L
    sb <- s[[i]]
    if (sb != "-") out[[pos]] <- sb
  }
  out
}

proj <- lapply(seqs, project)
mat <- do.call(rbind, proj)
rownames(mat) <- paste0(alleles, " (", names(seqs), ")")

cat("reference:", ref_acc, "| CDS length:", ref_len, "bp\n\n")

is_b1e <- grepl("^Rht-B1e", rownames(mat))
others <- !is_b1e
site_alleles <- apply(mat, 2L, function(col) {
  e <- unique(stats::na.omit(col[is_b1e]))
  o <- unique(stats::na.omit(col[others]))
  length(e) == 1L && length(o) == 1L && e != o
})
b1e_sites <- which(site_alleles)
cat("B1e-specific CDS positions (all three B1e records share a base no other allele has):\n")
if (length(b1e_sites)) {
  # where in the amplicon does a site sit?  offsets relative to the causal base
  anchor <- matchPattern(DNAString(AS_REF), ref)
  snp_cds <- end(anchor)[[1L]] + 1L
  tab <- data.frame(
    cds_pos = b1e_sites,
    from_snp = b1e_sites - snp_cds,
    B1e = vapply(b1e_sites, function(j) unique(stats::na.omit(mat[is_b1e, j]))[[1L]], character(1)),
    other = vapply(b1e_sites, function(j) unique(stats::na.omit(mat[others, j]))[[1L]], character(1))
  )
  print(tab, row.names = FALSE)
} else {
  cat("none\n")
}

cat("\n== differences over the CDS, per accession (positions both cover)\n")
ref_row <- mat[1L, ]
for (i in seq_len(nrow(mat))) {
  if (i == 1L) next
  both <- !is.na(mat[i, ]) & !is.na(ref_row)
  d <- sum(mat[i, both] != ref_row[both])
  cat(sprintf("%-9s %4d site(s) differ from %s\n", rownames(mat)[[i]], d, rownames(mat)[[1L]]))
}

dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
# `from_snp` travels with the table: the design script maps every allele
# difference onto the genome with `snp$pos + from_snp`, so nobody has to redo the
# CDS -> genome offset by hand
anchor <- matchPattern(DNAString(AS_REF), ref)
snp_cds <- end(anchor)[[1L]] + 1L
utils::write.csv(
  data.frame(
    cds_pos = seq_len(ref_len),
    from_snp = seq_len(ref_len) - snp_cds,
    t(mat),
    check.names = FALSE
  ),
  OUT_CSV,
  row.names = FALSE
)
cat("\nwritten:", OUT_CSV, "\n")
