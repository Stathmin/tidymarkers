#!/usr/bin/env Rscript
# =============================================================================
#  Run:  sourced by dev/rht-haplotypes.R and dev/rht-pair-b1b.R
#  rht-alleles.R  --  Allele context shared by the Rht-B1 scripts
# =============================================================================
#  dev/rht-allele-cds.R writes dev/out/rht-allele-cds.csv: one row per CDS base,
#  one column per GenBank record plus `from_snp`, the offset from the Rht-B1e
#  causal base.  `allele_differences()` turns that into the `avoid` table the
#  designer reads (ADR 0228): every position where another allele differs from
#  Rht-B1a (= the reference genome) inside the design window.
#
#  Sourced by dev/rht-haplotypes.R and dev/rht-pair-b1b.R so the convention lives
#  in one place.
# =============================================================================

ALLELE_TABLE <- file.path("dev", "out", "rht-allele-cds.csv")
# `from_snp` in that table is anchored on the Rht-B1e causal base, not on the
# target of the current run: mapping it with snp$pos shifted every row by the
# distance between the two SNPs when the target was Rht-B1b (562 -> 571), which
# put the avoid base exactly on the target base and zeroed the margin.
ALLELE_ANCHOR <- 30861562L # chr4B, the Rht-B1e A>T

allele_differences <- function(path, snp, flank) {
  if (!file.exists(path)) {
    stop("missing ", path, ": run dev/rht-allele-cds.R first")
  }
  tab <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  cols <- setdiff(names(tab), c("cds_pos", "from_snp"))
  allele <- sub(" \\(.*$", "", cols)
  ref_col <- which(allele == "Rht-B1a")[[1L]]
  ref <- tab[[cols[[ref_col]]]]
  rows <- lapply(seq_along(cols), function(k) {
    if (allele[[k]] == "Rht-B1a") {
      return(NULL)
    }
    b <- tab[[cols[[k]]]]
    d <- which(!is.na(b) & !is.na(ref) & b != ref & abs(tab$from_snp) <= flank)
    if (!length(d)) {
      return(NULL)
    }
    data.frame(
      haplotype = allele[[k]], freq = NA_real_, chrom = snp$chrom,
      pos = ALLELE_ANCHOR + tab$from_snp[d], ref = ref[d], alt = b[d],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    return(NULL)
  }
  # several accessions of one allele give the same difference; an avoid row is a
  # genotype, not a record, so duplicates collapse
  out <- unique(out[, c("haplotype", "chrom", "pos", "ref", "alt")])
  out[out$haplotype != snp$label, , drop = FALSE]
}
