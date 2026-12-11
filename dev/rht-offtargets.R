#!/usr/bin/env Rscript
# =============================================================================
#  rht-offtargets.R  --  Are the exact off-target primer hits usable?  What is around them?
# =============================================================================
#  The KASP check reports "off-target exact primer hits" as a failure, but a hit
#  only dooms the assay if the genome around it looks like the target locus.  For
#  every exact hit of each primer this pulls +-100 bp of genomic context and
#  compares it with the same primer's context at the target locus:
#
#    - differences inside the primer's own footprint  -> the hit is not really
#      exact once the primer is moved 1-3 nt, so the assay can be rescued by a
#      shift;
#    - differences within 10 nt of the 3' end          -> a longer primer or a
#      nearby 3'-anchored allele can be used;
#    - nothing at all                                   -> the hit is a true
#      duplicate of the locus and no placement rescues it.
#
#  Run: Rscript dev/rht-offtargets.R [genome.fna] [locus chr:pos:ref:alt]
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(DECIPHER)
})

args <- commandArgs(trailingOnly = TRUE)
GENOME <- if (length(args) >= 1L) args[[1L]] else "/root/genomes/iwgsc_v1.0.fna"
LOCUS <- if (length(args) >= 2L) args[[2L]] else "chr4B:30861562:A:T"
FLANK <- 100L

# the trio the B1e design returned (dev/rht-haplotypes.R output); a re-design is
# minutes, this script only asks what is around the hits
primers <- c(
  AS_ref = "ATGGCGGACGTGGCGCAGA",
  AS_alt = "ATGGCGGACGTGGCGCAGT",
  COM = "GTGGGTGGCGAAGCTGTCGT"
)
locus <- strsplit(LOCUS, ":", fixed = TRUE)[[1L]]
locus_chrom <- locus[[1L]]
locus_pos <- as.integer(locus[[2L]])

faidx <- paste0(GENOME, ".fai")
if (!file.exists(faidx)) {
  stop("missing ", faidx, " (samtools faidx ", GENOME, ")")
}

read_region <- function(chrom, start, end) {
  start <- max(1L, as.integer(start))
  out <- system2("samtools", c("faidx", shQuote(GENOME), sprintf("%s:%d-%d", chrom, start, as.integer(end))),
    stdout = TRUE, stderr = FALSE
  )
  out <- out[!startsWith(out, ">")]
  toupper(paste(out, collapse = ""))
}

# exact hits, one blastn pass for every primer
tmp <- tempfile(fileext = ".fa")
on.exit(unlink(tmp), add = TRUE)
writeLines(unlist(lapply(names(primers), function(nm) c(paste0(">", nm), primers[[nm]]))), tmp)
args_blast <- c(
  "-task", "blastn-short", "-query", shQuote(tmp), "-db", shQuote(GENOME),
  # one shell-quoted token: the field list has spaces and system2() would split it
  "-outfmt", shQuote("6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send"),
  "-evalue", "1000", "-word_size", "7", "-max_target_seqs", "5000"
)
hits <- system2("blastn", args_blast, stdout = TRUE, stderr = FALSE)
if (!length(hits)) {
  stop("no hits at all - is the BLAST database built at ", GENOME, "?")
}
tab <- utils::read.delim(text = hits, header = FALSE, stringsAsFactors = FALSE)
names(tab) <- c("primer", "chrom", "pident", "len", "mismatch", "gapopen", "qstart", "qend", "sstart", "send")
tab <- tab[tab$len == nchar(primers[tab$primer]) & tab$mismatch == 0L & tab$gapopen == 0L, , drop = FALSE]

# the target locus context, per primer strand: blast reports the subject range in
# the orientation of the plus strand, so a hit is normalised the same way
target <- read_region(locus_chrom, locus_pos - FLANK, locus_pos + FLANK)
cat("locus:", LOCUS, "| exact hits:", nrow(tab), "\n\n")

for (i in seq_len(nrow(tab))) {
  h <- tab[i, , drop = FALSE]
  lo <- min(h$sstart, h$send)
  hi <- max(h$sstart, h$send)
  ctx <- read_region(h$chrom, lo - FLANK, hi + FLANK)
  if (h$sstart > h$send) {
    ctx <- as.character(reverseComplement(DNAString(ctx)))
    target_ctx <- as.character(reverseComplement(DNAString(target)))
  } else {
    target_ctx <- target
  }
  aln <- AlignSeqs(DNAStringSet(c(target = target_ctx, hit = ctx)), verbose = FALSE)
  m <- as.matrix(aln)
  d <- which(m["target", ] != m["hit", ])
  # where the primer sits in the alignment: the hit's own range
  primer_start <- FLANK + 1L
  primer_end <- FLANK + nchar(primers[h$primer])
  near3p <- d[abs(d - primer_end) <= 10L]
  in_foot <- d[d >= primer_start & d <= primer_end]
  # the actionable number: how far the closest difference sits from the
  # primer's 3' base (positive = downstream, negative = under the primer)
  nearest <- if (length(d)) d[which.min(abs(d - primer_end))] - primer_end else NA_integer_
  cat(sprintf(
    "%-7s %-6s %10d-%10d  %s\n", h$primer, h$chrom, lo, hi,
    if (identical(h$chrom, locus_chrom) && abs(lo - (locus_pos - nchar(primers[h$primer]) + 1L)) < 5L) {
      "TARGET locus"
    } else {
      sprintf("diffs context %d | in footprint %d | nearest diff %+d nt from 3' end",
        length(d), length(in_foot), nearest)
    }
  ))
}
