#!/usr/bin/env Rscript
# =============================================================================
#  Rht-B1 / Rht-D1 haplotypes and KASP design on the wheat genome
# =============================================================================
#  Alleles, primers, enzymes: Porotnikov, Mitrofanova & Antonova 2022,
#  Vavilov J. Genet. Breed. 26(2):128-138, doi 10.18699/VJGB-22-16 (Tables 1-3).
#  Reference: IWGSC Chinese Spring, Rht-B1a / Rht-D1a.
#
#  Coordinates are the paper's four nonsense substitutions, checked on the
#  genome twice: the codon each one turns into TAG, and the restriction site the
#  CAPS marker needs (GCAGC->GTAGC for BstV1I, GCGC->GCGT for BstHHI,
#  CTGGAG->CTGTAG for BstSFI).
#
#    Rht-B1b  chr4B:30 861 571  C>T   CAG>UAG (Gln>stop)
#    Rht-B1e  chr4B:30 861 562  A>T   AAG>UAG (Lys>stop)
#    Rht-B1p  chr4B:30 861 559  C>T   CAG>UAG (Gln>stop)
#    Rht-D1b  chr4D:18 781 242  G>T   CTGGAG>CTGTAG
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(tidymarkers)
})

GENOME <- "/root/genomes/iwgsc_v1.0.fna"

# ---- the four targets -------------------------------------------------------
loci <- tibble::tribble(
  ~chrom,  ~pos,        ~ref, ~alt, ~label,
  "chr4B", 30861571L,   "C",  "T",  "Rht-B1b",
  "chr4B", 30861562L,   "A",  "T",  "Rht-B1e",
  "chr4B", 30861559L,   "C",  "T",  "Rht-B1p",
  "chr4D", 18781242L,   "G",  "T",  "Rht-D1b"
)

# ---- the paper's alleles as haplotypes at those sites ----------------------
# The four nonsense sites, plus the only linked block the GenBank haplotypes
# carry: D1b vs D1a differ by CGTC>GACG ~300 bp downstream of the causal SNP
# (KC614645 and KC614647 agree on it; B1b/B1e/B1p show nothing beyond their own
# substitution). The block's genome coordinate is derived from the amplicon
# context and is marked for confirmation on the official assembly.
haplotypes <- tibble::tribble(
  ~haplotype, ~freq, ~chrom,  ~pos,       ~ref, ~alt,
  "Rht-B1b",  NA,    "chr4B", 30861571L,  "C",  "T",
  "Rht-B1e",  NA,    "chr4B", 30861562L,  "A",  "T",
  "Rht-B1p",  NA,    "chr4B", 30861559L,  "C",  "T",
  "Rht-D1b",  NA,    "chr4D", 18781242L,  "G",  "T",
  "Rht-D1b",  NA,    "chr4D", 18781544L,  "C",  "G", # linked block, 1/4
  "Rht-D1b",  NA,    "chr4D", 18781545L,  "G",  "A", # linked block, 2/4
  "Rht-D1b",  NA,    "chr4D", 18781546L,  "T",  "C", # linked block, 3/4
  "Rht-D1b",  NA,    "chr4D", 18781547L,  "C",  "G" # linked block, 4/4
)

# ---- plan, traps, run -------------------------------------------------------
# marker_genome() keeps the FASTA path and its index slots; read_genome_fasta()
# without `seqids` returns the sequence set and silently drops them.  A
# marker_genome with neither `bowtie_index` nor `blast_db` refuses to design
# ("This indexed genome has neither..."), because an unindexed scan of a 14 Gb
# genome is not a specificity answer.  Build the index once; the second run
# reads it.
# One loader for every handle the run needs (ADR 0005/0010): genome_index()
# declares the strategy and its shard manifest, index_build() builds only what
# is missing and returns the value a scan queries.  A second run only verifies
# presence.
#
#   blast   whole-primer specificity, the only strategy that fits a 14.5 Gb
#           genome: bowtie1 refuses it ("more than 2^32-1 characters")
#   fm      read mapper, not a specificity answer for a design scan
#   minimap2 not a specificity strategy at all: it is the homolog engine, and
#           competitive_homologs() resolves its sha-keyed index itself
genome <- marker_genome(GENOME, build = "IWGSCv1.0")
genome$blast_db <- tidymarkers:::index_build(
  genome_index(genome, strategy = "blast", dir = "/root/genomes", threads = 4L)
)

# competitive_homologs() takes one region at a time; a trap set per target
traps <- do.call(rbind, lapply(seq_len(nrow(loci)), function(i) {
  competitive_homologs(
    data.frame(chrom = loci$chrom[i], start = loci$pos[i] - 150L, end = loci$pos[i] + 150L),
    genome,
    method = "minimap2", min_identity = 0.95
  )
}))

plan <- marker_plan(genome) +
  marker_targets(loci) +
  marker_context(haplotypes = haplotypes) +
  marker_traps(traps) +
  marker_tech(schemes = "snp")

run <- marker_solve(plan, flank = 150L, strands = "+", cores = 8L, progress = FALSE)
design <- run$report$marker[[1]]

cat("\n== design\n")
print(design)
cat("\n== checks\n")
print(marker_design_checks(design), n = Inf)
