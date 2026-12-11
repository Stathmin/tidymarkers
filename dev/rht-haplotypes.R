#!/usr/bin/env Rscript
# =============================================================================
#  Run:  Rscript dev/rht-haplotypes.R <allele> [reject|penalise] [inspect|loose]
#  rht-haplotypes.R  --  Rht-B1 / Rht-D1 haplotypes and KASP design on the wheat genome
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
# One allele at a time when the caller names it: `Rscript dev/rht-haplotypes.R Rht-B1e`
all_loci <- loci
want <- commandArgs(trailingOnly = TRUE)
if (length(want) && nzchar(want[[1L]])) {
  if (!want[[1L]] %in% loci$label) {
    stop("unknown allele: ", want[[1L]], " (have ", paste(loci$label, collapse = ", "), ")")
  }
  loci <- loci[loci$label == want[[1L]], , drop = FALSE]
}
# `reject` is the honest default: a trap hit on a homoeolog is a failure, not a
# note.  `penalise` returns the design WITH the hits recorded, which is what the
# figure needs (a marker to draw the trap/avoid rows around).
policy <- if (length(want) >= 2L && nzchar(want[[2L]])) want[[2L]] else "reject"
# `inspect` prints the candidate ladder the designer ranked, not only the winner
INSPECT <- length(want) >= 3L && want[[3L]] == "inspect"
# `loose` restores the old behaviour (screen the leading 3 AS candidates, COM at
# any Tm in its absolute window).  The default is strict, because the ladder
# showed what the loose default costs: the winner carried `gate_tm` as its only
# violated row, and the COM it picked also paired on chr4A/chr4D.
LOOSE <- length(want) >= 3L && want[[3L]] == "loose"
# the figure this script produces, always, when a marker exists
OUT_DIR <- file.path("dev", "out")
OUT_PNG <- file.path(OUT_DIR, paste0(tolower(want[[1L]]), "-traps.png"))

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
# `haplotypes` is the allele set the ALT primer must COVER: the target alone.
# `avoid` is the set it must NOT be confused with, and it is read from the CDS
# allele table rather than typed by hand: every position where another allele
# differs from Rht-B1a inside the design window is one row (ADR 0228).
# dev/rht-allele-cds.R writes that table; `from_snp` is the offset from the
# causal base, so the genome coordinate is snp$pos + from_snp.
haplotypes <- haplotypes[haplotypes$haplotype %in% loci$label, , drop = FALSE]

source("dev/rht-alleles.R") # allele_differences(), the avoid convention
avoid <- allele_differences(ALLELE_TABLE, loci[1L, ], 150L)
cat("avoid rows (allele differences in the window):\n")
print(table(avoid$haplotype))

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
    # BLAST, not minimap2: asm10 found nothing for a 300 bp query, while BLAST
    # reports the 4A (96.6%) and 4D (94.7%) homoeologs — the traps this design
    # needs.  0.90 keeps the D copy, which 0.95 would have dropped.
    method = "blast", min_identity = 0.90
  )
}))

# `avoid` is ADR 0228: an older install has no such argument, and the same
# script must still run against it to compare the two ladders
context <- if ("avoid" %in% names(formals(marker_context))) {
  marker_context(haplotypes = haplotypes, avoid = avoid)
} else {
  marker_context(haplotypes = haplotypes)
}
plan <- marker_plan(genome) +
  marker_targets(loci) +
  context +
  marker_traps(traps) +
  marker_trap_policy(policy) +
  marker_tech(schemes = "snp")

# A genome-wide BLAST query costs ~9 s per primer, so candidates are screened in
# a shortlist.  The default is strict: screen every AS candidate, not the leading
# three, because the ladder's 21-mer carries 1 seed hit against 8 for the winner;
# `loose` restores the old shortlist.
solve_at <- function(com_tm_range = NULL) {
  marker_solve(
    plan,
    # both strands: a minus-strand AS primer reads the other side of the SNP, and
    # on chr4D that side carries a difference 14 bp from the 3' end (the + strand
    # sees none), so the orientations are not interchangeable
    flank = 150L, strands = c("+", "-"), cores = 8L, progress = TRUE,
    specificity_candidates = if (LOOSE) 3L else 12L,
    com_tm_range = com_tm_range
  )
}
run <- solve_at()
design <- run$report$marker[[1]]

# The relative Tm rule is a gate, not a term of the objective: the pair ladder
# relaxes `gate_tm` when every pairing it ranks violates it, so a design can come
# back with a COM two degrees below the AS primer.  The AS Tm is known only after
# the first pass, so when that is the violated row the run asks for COMs at or
# above it and solves once more.
if (!LOOSE && !is.null(design) && "gate_tm" %in% unlist(design$selection$violated)) {
  cand <- design$as_candidates
  hit <- which(
    cand$ref_primer == design$assay$as_ref[[1L]] &
      cand$alt_primer == design$assay$as_alt[[1L]]
  )
  as_tm <- if (length(hit)) cand$tm[[hit[[1L]]]] else NA_real_
  if (is.finite(as_tm)) {
    cat("gate_tm violated: re-solving with COM Tm >=", round(as_tm, 2), "\n")
    run2 <- solve_at(com_tm_range = c(floor(as_tm), 66))
    d2 <- run2$report$marker[[1]]
    if (!is.null(d2) && !("gate_tm" %in% unlist(d2$selection$violated))) {
      run <- run2
      design <- d2
      cat("second pass accepted\n")
    }
  }
}

# the verdict first: a NULL marker is a rejection with a cause, not a crash
cat("\n== attempts\n")
print(as.data.frame(run$attempts)[, c("label", "scheme", "ok", "cause")])

# ---- why this primer and not the neighbour: the ranked ladder -------------
# The design is chosen on 3'-discrimination; genome specificity is a post-hoc
# screen over `specificity_candidates` rows.  So "why not the shifted AS_ref?"
# and "why is the COM Tm below the AS Tm?" are answered by the ladder, not by
# the winner.  `inspect` prints it.
if (INSPECT && !is.null(design)) {
  cand <- design$as_candidates
  cat("\n== AS ladder:", nrow(cand), "candidate(s)\n")
  cat("columns:", paste(names(cand), collapse = ", "), "\n")
  keep <- intersect(
    c(
      "strand", "as_length", "stab_at", "ref_primer", "alt_primer",
      "discrimination", "seed_hits", "tm", "gc", "tmpl_start", "tmpl_end"
    ),
    names(cand)
  )
  ord <- order(-cand$discrimination)
  print(utils::head(cand[ord, keep, drop = FALSE], 12L), row.names = FALSE)
  # the plus-strand ladder in full: an AS primer is anchored at the SNP, so the
  # only freedom is its length (the 5' end), not a shift along the genome
  plus <- cand[cand$strand == "+", keep, drop = FALSE]
  cat("\nplus-strand AS candidates:", nrow(plus), "\n")
  print(plus[order(-plus$discrimination), , drop = FALSE], row.names = FALSE)
  cat(
    "\nchosen AS_ref:", design$assay$as_ref[[1L]],
    "| AS_alt:", design$assay$as_alt[[1L]], "| COM:", design$assay$com[[1L]], "\n"
  )
  first <- function(x) if (is.null(x) || !length(x)) NA_real_ else as.numeric(x[[1L]])
  cat("assay columns:", paste(names(design$assay), collapse = ", "), "\n")
  cat(
    "AS Tm:", round(first(design$assay$tm), 2),
    "| COM Tm:", round(first(design$assay$com_tm), 2), "\n"
  )
  cat("COM Tm window:", paste(round(design$limits$com_tm, 2), collapse = " .. "), "\n")
  cat("AS Tm window:", paste(round(design$limits$as_tm, 2), collapse = " .. "), "\n")
  cat("\nviolated rows on the winner:\n")
  print(design$selection$violated)
  if (!is.null(design$selection$as)) {
    cat("\nviolated rows on the AS stage:\n")
    print(unlist(design$selection$as))
  }
}

if (is.null(design)) {
  cat("\nno marker: see the cause above\n")
} else {
  cat("\n== design\n")
  print(design)
  cat("\n== checks\n")
  print(marker_design_checks(design), n = Inf)
  traps_shown <- design$traps %||% attr(design, "traps")
  if (!is.null(traps_shown) && nrow(traps_shown)) {
    cat("\n== traps drawn\n")
    keep <- intersect(c("homolog_id", "chrom", "identity"), names(as.data.frame(traps_shown)))
    print(as.data.frame(traps_shown)[, keep, drop = FALSE], row.names = FALSE)
  }
  if (!is.null(design$layer_provenance)) {
    cat("\n== layer provenance\n")
    print(as.data.frame(design$layer_provenance), row.names = FALSE)
  }
  # the full assay figure - map, checks column, ideogram and the trap/avoid rows.
  # plot_marker_map() is only the map engine and draws the amplicon alone; the
  # picture this script is for is the `plot()` method.
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  # the trio on disk, so a second assay (or the pair panel) reuses it instead of
  # copying primers out of a log by hand
  # the whole design object, so the second allele is designed without re-running
  # this locus (dev/rht-pair-b1b.R reads it back)
  saveRDS(design, file.path(OUT_DIR, paste0(tolower(want[[1L]]), "-design.rds")))
  utils::write.csv(
    data.frame(
      name = c("AS_ref", "AS_alt", "COM"),
      primer = c(design$assay$as_ref[[1L]], design$assay$as_alt[[1L]], design$assay$com[[1L]]),
      strand = c(design$strand, design$strand, design$assay$strand[[1L]]),
      stringsAsFactors = FALSE
    ),
    file.path(OUT_DIR, paste0(tolower(want[[1L]]), "-primers.csv")),
    row.names = FALSE
  )
  ggplot2::ggsave(OUT_PNG, plot(design, genome = genome), width = 11, height = 9, dpi = 110)
  cat("figure:", OUT_PNG, "\n")
}

# ---- allele panel: does the chosen pair actually tell the alleles apart? ----
# `discrimination` is the efficiency model (ref_on/ref_off vs alt_on/alt_off),
# not a PCR on the alleles.  This runs the real in-silico PCR on one window per
# allele, each built from that allele's own rows, so "discriminates" means a
# product appears on one allele and not on another.  Rht-B1a is the reference
# window (no substitution).
if (!is.null(design)) {
  snp <- loci[1L, ]
  win <- seq.int(snp$pos - 150L, snp$pos + 150L)
  # genome_seq() hands back one sequence (a string for this handle); substr()
  # works on that shape, subseq() does not
  target <- substr(as.character(genome_seq(genome, snp$chrom)), win[[1L]], win[[length(win)]])
  # only alleles at THIS locus: Rht-D1b sits on chr4D and would be built from the
  # 4B window unchanged (a false "amplifies" answer)
  here <- all_loci[all_loci$chrom == snp$chrom, , drop = FALSE]
  allele_seqs <- lapply(setNames(here$label, here$label), function(lab) {
    s <- target
    rows <- here[here$label == lab, , drop = FALSE]
    for (i in seq_len(nrow(rows))) {
      j <- rows$pos[[i]] - win[[1L]] + 1L
      # `s` is one string, so the window is bounded by nchar(), not length()
      if (j >= 1L && j <= nchar(s)) substr(s, j, j) <- rows$alt[[i]]
    }
    s
  })
  # four 301 bp windows, scanned in one pass: in_silico_pcr() takes the sequence
  # set directly, so this never touches the 14.7 Gb FASTA
  # DNAStringSet() in this Biostrings build takes a character vector, not a list
  seqs <- Biostrings::DNAStringSet(unlist(allele_seqs))
  for (arm in c("REF", "ALT")) {
    f <- if (arm == "REF") design$assay$as_ref[[1L]] else design$assay$as_alt[[1L]]
    res <- suppressWarnings(in_silico_pcr(f, design$assay$com[[1L]], seqs))
    # an AS primer on the minus strand is a pattern for the plus strand only after
    # its reverse complement; try that orientation too before saying "no product"
    if (!nrow(res)) {
      f <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(f)))
      res <- suppressWarnings(in_silico_pcr(f, design$assay$com[[1L]], seqs))
    }
    cat(sprintf(
      "%-4s arm: %s\n", arm,
      if (!nrow(res)) {
        "no product on any allele"
      } else {
        paste(sprintf("%s=%dbp", res$chrom, res$width), collapse = ", ")
      }
    ))
  }
}
