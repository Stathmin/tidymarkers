# =============================================================================
#  locus_crate_soybean.R  --  the committed soybean fixture for marker_locus_crate
# =============================================================================
#  The crate runs on real soybean loci, but the 946 MB assembly is not in the
#  repository.  This generator extracts one window per locus from the cached
#  Wm82.a4.v1 FASTA (GCF_000004515.6, the same assembly the worked panel uses)
#  and writes it as a committed FASTA whose coordinates are window-relative.
#  The true span is recorded in `provenance.json` beside the FASTA, and the
#  crate copies that block into its own provenance, so a window-relative
#  coordinate is never mistaken for an assembly coordinate.
#
#  Run: Rscript data-raw/locus_crate_soybean.R
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
setwd(root)
suppressMessages(pkgload::load_all(root, quiet = TRUE))

out <- fs::path(root, "inst", "extdata", "locus-crate", "soybean")
fs::dir_create(out)

cache <- fs::path(marker_cache_dir(), "gm_v4")
fasta <- fs::path(cache, "GCF_000004515.6_Glycine_max_v4.0_genomic.fna")
report <- fs::path(cache, "assembly_report.txt")
if (!fs::file_exists(paste0(fasta, ".fai"))) {
  stop("The Wm82.a4.v1 FASTA is not cached under ", cache, ".")
}

# chromosome number -> RefSeq accession, from the NCBI assembly report
tab <- utils::read.delim(report, comment.char = "#", header = FALSE, stringsAsFactors = FALSE)
molecules <- tab[tab[[2L]] == "assembled-molecule" & grepl("^[0-9]+$", tab[[3L]]), , drop = FALSE]
chrom_map <- stats::setNames(as.character(as.integer(molecules[[3L]])), molecules[[7L]])
accession <- function(chrom) names(chrom_map)[match(chrom, unname(chrom_map))]

# the loci: real addresses and alleles from inst/extdata/soybean_worked_panel_assays.csv
# (Wm82.a4.v1, DOI 10.3724/SP.J.1006.2010.00574), one per chromosome
loci <- data.frame(
  locus_id = c("AGP10_branch_chr6_13.30Mb", "AGP9_habit_chr19_44.43Mb"),
  trait = c("branch number", "growth habit"),
  chrom = c("6", "19"),
  pos = c(13303311L, 44432455L),
  ref = c("G", "G"),
  alt = c("A", "C"),
  doi = c("10.3724/SP.J.1006.2010.00574", "10.3724/SP.J.1006.2010.00574"),
  stringsAsFactors = FALSE
)
flank <- 25000L

fa <- Rsamtools::FaFile(fasta)
seqs <- lapply(seq_len(nrow(loci)), function(i) {
  start <- max(1L, loci$pos[[i]] - flank)
  end <- loci$pos[[i]] + flank
  s <- Rsamtools::scanFa(
    fa,
    GenomicRanges::GRanges(
      accession(loci$chrom[[i]]),
      IRanges::IRanges(start = start, end = end)
    )
  )
  as.character(s[[1L]])
})
names(seqs) <- loci$chrom

# the fixture FASTA: window-relative coordinates, name = chromosome number.
# `start` is the assembly coordinate of the first base written: the header and
# `provenance.window.assembly_start` name that base, not the one after it, so a
# window coordinate converts back with `assembly = pos + start - 1`.
lines <- unlist(lapply(seq_along(seqs), function(i) {
  s <- seqs[[i]]
  c(
    paste0(">", names(seqs)[[i]], " window ", loci$pos[[i]] - flank, "-", loci$pos[[i]] + flank),
    vapply(seq(1L, nchar(s), by = 60L), function(j) substr(s, j, min(j + 59L, nchar(s))), character(1L))
  )
}))
path <- fs::path(out, "soybean_windows.fa")
writeLines(lines, path)
message("wrote ", path, " (", sum(nchar(seqs)), " bp)")

# the dossier: Merovingen `gwas-locus-dossier-v1` (ADR-0152), one document per locus
dossier <- function(i) {
  start <- loci$pos[[i]] - flank
  list(
    schema = "gwas-locus-dossier-v1",
    locus = list(
      run_id = "tidymarkers-fixture-20261128",
      set_name = "soybean_worked_panel",
      locus_id = loci$locus_id[[i]],
      trait = loci$trait[[i]],
      index_snp = sprintf("Gm%s:%d", loci$chrom[[i]], loci$pos[[i]]),
      chrom = loci$chrom[[i]],
      bp = flank + 1L,
      genome_build = "GCF_000004515.6#window",
      species_taxid = "3847",
      crop_key = "soybean",
      evidence_ref = paste0("doi:", loci$doi[[i]])
    ),
    candidates = list(),
    annotations = list(),
    pathways = list(),
    associations = list(list(
      locus_id = loci$locus_id[[i]],
      index_snp = sprintf("Gm%s:%d", loci$chrom[[i]], loci$pos[[i]]),
      trait = loci$trait[[i]],
      chrom = loci$chrom[[i]],
      bp = flank + 1L,
      ref = loci$ref[[i]],
      alt = loci$alt[[i]],
      source = "soybean_worked_panel",
      source_version = loci$doi[[i]]
    )),
    citations = list(),
    languages = list(),
    confidence = 0,
    provenance = list(
      run_id = "tidymarkers-fixture-20261128",
      method = "fixture: extracted from GCF_000004515.6 with data-raw/locus_crate_soybean.R",
      source_sha256 = hash_file(fasta),
      window = list(
        chrom = loci$chrom[[i]],
        assembly_start = start,
        assembly_end = loci$pos[[i]] + flank,
        source = basename(fasta)
      ),
      fixture = TRUE
    ),
    gaps = list(
      "coordinates are window-relative; the assembly span is in provenance.window",
      "no population haplotypes are attached: the fixture exercises the contract, not a field population"
    )
  )
}
dossiers <- lapply(seq_len(nrow(loci)), dossier)
names(dossiers) <- paste0(loci$locus_id, ".json")
for (nm in names(dossiers)) {
  writeLines(
    jsonlite::toJSON(dossiers[[nm]], auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA),
    fs::path(out, nm)
  )
}
message("wrote ", length(dossiers), " dossier(s)")
