#!/usr/bin/env Rscript
# Rebuild the real soybean marker-crate fixture.
#
# Source loci: PMC13610494, Plants 2026, DOI 10.3390/plants15182800, Table 2.
# Population LD/MAF: GmHapMap 1,007 accessions, SoyBase
#   glyma.Wm82.gnm2.div.Torkamaneh_Laroche_2019.SNPdata.vcf.gz.
# Reference sequence: Ensembl Plants glycine_max Glycine_max_v2.1
#   (GCA_000004515.4), the Wm82.a2.v1 coordinate system.
#
# The script refuses to write a slice whose base disagrees with the GmHapMap
# REF allele.  Fixture files are committed; tests never fetch the network.

root <- "tests/testthat/fixtures/scenarios"
genes_file <- file.path(root, "j8_soy_real_genes.tsv")

# chr19 carries two chosen loci; the slices are separate contigs, so the
# local design names carry a letter while `source_chrom` keeps the real one.
loci <- data.frame(
  locus = c("q.VER2.06-1", "q.PH.19-2", "q.NSP.09-1", "q.TSW.19-1"),
  chrom = c("Gm06", "Gm19a", "Gm09", "Gm19b"),
  source_chrom = c("Gm06", "Gm19", "Gm09", "Gm19"),
  ensembl = c(6L, 19L, 9L, 19L),
  pos = c(18429048L, 48204814L, 1699098L, 37069082L),
  ref = c("C", "G", "G", "A"),
  alt = c("T", "A", "A", "G"),
  maf = c(0.108718, 0.357510, 0.293897, 0.384697),
  p = c("5.22e-38", "5.99e-27", "1.29e-6", "3.55e-6"),
  pve = c(5.99, 5.99, 1.45, 18.12),
  tag_pos = c(18428226L, 48204885L, 1702673L, 37061746L),
  tag_ref = c("A", "G", "G", "A"),
  tag_alt = c("C", "T", "T", "G"),
  tag_r2 = c(0.856500, 0.943858, 0.966260, 0.970711),
  tag_maf = c(0.097859, 0.348825, 0.310537, 0.385928),
  start = c(18423000L, 48199500L, 1693000L, 37060500L),
  end = c(18434500L, 48211000L, 1704500L, 37071500L),
  stringsAsFactors = FALSE
)
genes <- utils::read.delim(genes_file, colClasses = "character", check.names = FALSE)
genes$start <- as.integer(genes$start)
genes$end <- as.integer(genes$end)

fetch <- function(chr, start, end) {
  url <- sprintf(
    "https://rest.ensembl.org/sequence/region/glycine_max/%d:%d..%d?content-type=text/plain",
    chr, start, end
  )
  path <- tempfile(fileext = ".txt")
  utils::download.file(url, path, quiet = TRUE, mode = "wb")
  on.exit(unlink(path), add = TRUE)
  paste(readLines(path, warn = FALSE), collapse = "")
}

slice <- function(i) {
  seq <- fetch(loci$ensembl[[i]], loci$start[[i]], loci$end[[i]])
  want <- nchar(seq)
  if (want != loci$end[[i]] - loci$start[[i]] + 1L) {
    stop("short slice for ", loci$locus[[i]])
  }
  base <- function(pos) substr(seq, pos - loci$start[[i]] + 1L, pos - loci$start[[i]] + 1L)
  if (base(loci$pos[[i]]) != loci$ref[[i]]) {
    stop("REF mismatch at ", loci$locus[[i]])
  }
  if (base(loci$tag_pos[[i]]) != loci$tag_ref[[i]]) {
    stop("tag REF mismatch at ", loci$locus[[i]])
  }
  seq
}

seqs <- lapply(seq_len(nrow(loci)), slice)
names(seqs) <- loci$chrom

genome_file <- file.path(root, "j8_soy_real_genome.fa")
con <- file(genome_file, "w")
for (chrom in names(seqs)) {
  writeLines(c(paste0(">", chrom), strwrap(seqs[[chrom]], 60)), con)
}
close(con)

sha <- function(raw) paste(as.character(openssl::sha256(raw)), collapse = "")
sha_seq <- function(x) sha(charToRaw(x))
sha_file <- function(path) sha(readBin(path, "raw", n = file.size(path)))

gwas <- data.frame(
  locus = loci$locus,
  chrom = loci$chrom,
  source_chrom = loci$source_chrom,
  pos = loci$pos,
  ref = loci$ref,
  alt = loci$alt,
  population = "GmHapMap:1007",
  genome_build = "Wm82.a2.v1",
  gwas_run = "PMC13610494",
  p = loci$p,
  maf = loci$maf,
  lead = TRUE,
  stringsAsFactors = FALSE
)
utils::write.table(
  gwas, file.path(root, "j8_soy_real_gwas-loci.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

variants <- rbind(
  data.frame(
    locus = loci$locus, chrom = loci$chrom, source_chrom = loci$source_chrom,
    pos = loci$pos,
    ref = loci$ref, alt = loci$alt, population = "GmHapMap:1007",
    maf = loci$maf, ld_r2 = 1,
    stringsAsFactors = FALSE
  ),
  data.frame(
    locus = loci$locus, chrom = loci$chrom, source_chrom = loci$source_chrom,
    pos = loci$tag_pos,
    ref = loci$tag_ref, alt = loci$tag_alt, population = "GmHapMap:1007",
    maf = loci$tag_maf, ld_r2 = loci$tag_r2,
    stringsAsFactors = FALSE
  )
)
variants <- variants[order(match(variants$locus, loci$locus), variants$pos), ]
utils::write.table(
  variants, file.path(root, "j8_soy_real_variants.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

citation <- paste(
  "Multi-Season Multi-Model GWAS Prioritizes Stable Genomic Loci and",
  "Candidate Genes for Six Agronomic Traits in Soybean Under Conditions",
  "in Southeastern Kazakhstan"
)
dossier <- data.frame(
  locus = genes$locus,
  gene = genes$gene,
  source = "Plants-2026",
  source_version = "PMC13610494",
  retrieved_at = "2026-11-28",
  confidence = 0.90,
  pathway = genes$pathway,
  citation = citation,
  doi = "10.3390/plants15182800",
  stringsAsFactors = FALSE
)
utils::write.table(
  dossier, file.path(root, "j8_soy_real_dossier.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

sources <- rbind(
  data.frame(
    file = "j8_soy_real_genome.fa", role = "genome_slice",
    source = "Ensembl Plants glycine_max", version = "Glycine_max_v2.1",
    url = sprintf(
      "https://rest.ensembl.org/sequence/region/glycine_max/%d:%d..%d",
      loci$ensembl, loci$start, loci$end
    ),
    region = sprintf("Gm%02d:%d-%d", loci$ensembl, loci$start, loci$end),
    sha256 = vapply(seqs, sha_seq, character(1)),
    bytes = nchar(seqs),
    retrieved_at = "2026-11-28",
    note = "REF verified against GmHapMap",
    stringsAsFactors = FALSE
  ),
  data.frame(
    file = "j8_soy_real_gwas-loci.tsv", role = "gwas",
    source = "PMC13610494", version = "Plants-2026",
    url = "https://doi.org/10.3390/plants15182800",
    region = NA_character_, sha256 = sha_file(file.path(root, "j8_soy_real_gwas-loci.tsv")),
    bytes = file.size(file.path(root, "j8_soy_real_gwas-loci.tsv")),
    retrieved_at = "2026-11-28", note = "Table 2",
    stringsAsFactors = FALSE
  ),
  data.frame(
    file = "j8_soy_real_variants.tsv", role = "ld",
    source = "GmHapMap", version = "Torkamaneh_Laroche_2019",
    url = paste0(
      "https://data.soybase.org/Glycine/max/diversity/",
      "Wm82.gnm2.div.Torkamaneh_Laroche_2019/",
      "glyma.Wm82.gnm2.div.Torkamaneh_Laroche_2019.SNPdata.vcf.gz"
    ),
    region = NA_character_, sha256 = sha_file(file.path(root, "j8_soy_real_variants.tsv")),
    bytes = file.size(file.path(root, "j8_soy_real_variants.tsv")),
    retrieved_at = "2026-11-28", note = "pairwise r2 and MAF, 1007 accessions",
    stringsAsFactors = FALSE
  ),
  data.frame(
    file = "j8_soy_real_dossier.tsv", role = "dossier",
    source = "PMC13610494", version = "Plants-2026",
    url = "https://doi.org/10.3390/plants15182800",
    region = NA_character_, sha256 = sha_file(file.path(root, "j8_soy_real_dossier.tsv")),
    bytes = file.size(file.path(root, "j8_soy_real_dossier.tsv")),
    retrieved_at = "2026-11-28", note = "Table S5",
    stringsAsFactors = FALSE
  )
)
utils::write.table(
  sources, file.path(root, "j8_soy_sources.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

message("wrote ", genome_file, " and ", nrow(dossier), " dossier rows")
