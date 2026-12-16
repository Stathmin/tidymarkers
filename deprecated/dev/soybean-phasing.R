#!/usr/bin/env Rscript
# Targeted local phasing of the four soybean loci, then a crate that carries
# the phased haplotypes.  The VCF is GmHapMap (1,007 accessions); Beagle 5.5
# phases only lead +/- flank, so the phase is local, not whole-genome.
#
#   Rscript dev/soybean-phasing.R
#
# Prerequisites: dev/soybean-whole-genome.R has built the bowtie index, and the
# GmHapMap VCF is in ~/.cache/tidymarkers/diversity/.

pkgload::load_all(".", quiet = TRUE)
root <- "tests/testthat/fixtures/scenarios"
out <- "/tmp/opencode/soy-phased"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cache <- fs::path(path.expand("~/.cache"), "tidymarkers")
vcf <- fs::path(
  cache, "diversity", "Wm82.gnm2.div.Torkamaneh_Laroche_2019",
  "glyma.Wm82.gnm2.div.Torkamaneh_Laroche_2019.SNPdata.vcf.gz"
)
flank <- 100000L
window <- 10000L

clock <- function(expr) system.time(expr)[["elapsed"]]
peak_rss <- function() {
  line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
  as.numeric(sub("\\D*(\\d+).*", "\\1", line)) / 1024
}

gwas <- utils::read.delim(file.path(root, "j8_soy_real_gwas-loci.tsv"),
  colClasses = "character", check.names = FALSE
)
# The committed slice names the two Gm19 loci Gm19a/Gm19b; the VCF and the
# whole genome name the chromosome Gm19.  Phase and design on source names.
gwas$chrom <- gwas$source_chrom
loci <- gwas[gwas$lead %in% c("TRUE", "true", "1"), , drop = FALSE]
stopifnot(nrow(loci) == 4L)

# One index beside the VCF, measured once instead of inside the first locus.
index_seconds <- clock({
  if (!file.exists(paste0(vcf, ".tbi"))) {
    system2("bcftools", c("index", "-t", "-f", vcf),
      stdout = TRUE, stderr = TRUE
    )
    if (!file.exists(paste0(vcf, ".tbi"))) {
      stop("bcftools could not index ", vcf)
    }
  }
})

phases <- list()
for (i in seq_len(nrow(loci))) {
  lead <- loci[i, , drop = FALSE]
  message("phasing ", lead$locus, " ", lead$chrom, ":", lead$pos)
  phases[[lead$locus]] <- local({
    lead <- lead
    seconds <- clock({
      phase <- marker_phase_locus(
        vcf,
        data.frame(
          chrom = lead$chrom, pos = lead$pos,
          ref = lead$ref, alt = lead$alt
        ),
        flank = flank, window = window, threads = 4L, fallback = TRUE
      )
      phase
    })
    list(result = phase, seconds = seconds)
  })
}

records <- lapply(phases, `[[`, "result")
haplotypes <- dplyr::bind_rows(lapply(records, `[[`, "haplotypes"))
# The crate's haplotype contract admits only alleles that appear in its
# variant table.  Phase the whole window, then keep the candidate rows: the
# lead/tag pair is still phased against each other, which is what the crate
# consumes.  The full window stays in `records` for the phasing report.
variants <- utils::read.delim(file.path(root, "j8_soy_real_variants.tsv"),
  colClasses = "character", check.names = FALSE
)
variants$chrom <- variants$source_chrom
variants_file <- tempfile(fileext = ".tsv")
utils::write.table(variants, variants_file, sep = "\t", quote = FALSE, row.names = FALSE)
key <- function(chrom, pos, ref, alt) {
  paste(chrom, as.integer(pos), toupper(ref), toupper(alt), sep = "\r")
}
wanted <- key(variants$chrom, variants$pos, variants$ref, variants$alt)
haplotypes <- haplotypes[
  key(haplotypes$chrom, haplotypes$pos, haplotypes$ref, haplotypes$alt) %in% wanted,
]
readr::write_csv(haplotypes, file.path(out, "haplotypes.csv"))

phasing <- list(
  method = "targeted_local",
  phaser = "beagle",
  version = BEAGLE_VERSION,
  flank = flank,
  window = window,
  n_loci = length(records),
  loci = lapply(records, `[[`, "phasing"),
  detail = "each locus is phased independently over lead +/- flank; phase outside that slice is not estimated"
)

index <- marker_genome_index(
  "soybean", "Wm82.a2.v1",
  strategy = "bowtie",
  chrom_map = stats::setNames(sprintf("Gm%02d", 1:20), as.character(1:20)),
  threads = 8L
)
genome_index_seconds <- clock(built <- index_build(index))
genome <- index$genome
if (length(built) == 1L && is.character(built)) {
  genome$bowtie_index <- built
  index$genome <- genome
}
crate_dir <- file.path(out, "crate")
unlink(crate_dir, recursive = TRUE)

gwas_file <- tempfile(fileext = ".tsv")
utils::write.table(gwas, gwas_file, sep = "\t", quote = FALSE, row.names = FALSE)
variants <- utils::read.delim(file.path(root, "j8_soy_real_variants.tsv"),
  colClasses = "character", check.names = FALSE
)
variants$chrom <- variants$source_chrom
variants_file <- tempfile(fileext = ".tsv")
utils::write.table(variants, variants_file, sep = "\t", quote = FALSE, row.names = FALSE)
report <- list(
  schema = "tidymarkers/specificity-report@1",
  scope = "whole_genome",
  phasing = list(
    phaser = "beagle", version = BEAGLE_VERSION, method = "targeted_local",
    flank = flank, window = window,
    vcf = basename(vcf),
    vcf_index_seconds = index_seconds,
    per_locus_seconds = vapply(phases, `[[`, numeric(1), "seconds"),
    n_samples = vapply(records, function(x) x$phasing$n_samples %||% 0L, integer(1)),
    haplotypes = vapply(records, function(x) nrow(x$haplotypes), integer(1)),
    fallback = vapply(records, function(x) x$phasing$phaser, character(1))
  ),
  resources = list(r_peak_rss_mb = round(peak_rss(), 1))
)

crate_seconds <- clock(
  marker_locus_crate(
    gwas_file,
    file.path(root, "j8_soy_real_dossier.tsv"),
    genome = genome,
    variants = variants_file,
    haplotypes = file.path(out, "haplotypes.csv"),
    phasing = phasing,
    index = index,
    flank = 1000L,
    tm_range = c(53, 60),
    as_tm_target = 58,
    min_disc = 0.3,
    com_gaps = 10:150,
    created = "2026-11-29T00:00:00Z",
    dir = crate_dir,
    allow_linked_targets = TRUE,
    specificity_scope = "whole_genome",
    specificity_report = report
  )
)
report$crate <- list(seconds = crate_seconds)
record <- jsonlite::fromJSON(file.path(crate_dir, "artefact", "marker-crate.json"))
report$panel <- record$panel[c("targets", "designed", "usable", "verdict", "failures")]
report$patent <- record$patent
report$specificity <- record$specificity
jsonlite::write_json(report, file.path(out, "phasing-report.json"),
  auto_unbox = TRUE, pretty = TRUE, digits = NA
)
# the crate must carry its own measurements, not only link to /tmp
file.copy(file.path(out, "phasing-report.json"),
  file.path(crate_dir, "phasing-report.json"),
  overwrite = TRUE
)
file.copy(file.path(out, "phasing-report.json"),
  file.path(crate_dir, "artefact", "specificity-report.json"),
  overwrite = TRUE
)
claims <- file.path(crate_dir, "artefact", "patent-markers.csv")
if (file.exists(claims)) {
  utils::write.table(
    utils::read.csv(claims, colClasses = "character", check.names = FALSE),
    file.path(out, "claims.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, na = ""
  )
  file.copy(file.path(out, "claims.tsv"), file.path(crate_dir, "claims.tsv"),
    overwrite = TRUE
  )
}
jsonlite::write_json(
  list(
    verdict = record$panel$verdict,
    targets = record$panel$targets,
    designed = record$panel$designed,
    usable = record$panel$usable,
    failures = record$panel$failures,
    patent = record$patent
  ),
  file.path(out, "verdict.json"),
  auto_unbox = TRUE, pretty = TRUE, digits = NA
)
cat(jsonlite::toJSON(report, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
