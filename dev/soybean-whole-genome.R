#!/usr/bin/env Rscript
# Whole-genome specificity for the four real soybean loci.
#
# Downloads (or replays from cache) Wm82.a2.v1, builds one bowtie index over
# all 20 chromosomes and runs the crate with real genome coordinates.  The
# crate carries `specificity-report.json` with the measured costs.
#
#   /usr/bin/time -v Rscript dev/soybean-whole-genome.R
#
# Cache: ~/.cache/tidymarkers/genomes/soybean/Wm82.a2.v1 (shared with the
# package).  Run output goes to /tmp/opencode/soy-crate.

pkgload::load_all(".", quiet = TRUE)
root <- "tests/testthat/fixtures/scenarios"
out <- "/tmp/opencode/soy-crate"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

clock <- function(expr) system.time(expr)[["elapsed"]]
peak_rss <- function() {
  line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
  as.numeric(sub("\\D*(\\d+).*", "\\1", line)) / 1024
}
dir_bytes <- function(path) {
  files <- list.files(path, recursive = TRUE, full.names = TRUE)
  sum(file.size(files), na.rm = TRUE)
}

fetch_seconds <- clock(
  fa <- marker_genome_fetch("soybean", "Wm82.a2.v1")
)
source <- marker_genome_source("soybean", "Wm82.a2.v1")
manifest_in <- jsonlite::fromJSON(file.path(dirname(fa), "manifest.json"))
genome_sha <- manifest_in$sha256

# Ensembl deflines are 1..20; the GWAS/dossier use GmNN.
chrom_map <- stats::setNames(sprintf("Gm%02d", 1:20), as.character(1:20))
index <- marker_genome_index(
  "soybean", "Wm82.a2.v1",
  strategy = "bowtie", chrom_map = chrom_map, threads = 8L
)
index_seconds <- clock(built <- index_build(index))
manifest <- index_manifest(index)
genome <- index$genome
# the designer's own specificity check reads the bowtie index from the genome,
# not from the index object; attach the monolithic shard we just built
if (length(built) == 1L && is.character(built)) {
  genome$bowtie_index <- built
  index$genome <- genome
}

# The committed gwas table names the two Gm19 slice contigs Gm19a/Gm19b (the
# crate fixture carries them as separate slices).  On the whole genome both
# loci sit on Gm19, so the design target keeps the locus id but uses the real
# chromosome.  No coordinate offsets are used.
gwas <- utils::read.delim(file.path(root, "j8_soy_real_gwas-loci.tsv"),
  colClasses = "character", check.names = FALSE
)
gwas$chrom <- gwas$source_chrom
gwas_file <- tempfile(fileext = ".tsv")
utils::write.table(gwas, gwas_file, sep = "\t", quote = FALSE, row.names = FALSE)
variants <- utils::read.delim(file.path(root, "j8_soy_real_variants.tsv"),
  colClasses = "character", check.names = FALSE
)
variants$chrom <- variants$source_chrom
variants_file <- tempfile(fileext = ".tsv")
utils::write.table(variants, variants_file, sep = "\t", quote = FALSE, row.names = FALSE)

crate_args <- list(
  gwas = gwas_file,
  dossier = file.path(root, "j8_soy_real_dossier.tsv"),
  variants = variants_file,
  genome = genome,
  index = index,
  flank = 1000L,
  tm_range = c(53, 60),
  as_tm_target = 58,
  min_disc = 0.3,
  com_gaps = 10:150,
  created = "2026-11-29T00:00:00Z",
  allow_linked_targets = TRUE,
  specificity_scope = "whole_genome"
)

# One design pass. The crate is the timed artefact, and its solved object
# supplies the primer set for the separate whole-genome scan measurement.
# A stub report lets the record name the sidecar before the full numbers exist.
final <- file.path(out, "crate")
unlink(final, recursive = TRUE)
stub <- list(
  schema = "tidymarkers/specificity-report@1",
  scope = "whole_genome",
  note = "filled after the design and scan complete"
)
crate_seconds <- clock(
  final_path <- do.call(
    marker_locus_crate,
    c(crate_args, list(dir = final, specificity_report = stub))
  )
)
final_record <- jsonlite::fromJSON(
  file.path(final_path, "marker-crate.json"),
  simplifyVector = FALSE
)
gc(reset = TRUE)

solved <- readRDS(file.path(final, "artefact", "solved.rds"))
targets <- panel_targets(solved)
primers <- unlist(lapply(which(targets$ok), function(i) {
  p <- marker_primers(targets$assay[[i]])
  names(p) <- paste0(targets$target[[i]], "|", names(p))
  p
}))
scan_seconds <- clock(scan <- specificity_of(primers, index))
r_peak_mb <- peak_rss()
# a locus without a designed assay contributes no primer and is not scanned;
# report the loci that actually reached the genome, not every requested target
scanned_targets <- unique(sub("\\|.*$", "", names(primers)))

report <- list(
  schema = "tidymarkers/specificity-report@1",
  scope = "whole_genome",
  genome = list(
    crop = "soybean", build = "Wm82.a2.v1",
    assembly = source$assembly, sha256 = genome_sha,
    chromosomes = length(genome$seqnames),
    bases = sum(genome$lengths),
    fasta_gz_bytes = unname(source$size)
  ),
  fetch = list(seconds = fetch_seconds, from_cache = TRUE),
  index = list(
    strategy = index$strategy, engine = "Rbowtie",
    monolithic = is.null(index$chroms),
    build_seconds = index_seconds,
    shards = nrow(manifest),
    bytes = sum(manifest$bytes, na.rm = TRUE),
    source_sha256 = unique(stats::na.omit(manifest$source_sha256))
  ),
  scans = list(
    loci = length(scanned_targets),
    targets = scanned_targets,
    primers = length(primers),
    seconds = scan_seconds,
    rows = nrow(scan)
  ),
  crate = list(seconds = crate_seconds),
  resources = list(
    r_peak_rss_mb = round(r_peak_mb, 1),
    note = "R process high-water mark; the bowtie-build child is measured by /usr/bin/time outside this file"
  ),
  disk = list(
    cache_bytes = dir_bytes(dirname(fa)),
    cache_path = dirname(fa)
  ),
  panel = final_record$panel[c("targets", "designed", "usable", "verdict", "failures")],
  patent = final_record$patent
)

jsonlite::write_json(report, file.path(final, "artefact", "specificity-report.json"),
  auto_unbox = TRUE, pretty = TRUE, digits = NA
)
file.copy(file.path(final, "artefact", "specificity-report.json"),
  file.path(final, "specificity-report.json"),
  overwrite = TRUE
)
file.copy(file.path(final, "artefact", "specificity-report.json"),
  file.path(out, "specificity-report.json"),
  overwrite = TRUE
)

# the user-facing claim table: one row per designed marker, linked rows marked
claims <- file.path(final, "artefact", "patent-markers.csv")
if (file.exists(claims)) {
  utils::write.table(
    utils::read.csv(claims, colClasses = "character", check.names = FALSE),
    file.path(out, "claims.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, na = ""
  )
  file.copy(file.path(out, "claims.tsv"), file.path(final, "claims.tsv"),
    overwrite = TRUE
  )
}
jsonlite::write_json(
  list(
    verdict = final_record$panel$verdict,
    targets = final_record$panel$targets,
    designed = final_record$panel$designed,
    usable = final_record$panel$usable,
    failures = final_record$panel$failures
  ),
  file.path(out, "verdict.json"),
  auto_unbox = TRUE, pretty = TRUE, digits = NA
)
cat("\n", jsonlite::toJSON(report, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
cat("crate:", final, "\n")
