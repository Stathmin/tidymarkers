#!/usr/bin/env Rscript
# =============================================================================
#  soy-handoff-accept.R  --  accept the real GWASILIY soybean handoff
# =============================================================================
#  Runs the plan-native acceptance layer on the 81 field loci exported by
#  GWASILIY, using the cached Wm82.a4.v1 FASTA and its cached BLAST+ database
#  under marker_cache_dir().  Nothing is downloaded or refetched; the phased
#  VCF is not read and no bowtie index is used.  Design is sequential per
#  unique position with progress lines and checkpoints; one pooled BLAST+
#  screen runs over the designed primers; every original locus row is appended
#  and flushed to acceptance.csv as it is accepted (gitignored dev/out).
#  Re-running without TIDYMARKERS_SOY_FRESH=1 resumes from the checkpoints.
#
#  Run:
#    TIDYMARKERS_SOY_FRESH=1 Rscript dev/soy-handoff-accept.R
# =============================================================================

pkgload::load_all(".", quiet = TRUE)

clock <- function(expr) system.time(expr)[["elapsed"]]

handoff_dir <- Sys.getenv(
  "TIDYMARKERS_SOY_HANDOFF",
  "/root/development/GWASILIY/results/handoff/marker-crate/run"
)
population_dir <- Sys.getenv(
  "TIDYMARKERS_SOY_POPULATION",
  "/root/development/GWASILIY/data/processed/tidymarkers"
)
out_root <- Sys.getenv("TIDYMARKERS_SOY_OUT", "dev/out/soy-handoff")
if (identical(Sys.getenv("TIDYMARKERS_SOY_FRESH", "0"), "1")) {
  unlink(out_root, recursive = TRUE)
}
fs::dir_create(out_root)

cache_dir <- fs::path(marker_cache_dir(), "gm_v4")
fasta <- fs::path(cache_dir, "GCF_000004515.6_Glycine_max_v4.0_genomic.fna")
report <- fs::path(cache_dir, "assembly_report.txt")
if (!fs::file_exists(fasta) || !fs::file_exists(paste0(fasta, ".fai"))) {
  stop("The Wm82.a4.v1 FASTA is not cached under ", cache_dir, ".")
}
if (!fs::file_exists(report)) {
  stop("The Wm82.a4.v1 assembly report is not cached under ", cache_dir, ".")
}
tab <- utils::read.delim(report, comment.char = "#", header = FALSE, stringsAsFactors = FALSE)
mol <- tab[tab[[2L]] == "assembled-molecule" & grepl("^[0-9]+$", tab[[3L]]), , drop = FALSE]
chrom_map <- stats::setNames(as.character(as.integer(mol[[3L]])), mol[[7L]])

genome <- marker_genome(fasta, chrom_map = chrom_map, build = "Wm82.a4.v1")
index_seconds <- 0
blast_files <- Sys.glob(paste0(fasta, ".n*"))
if (!any(grepl("\\.nsq$", blast_files))) {
  index_seconds <- clock(blast_db <- marker_blast_index(genome))
}
blast_db <- as.character(fasta)
genome <- marker_genome(
  fasta, chrom_map = chrom_map, build = "Wm82.a4.v1",
  blast_db = blast_db
)

created <- Sys.getenv("TIDYMARKERS_SOY_CREATED", "2026-12-16T00:00:00Z")
run_seconds <- clock(
  accepted <- marker_handoff_accept(
    handoff_dir, population_dir, genome,
    out_dir = out_root, created = created, flank = 80L
  )
)

readr::write_csv(
  accepted$shared_positions,
  file.path(out_root, "shared-positions.csv"),
  na = ""
)
if (is.data.frame(accepted$screen$specificity)) {
  readr::write_csv(
    accepted$screen$specificity,
    file.path(out_root, "screen.csv"),
    na = ""
  )
}
if (is.data.frame(accepted$screen$offs)) {
  readr::write_csv(
    accepted$screen$offs,
    file.path(out_root, "off-target.csv"),
    na = ""
  )
}
summary <- list(
  schema = accepted$schema,
  handoff = accepted$handoff,
  population = accepted$population,
  build = accepted$build,
  created = created,
  runtime_seconds = round(run_seconds, 2),
  screen = list(
    engine = accepted$screen$engine,
    counters = accepted$screen$counters,
    groups = accepted$screen$groups
  ),
  index = list(
    engine = accepted$screen$engine,
    database = blast_db,
    bytes = sum(file.size(Sys.glob(paste0(fasta, ".n*"))), na.rm = TRUE),
    build_seconds_if_built = round(index_seconds, 2)
  ),
  policy = accepted$policy,
  counts = utils::modifyList(accepted$counts, list(
    schemes = as.list(accepted$counts$schemes),
    schemes_accepted = as.list(accepted$counts$schemes_accepted)
  )),
  schemes = as.list(accepted$counts$schemes),
  schemes_accepted = as.list(accepted$counts$schemes_accepted),
  traps = list(
    total_copies = accepted$counts$traps_total,
    targets_with_traps = accepted$counts$targets_with_traps,
    trap_hits = accepted$counts$trap_hits,
    trap_rejected = accepted$counts$trap_rejected,
    trap_empty = accepted$counts$trap_empty,
    caches_reused = accepted$counts$trap_caches_reused,
    policy = accepted$policy$trap_policy,
    method = accepted$policy$trap_method,
    min_identity = accepted$policy$trap_min_identity,
    flank = accepted$policy$trap_flank
  ),
  off_target = list(
    exact_sites = accepted$counts$off_target_exact_sites,
    body_sites = accepted$counts$off_target_body_sites,
    seed_sites = accepted$counts$off_target_seed_sites,
    in_silico_products = accepted$counts$in_silico_products,
    tolerant_products = accepted$counts$tolerant_in_silico_products,
    evaluation_warnings = accepted$counts$evaluation_warnings,
    evaluation_blocking_fails = accepted$counts$evaluation_blocking_fails
  ),
  shared_positions = accepted$shared_positions,
  inputs = accepted$inputs,
  checkpoint_dir = accepted$checkpoint_dir,
  outputs = list(
    acceptance = file.path(out_root, "acceptance.csv"),
    shared_positions = file.path(out_root, "shared-positions.csv"),
    screen = file.path(out_root, "screen.csv"),
    off_target = file.path(out_root, "off-target.csv"),
    context_variants = file.path(out_root, "context-variants.csv"),
    haplotype_groups = file.path(out_root, "haplotype-groups.csv"),
    haplotype_group_samples = file.path(out_root, "haplotype-group-samples.csv"),
    summary = file.path(out_root, "summary.json")
  )
)
jsonlite::write_json(
  summary, file.path(out_root, "summary.json"),
  auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA
)

cat("soy handoff acceptance\n")
cat("  loci total: ", accepted$counts$loci_total, "\n", sep = "")
cat("  accepted: ", accepted$counts$loci_accepted,
  " failed: ", accepted$counts$loci_failed,
  " blocked: ", accepted$counts$loci_blocked, "\n", sep = "")
cat("  unique positions: ", accepted$counts$unique_positions,
  " shared positions: ", accepted$counts$shared_positions,
  " targets designed: ", accepted$counts$targets_designed, "\n", sep = "")
cat("  designs run/reused: ", accepted$counts$designs_run,
  "/", accepted$counts$designs_reused,
  " screen engine: ", accepted$counts$screen_engine,
  " genome screens: ", accepted$counts$screen_genome_screens, "\n", sep = "")
cat("  schemes: ", paste0(names(accepted$counts$schemes), "=", accepted$counts$schemes, collapse = ", "), "\n", sep = "")
cat("  traps copies/hits/rejected/empty: ", accepted$counts$traps_total, "/",
  accepted$counts$trap_hits, "/", accepted$counts$trap_rejected, "/",
  accepted$counts$trap_empty, " policy=", accepted$policy$trap_policy, "\n", sep = "")
cat("  off-target exact/body/seed sites: ", accepted$counts$off_target_exact_sites, "/",
  accepted$counts$off_target_body_sites, "/", accepted$counts$off_target_seed_sites,
  " products=", accepted$counts$in_silico_products,
  " tolerant=", accepted$counts$tolerant_in_silico_products, "\n", sep = "")
cat("  context variants/haplotype groups/sample map rows: ",
  nrow(accepted$context_variants), "/", nrow(accepted$haplotype_groups), "/",
  nrow(accepted$haplotype_group_samples), "\n", sep = "")
cat("  runtime seconds: ", round(run_seconds, 2), "\n", sep = "")
cat("  cached BLAST database: ", blast_db, "\n", sep = "")
cat("  outputs: ", out_root, "\n", sep = "")
