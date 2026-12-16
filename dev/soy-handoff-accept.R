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
#  Allowed chemistries can be selected three ways (highest precedence first):
#    --schemes kasp,caps  (or --schemes=kasp,caps)
#    TIDYMARKERS_SOY_SCHEMES=kasp,caps
#    TIDYMARKERS_SOY_CONFIG=/path/config.json  with {"schemes":["kasp","caps"]}
#  Without any of them the script uses the default co-dominant four-chemistry
#  set kasp,caps,arms,hrm.  The selected set goes to marker_handoff_accept()
#  as tech = list(schemes = ..., task = "codominant") and traps =
#  list(policy = "penalise").
#
#  A full run verifies the real handoff input counts before designing (81
#  GWAS rows, 67 unique positions, 12 shared positions, 2 blocked, 81 KASP
#  rows, 732 candidates, 81 dossiers, 686 context rows, 76,428 haplotypes,
#  22,800 sample-map rows).  A smaller fixture is refused unless explicitly
#  marked as a smoke run with --smoke or TIDYMARKERS_SOY_SMOKE=1.
#
#  Run:
#    TIDYMARKERS_SOY_FRESH=1 Rscript dev/soy-handoff-accept.R
#    TIDYMARKERS_SOY_FRESH=1 Rscript dev/soy-handoff-accept.R --schemes kasp,caps
#    TIDYMARKERS_SOY_FRESH=1 \
#      TIDYMARKERS_SOY_SCHEMES=kasp,caps Rscript dev/soy-handoff-accept.R
# =============================================================================

pkgload::load_all(".", quiet = TRUE)

soy_parse_schemes <- function(x, origin) {
  if (is.null(x) || !length(x)) {
    return(NULL)
  }
  out <- trimws(unlist(strsplit(as.character(x), ",", fixed = TRUE)))
  out <- out[nzchar(out)]
  if (!length(out)) {
    stop("The schemes from ", origin, " are empty.")
  }
  unique(out)
}

soy_cli_options <- function(args) {
  out <- list(schemes = NULL, smoke = NULL)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (identical(arg, "--args")) {
      # Rscript may pass the `--args` separator through; ignore it.
    } else if (identical(arg, "--smoke")) {
      out$smoke <- TRUE
    } else if (grepl("^--schemes=", arg)) {
      out$schemes <- sub("^--schemes=", "", arg)
    } else if (identical(arg, "--schemes")) {
      if (i == length(args)) {
        stop("--schemes needs a comma-separated value.")
      }
      i <- i + 1L
      out$schemes <- args[[i]]
    } else {
      stop("Unknown argument: ", arg)
    }
    i <- i + 1L
  }
  out
}

soy_config <- function() {
  path <- Sys.getenv("TIDYMARKERS_SOY_CONFIG", "")
  if (!nzchar(path)) {
    return(NULL)
  }
  if (!fs::file_exists(path)) {
    stop("TIDYMARKERS_SOY_CONFIG does not exist: ", path)
  }
  cfg <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  if (is.list(cfg)) cfg else list()
}

soy_cli <- soy_cli_options(commandArgs(trailingOnly = TRUE))
soy_cfg <- soy_config()
soy_schemes <- soy_parse_schemes(soy_cli$schemes, "command line")
if (is.null(soy_schemes)) {
  env_schemes <- Sys.getenv("TIDYMARKERS_SOY_SCHEMES", "")
  if (nzchar(env_schemes)) {
    soy_schemes <- soy_parse_schemes(env_schemes, "TIDYMARKERS_SOY_SCHEMES")
  }
}
if (is.null(soy_schemes)) {
  soy_schemes <- soy_parse_schemes(soy_cfg$schemes, "TIDYMARKERS_SOY_CONFIG")
}
if (is.null(soy_schemes)) {
  soy_schemes <- c("kasp", "caps", "arms", "hrm")
}
soy_smoke <- if (!is.null(soy_cli$smoke)) {
  isTRUE(soy_cli$smoke)
} else if (nzchar(Sys.getenv("TIDYMARKERS_SOY_SMOKE", ""))) {
  identical(Sys.getenv("TIDYMARKERS_SOY_SMOKE"), "1")
} else {
  isTRUE(soy_cfg$smoke)
}
soy_tech <- list(schemes = soy_schemes, task = "codominant")
soy_traps <- list(policy = "penalise")

soy_verify_inputs <- function(handoff_dir, population_dir, smoke) {
  h <- fs::path(handoff_dir)
  p <- fs::path(population_dir)
  need <- c(
    file.path(h, "marker_crate", "gwas-loci.tsv"),
    file.path(h, "marker_crate", "blocked-loci.tsv"),
    file.path(h, "marker_crate", "candidates.tsv"),
    file.path(h, "exports", "tidymarkers", "kasp-candidates.tsv"),
    file.path(p, "context-snps.tsv"),
    file.path(p, "population-haplotypes.csv"),
    file.path(p, "population-sample-haplotypes.tsv")
  )
  missing <- need[!fs::file_exists(need)]
  if (length(missing)) {
    stop("Missing handoff/population input(s): ", paste(missing, collapse = ", "))
  }
  gwas <- utils::read.delim(
    file.path(h, "marker_crate", "gwas-loci.tsv"),
    stringsAsFactors = FALSE
  )
  keys <- paste(gwas$chrom, gwas$pos, sep = ":")
  tab_keys <- table(keys)
  counts <- list(
    gwas_rows = nrow(gwas),
    unique_positions = length(tab_keys),
    shared_positions = sum(tab_keys > 1L),
    shared_alias_rows = sum(tab_keys[tab_keys > 1L]),
    blocked_rows = nrow(utils::read.delim(
      file.path(h, "marker_crate", "blocked-loci.tsv"),
      stringsAsFactors = FALSE
    )),
    kasp_rows = nrow(utils::read.delim(
      file.path(h, "exports", "tidymarkers", "kasp-candidates.tsv"),
      stringsAsFactors = FALSE
    )),
    candidate_rows = nrow(utils::read.delim(
      file.path(h, "marker_crate", "candidates.tsv"),
      stringsAsFactors = FALSE
    )),
    dossier_files = length(fs::dir_ls(
      file.path(h, "exports", "tidymarkers", "dossiers"),
      glob = "*.json"
    )),
    context_rows = length(readLines(file.path(p, "context-snps.tsv"), warn = FALSE)) - 1L,
    haplotype_rows = length(readLines(file.path(p, "population-haplotypes.csv"), warn = FALSE)) - 1L,
    sample_map_rows = length(readLines(
      file.path(p, "population-sample-haplotypes.tsv"), warn = FALSE
    )) - 1L
  )
  expected <- list(
    gwas_rows = 81L, unique_positions = 67L, shared_positions = 12L,
    shared_alias_rows = 26L, blocked_rows = 2L, kasp_rows = 81L,
    candidate_rows = 732L, dossier_files = 81L, context_rows = 686L,
    haplotype_rows = 76428L, sample_map_rows = 22800L
  )
  if (!smoke) {
    bad <- names(expected)[vapply(names(expected), function(nm) {
      !identical(as.integer(counts[[nm]]), expected[[nm]])
    }, logical(1))]
    if (length(bad)) {
      got <- paste0(
        bad, "=", vapply(bad, function(nm) as.character(counts[[nm]]), character(1)),
        collapse = ", "
      )
      want <- paste0(
        bad, "=", vapply(bad, function(nm) as.character(expected[[nm]]), character(1)),
        collapse = ", "
      )
      stop(
        "Full-run input verification failed; got ", got, " but expected ", want,
        ". This looks like a partial/smoke fixture; pass --smoke or ",
        "TIDYMARKERS_SOY_SMOKE=1 explicitly to run it."
      )
    }
  }
  list(
    mode = if (smoke) "smoke_explicit" else "full_verified",
    counts = counts
  )
}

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
input_verification <- soy_verify_inputs(handoff_dir, population_dir, soy_smoke)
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
    out_dir = out_root, created = created, flank = 80L,
    tech = soy_tech, traps = soy_traps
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
  input_verification = input_verification,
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
cat("  input verification: ", input_verification$mode, "\n", sep = "")
cat("  allowed schemes: ", paste(soy_schemes, collapse = ","), "\n", sep = "")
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
