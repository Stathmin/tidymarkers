#!/usr/bin/env Rscript
# =============================================================================
#  rht-exact-speed.R  --  measure the Rht system with per-stage candidate counts
# =============================================================================
#  Runs the same inputs as dev/rht-system.R (the four Rht-B1 alleles on wheat)
#  and counts what each design stage actually saw: AS placements graded, AS
#  placements seed-screened, COM candidates enumerated, pairings walked and
#  genome-screened.  A cap that truncates the search shows up here as a smaller
#  count; the exact path must not.  The counters are installed on the loaded
#  namespace with `trace()`, so the package itself is unchanged.
#
#  Run:  Rscript dev/rht-exact-speed.R <label> [--dry]
#
#  `--dry` runs a small in-memory genome (no wheat, no traps) to check the
#  counters; it is not a measurement.
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(tidymarkers)
})

args <- commandArgs(trailingOnly = TRUE)
dry <- "--dry" %in% args
label <- setdiff(args, "--dry")
label <- if (length(label)) label[[1L]] else "run"
OUT_DIR <- file.path("dev", "out")

ctr <- new.env(parent = emptyenv())
ctr$as_designs <- 0L
ctr$as_placed <- 0L
ctr$as_generated <- 0L
ctr$seed_screened <- 0L
ctr$com_calls <- 0L
ctr$com_candidates <- 0L
ctr$pcr_pool_calls <- 0L
ctr$pcr_pairs <- 0L
ctr$pattern_calls <- 0L
ctr$patterns <- 0L
ctr$in_pick <- FALSE
.GlobalEnv$ctr <- ctr

ns <- asNamespace("tidymarkers")
trace("marker_pick_as",
  tracer = quote({
    .GlobalEnv$ctr$as_designs <- .GlobalEnv$ctr$as_designs + 1L
    .GlobalEnv$ctr$as_placed <- .GlobalEnv$ctr$as_placed + nrow(as_cand)
    .GlobalEnv$ctr$in_pick <- TRUE
  }),
  exit = quote({
    .GlobalEnv$ctr$in_pick <- FALSE
  }),
  where = ns, print = FALSE
)
trace("design_as_primers",
  exit = quote({
    .GlobalEnv$ctr$as_generated <- .GlobalEnv$ctr$as_generated + nrow(returnValue())
  }),
  where = ns, print = FALSE
)
trace("specificity_seed",
  tracer = quote({
    if (isTRUE(.GlobalEnv$ctr$in_pick)) {
      .GlobalEnv$ctr$seed_screened <- .GlobalEnv$ctr$seed_screened + length(primers)
    }
  }),
  where = ns, print = FALSE
)
trace("design_common_primers",
  exit = quote({
    .GlobalEnv$ctr$com_calls <- .GlobalEnv$ctr$com_calls + 1L
    .GlobalEnv$ctr$com_candidates <- .GlobalEnv$ctr$com_candidates + nrow(returnValue())
  }),
  where = ns, print = FALSE
)
trace("in_silico_pcr_pool",
  tracer = quote({
    .GlobalEnv$ctr$pcr_pool_calls <- .GlobalEnv$ctr$pcr_pool_calls + 1L
    .GlobalEnv$ctr$pcr_pairs <- .GlobalEnv$ctr$pcr_pairs + length(pairs)
  }),
  where = ns, print = FALSE
)
trace("pattern_hits_batch",
  tracer = quote({
    .GlobalEnv$ctr$pattern_calls <- .GlobalEnv$ctr$pattern_calls + 1L
    .GlobalEnv$ctr$patterns <- .GlobalEnv$ctr$patterns + length(patterns)
  }),
  where = ns, print = FALSE
)

if (dry) {
  set.seed(2L)
  W <- paste(sample(c("A", "C", "G", "T"), 3000L, TRUE), collapse = "")
  alleles <- data.frame(
    allele = c("ref", "alt1", "alt2"),
    chrom = "Chr1",
    pos = c(1500L, 1500L, 1700L),
    ref = c(substr(W, 1500L, 1500L), substr(W, 1500L, 1500L), substr(W, 1700L, 1700L)),
    alt = c(substr(W, 1500L, 1500L), "A", "A"),
    role = c("ref", "alt", "alt"),
    stringsAsFactors = FALSE
  )
  alleles$alt[2L] <- setdiff(c("A", "C", "G", "T"), alleles$ref[1L])[1L]
  alleles$alt[3L] <- setdiff(c("A", "C", "G", "T"), alleles$ref[3L])[1L]
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  ctx <- marker_plan(genome)
  target_schemes <- c("kasp", "caps")
} else {
  GENOME <- "/root/genomes/iwgsc_v1.0.fna"
  REGION <- data.frame(chrom = "chr4B", start = 30860000L, end = 30863000L)
  alleles <- data.frame(
    allele = c("Rht-B1a", "Rht-B1b", "Rht-B1e", "Rht-B1p"),
    chrom = "chr4B",
    pos = c(30861562L, 30861571L, 30861562L, 30861559L),
    ref = c("A", "C", "A", "C"),
    alt = c("A", "T", "T", "T"),
    role = c("ref", "alt", "alt", "alt"),
    stringsAsFactors = FALSE
  )
  haplotypes <- data.frame(
    haplotype = alleles$allele, freq = NA_real_, chrom = alleles$chrom,
    pos = alleles$pos, ref = alleles$ref, alt = alleles$alt,
    stringsAsFactors = FALSE
  )
  genome <- marker_genome(GENOME, build = "IWGSCv1.0")
  genome$blast_db <- tidymarkers:::index_build(
    tidymarkers:::genome_index(genome, strategy = "blast", dir = "/root/genomes", threads = 4L)
  )
  traps <- competitive_homologs(REGION, genome, method = "blast", min_identity = 0.90)
  ctx <- marker_plan(genome, region = REGION) +
    marker_context(haplotypes = haplotypes) +
    marker_tech(schemes = c("kasp", "caps"), task = "codominant") +
    marker_traps(traps) +
    marker_trap_policy("penalise")
  target_schemes <- c("kasp", "caps")
}

timing <- system.time({
  sol <- design_system(alleles, context = ctx, flank = 150L, cores = 8L, progress = dry)
})

markers <- sol$markers
saturated <- unique(unlist(lapply(markers, function(m) {
  sat <- m$chain$options$saturated
  if (is.null(sat)) character(0) else sat
})))
if (is.null(saturated)) saturated <- character(0)

row <- data.frame(
  label = label,
  dry = dry,
  schemes = paste(target_schemes, collapse = ","),
  wall_seconds = unname(timing[["elapsed"]]),
  as_designs = ctr$as_designs,
  as_generated = ctr$as_generated,
  as_placed = ctr$as_placed,
  as_seed_screened = ctr$seed_screened,
  com_calls = ctr$com_calls,
  com_candidates = ctr$com_candidates,
  pcr_pool_calls = ctr$pcr_pool_calls,
  pcr_pairs = ctr$pcr_pairs,
  pattern_calls = ctr$pattern_calls,
  patterns = ctr$patterns,
  uncovered = length(sol$uncovered),
  saturated = paste(saturated, collapse = " | "),
  stringsAsFactors = FALSE
)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
out <- file.path(OUT_DIR, paste0("exact-speed-", label, ".csv"))
utils::write.csv(row, out, row.names = FALSE)
print(row)
cat("written:", out, "\n")
