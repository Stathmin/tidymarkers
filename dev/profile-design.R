#!/usr/bin/env Rscript
# =============================================================================
#  profile-design.R  --  always-on profile of one KASP design on the example
# =============================================================================
#  A short, offline design run measured the same way as dev/rht-system.R:
#  stage timers, counters, lobstr sizes and Rprof at 5 ms.  Its job is to make
#  the design path's cost visible on every run, not to propose a change: the
#  output is the evidence a speed-labelled wave has to cite (dev/check-profile.R).
#
#  Run:  Rscript dev/profile-design.R
# =============================================================================

suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))

OUT_DIR <- file.path("dev", "out")
source(file.path("dev", "profile-record.R"))
prof <- profile_begin("design-kasp")

genome <- profile_stage(prof, "genome", {
  fa <- Biostrings::readDNAStringSet(
    system.file("extdata", "example_region.fa", package = "tidymarkers")
  )
  names(fa) <- sub(" .*$", "", names(fa))
  fa
})
plan <- profile_stage(prof, "plan", {
  target <- tibble::tibble(chrom = "Chr4", pos = 2844L, ref = "T", alt = "C")
  marker_plan(genome) +
    marker_targets(target) +
    marker_context(variants = target) +
    marker_tech(schemes = "kasp")
})
solved <- profile_stage(prof, "solve", suppressWarnings(
  marker_solve(plan, flank = 150L, cores = 1L, progress = FALSE)
))

marker <- solved$report$marker[[1L]]
profile_counter(prof, "genome_screens", 0L)
profile_counter(prof, "blast_calls", 0L)
profile_counter(prof, "unique_primers", length(marker_primers(marker)))
profile_counter(prof, "dropped", sum(!vapply(solved$report$ok, isTRUE, logical(1))))
profile_counter(prof, "cache_hits", attr(solved$cache, "hits") %||% 0L)
profile_size(prof, "genome_handle", genome)
profile_size(prof, "template", solved$plan$genome %||% solved$plan)
profile_size(prof, "design_cache", solved$cache)
profile_end(prof)

cat("\nverdict:", evaluation_verdict(marker), "\n")
cat("arms:", paste(names(marker_primers(marker)), marker_primers(marker), sep = "="), "\n")
cat("profile written under docs/metrics/profile/ and dev/out/profile-latest.txt\n")
