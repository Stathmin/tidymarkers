#!/usr/bin/env Rscript
# =============================================================================
#  af-cohort-record.R  --  assemble the phase-F differential record
# =============================================================================
#  Reads the artifacts the cohort runs wrote and writes one machine-readable
#  JSON: per cohort, whether it ran, the command, the fields compared and their
#  md5s, the per-system counters, and the profile's dominant stage.  A cohort
#  that did not run is recorded as `not_run` with its reason -- never claimed.
#
#  Run (defaults are the paths phase F used):
#    Rscript dev/af-cohort-record.R
#    AF_B0=/path/to/a15dd231/worktree Rscript dev/af-cohort-record.R
#
#  The inputs are run artifacts, not package objects; the script adds no
#  behaviour the package has to test.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
flag <- function(name, default) {
  i <- match(name, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
root <- normalizePath(".")
af_b0 <- Sys.getenv("AF_B0", "/root/development/.tmp-epic/af-b0")
out_json <- flag("--out", file.path("docs", "metrics", "af-evidence-2026-12-13.json"))
md5s <- function(x) {
  f <- tempfile()
  writeBin(serialize(x, NULL, version = 2), f)
  unname(tools::md5sum(f))
}
same_field <- function(name, a, b) {
  list(name = name, identical = identical(a, b), head = md5s(a), baseline = md5s(b))
}
read_if <- function(path) if (file.exists(path)) readRDS(path) else NULL

record <- list(
  date = format(Sys.Date()),
  head = system2("git", c("rev-parse", "HEAD"), stdout = TRUE),
  baseline = list(
    merged_history = "8a05eaa8",
    post_c = "a15dd231",
    note = "B0 is the pre-A-F merged history; B1 is the post-C tree.  A field that differs only because A-D added or E deleted a symbol is named in expected_changes."
  ),
  cohorts = list(),
  counters = list()
)

# ---- TAIR10 oracle ----------------------------------------------------------
tair_head_path <- flag("--tair-head", file.path("dev", "out", "case-tair10_oracle.rds"))
tair_b0_path <- flag("--tair-base", file.path(af_b0, "dev", "out", "case-tair10_oracle.rds"))
th <- read_if(tair_head_path)
tb <- read_if(tair_b0_path)
if (is.null(th) || is.null(tb)) {
  record$cohorts$tair10_oracle <- list(status = "not_run", reason = "case rds missing")
} else {
  fields <- c("verdicts", "primers", "agreement")
  cmp <- lapply(fields, function(f) same_field(f, th[[f]], tb[[f]]))
  sys_fields <- c(
    "system", "arms", "ref_arm", "com", "shared_com", "allele_matrix",
    "compatibility", "uncovered", "avoid_unread"
  )
  cmp <- c(cmp, lapply(sys_fields, function(f) {
    same_field(paste0("system$", f), th$system[[f]], tb$system[[f]])
  }))
  shared_marker <- intersect(
    names(tb$system$markers[[1L]]), names(th$system$markers[[1L]])
  )
  marker_cmp <- lapply(shared_marker, function(f) {
    same_field(paste0("marker$", f), th$system$markers[[1L]][[f]], tb$system$markers[[1L]][[f]])
  })
  record$cohorts$tair10_oracle <- list(
    status = "compared",
    head_command = "Rscript dev/rht-case-build.R tair10_oracle",
    baseline_command = "AF_B0: Rscript dev/rht-case-build.R tair10_oracle",
    comparison = cmp,
    shared_marker = marker_cmp,
    expected_changes = list(
      "A: thermo primer values carry primer_record names (same numbers)",
      "C: products/off_targets are new fields; markers gain them",
      "D: avoid_mode/avoid_used/layer_screen/avoid_hits/layer_haplotype_hits replace avoid",
      "E: screens$as_bounded and the two cap knobs in chain$options are deleted"
    ),
    primer_trio = unname(unlist(th$system$arms$primer)),
    alt_product_bp = unname(th$system$allele_matrix[[1]][2, 2]),
    screen = th$system$screen
  )
  record$counters$tair10_oracle <- th$system$screen
}

# ---- rht-system -------------------------------------------------------------
rht_head_path <- flag("--rht-head", file.path("dev", "out", "rht-system.rds"))
rht_b0_path <- flag(
  "--rht-base",
  "/root/development/.worktrees/eager-garden/dev/out/rht-system.rds"
)
rh <- read_if(rht_head_path)
rb <- read_if(rht_b0_path)
if (is.null(rh) || is.null(rb)) {
  record$cohorts$rht_system <- list(status = "not_run", reason = "rht-system rds missing")
} else {
  top <- c("system", "arms", "ref_arm", "com", "shared_com", "allele_matrix", "compatibility")
  cmp <- lapply(top, function(f) same_field(f, rh[[f]], rb[[f]]))
  shared <- intersect(names(rb$markers[[1L]]), names(rh$markers[[1L]]))
  marker_cmp <- lapply(shared, function(f) {
    same_field(paste0("marker$", f), rh$markers[[1L]][[f]], rb$markers[[1L]][[f]])
  })
  record$cohorts$rht_system <- list(
    status = "compared",
    head_command = "Rscript dev/rht-system.R kasp,caps",
    baseline_command = "eager-garden at 0ed4d4d8 (C) / clever-squid at 94870040 (pre-A); the two agree on every substantive field",
    comparison = cmp,
    shared_marker = marker_cmp,
    screen = rh$screen,
    expected_changes = list(
      "A: thermo primer values carry primer_record names",
      "C: screen counters and products/off_targets are new",
      "D: avoid fields are the layer readout; E: cap fields are deleted"
    )
  )
  record$counters$rht_system <- rh$screen
}

# ---- KASP 60 ----------------------------------------------------------------
kasp_head <- flag("--kasp-head", "/tmp/opencode/af/kasp60-head.csv")
kasp_b0 <- flag("--kasp-base", "/tmp/opencode/af/kasp60-b0.csv")
kh <- if (file.exists(kasp_head)) utils::read.csv(kasp_head, stringsAsFactors = FALSE) else NULL
kb <- if (file.exists(kasp_b0)) utils::read.csv(kasp_b0, stringsAsFactors = FALSE) else NULL
if (is.null(kh) || is.null(kb)) {
  record$cohorts$kasp60 <- list(status = "not_run", reason = "bench csv missing")
} else {
  key <- function(d) paste(d$chrom, d$pos, d$ref, d$alt, sep = ":")
  kh <- kh[order(key(kh)), ]
  kb <- kb[order(key(kb)), ]
  cols <- intersect(names(kh), names(kb))
  cols <- setdiff(cols, "setting")
  per_col <- lapply(cols, function(f) {
    same_field(f, kh[[f]], kb[[f]])
  })
  names(per_col) <- cols
  record$cohorts$kasp60 <- list(
    status = "compared",
    head_command = "BENCH_SNPS=dev/bench-kasp-success-2026-11-30-cohort.csv BENCH_LOCAL=1 BENCH_ONLY=default Rscript dev/bench-kasp-success.R 60 /tmp/opencode/af/kasp60-head.csv",
    baseline_command = "same command at 8a05eaa8, out=kasp60-b0.csv",
    loci = nrow(kh),
    columns = per_col,
    verdict_table = as.list(table(kh$verdict)),
    band_table = as.list(table(kh$band)),
    primer_identical = all(vapply(
      per_col[c("as_ref", "as_alt", "com")], `[[`, logical(1), "identical"
    ))
  )
}

# ---- Omsk 51 ----------------------------------------------------------------
omsk_glob <- flag("--omsk-glob", "/tmp/opencode/af/omsk/out*.csv")
frozen_path <- flag(
  "--omsk-frozen", file.path("docs", "metrics", "t-pcr-gate-perf-2026-12-08.csv")
)
parts <- Sys.glob(omsk_glob)
oh <- if (length(parts)) {
  do.call(rbind, lapply(parts, function(p) utils::read.csv(p, stringsAsFactors = FALSE)))
} else {
  NULL
}
frozen <- if (file.exists(frozen_path)) {
  utils::read.csv(frozen_path, stringsAsFactors = FALSE)
} else {
  NULL
}
if (is.null(oh) || is.null(frozen)) {
  record$cohorts$omsk51 <- list(
    status = "not_run",
    reason = "the 51-locus genome-screen CSV or the frozen table is missing"
  )
} else {
  m <- merge(
    oh[, c("snp_id", "verdict", "note")],
    frozen[, c("snp_id", "verdict", "note")],
    by = "snp_id", suffixes = c("_head", "_frozen")
  )
  record$cohorts$omsk51 <- list(
    status = if (nrow(m) == 51L) "compared" else "not_run",
    reason = if (nrow(m) == 51L) NA_character_ else "the chunked screens were stopped: the specificity fallback issued blastn against the 14.8 GB wheat database and each locus took ~10 min; only part of the cohort was written and is not claimed",
    head_command = "Rscript dev/omsk-kasp-repro.R /root/development/.tmp-epic/omsk/ASM4025681v2.fa /tmp/opencode/omsk <chunk>.csv /root/development/.tmp-epic/omsk/bowtie/asm <ids>",
    loci_head = nrow(oh),
    loci_frozen = nrow(frozen),
    loci_matched = nrow(m),
    verdict_identical = sum(m$verdict_head == m$verdict_frozen, na.rm = TRUE),
    verdict_table_head = as.list(table(m$verdict_head)),
    verdict_table_frozen = as.list(table(m$verdict_frozen)),
    note_comparable = FALSE,
    note_reason = "the frozen note column was produced by the batch-summary helper deleted in ADR 0233; the plan grammar reports the attempt cause and the marker's trap_note instead.  Verdicts are compared; notes are recorded side by side, not claimed identical.",
    mismatches = m[m$verdict_head != m$verdict_frozen, c("snp_id", "verdict_head", "verdict_frozen")],
    per_locus = m
  )
}

# ---- profile ----------------------------------------------------------------
profile_dir <- flag("--profile", NA_character_)
if (is.na(profile_dir)) {
  latest <- file.path("dev", "out", "profile-latest.txt")
  profile_dir <- if (file.exists(latest)) readLines(latest, warn = FALSE)[[1L]] else NA_character_
}
if (!is.na(profile_dir) && dir.exists(profile_dir)) {
  stages <- utils::read.csv(file.path(profile_dir, "stages.csv"))
  dom <- stages[which.max(stages$share), ]
  record$profile <- list(
    dir = sub(paste0("^", root, "/"), "", profile_dir),
    dominant_stage = dom$stage,
    dominant_share = dom$share,
    stages = stages
  )
} else {
  record$profile <- list(status = "not_run", reason = "no profile artifact")
}

jsonlite::write_json(
  record, out_json,
  auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null"
)
cat("wrote", out_json, "\n")
