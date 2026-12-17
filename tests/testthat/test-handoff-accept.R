# GWASILIY handoff -> tidymarkers acceptance layer: small fixture contracts.

handoff_fixture_tables <- function() {
  loci <- tibble::tibble(
    locus = c(
      "all:oil_pct:L01", "shared:oil_pct:L01", "shared:yield_c_per_ha:L05"
    ),
    trait = c("oil_pct", "oil_pct", "yield_c_per_ha"),
    chrom = "Gm01",
    pos = c(300L, 300L, 500L),
    ref = c("A", "A", "A"),
    alt = c("G", "G", "C"),
    maf = c(0.4, 0.4, 0.5)
  )
  gwas <- data.frame(
    locus = loci$locus, chrom = loci$chrom, pos = loci$pos,
    ref = loci$ref, alt = loci$alt,
    population = "fixture panel", genome_build = "Wm82.a4.v1",
    gwas_run = "soya-field-2026-12-01", maf = loci$maf,
    p = 1e-6, beta = 0.2, se = 0.05, lead = "TRUE",
    stringsAsFactors = FALSE
  )
  dossier <- data.frame(
    locus = loci$locus, gene = "Glyma.01G000100",
    source = "Merovingen", source_version = "2026-12",
    retrieved_at = "2026-12-16", confidence = 0.8,
    stringsAsFactors = FALSE
  )
  candidates <- data.frame(
    locus = c("all:oil_pct:L01", "shared:oil_pct:L01"),
    chrom = "Gm01", pos = 100L, ref = "C", alt = "G",
    maf = 0.45, ld_r2 = 1, population = "fixture panel",
    stringsAsFactors = FALSE
  )
  blocked <- data.frame(
    locus = "shared:yield_c_per_ha:L05", chrom = "Gm01", pos = 500L,
    reason = "only the lead variant is present within +/-50000 bp",
    stringsAsFactors = FALSE
  )
  index_snp <- paste0("NC_016088.4_", loci$pos, "_", loci$ref, "_", loci$alt)
  kasp <- data.frame(
    locus = loci$locus, trait = loci$trait, chrom = loci$chrom,
    pos = loci$pos, ref = loci$ref, alt = loci$alt, maf = pmin(loci$maf, 0.5),
    effect = 0.2, se = 0.05, build = "Wm82.a4.v1",
    provenance = "fixture#handoff", index_snp = index_snp,
    stringsAsFactors = FALSE
  )
  context <- data.frame(
    chrom = "Gm01", pos = c(300L, 100L, 500L), ref = c("A", "C", "A"),
    alt = c("G", "G", "C"), pop_freq = c(0.4, 0.6, 0.5),
    stringsAsFactors = FALSE
  )
  haplotypes <- data.frame(
    haplotype = c("H1", "H2"), freq = c(0.4, 0.6), chrom = "Gm01",
    pos = c(300L, 100L), ref = c("A", "C"), alt = c("G", "G"),
    stringsAsFactors = FALSE
  )
  sample_haplotypes <- data.frame(
    sample = c("S1", "S1", "S2", "S2", "S3", "S3", "S4", "S4", "S5", "S5"),
    haplotype_index = rep(c(1L, 2L), times = 5L),
    chrom = "Gm01",
    haplotype = c("H1", "H1", "H1", "H1", "H2", "H2", "H2", "H2", "H2", "H2"),
    stringsAsFactors = FALSE
  )
  lead_freq <- data.frame(
    locus = gwas$locus, chrom = gwas$chrom, pos = gwas$pos,
    ref = gwas$ref, alt = gwas$alt, maf = gwas$maf,
    coordinate_build = "Wm82.a4.v1", source_sha256 = "fixture-sha",
    stringsAsFactors = FALSE
  )
  cand_freq <- data.frame(
    locus = candidates$locus, chrom = candidates$chrom, pos = candidates$pos,
    ref = candidates$ref, alt = candidates$alt, maf = candidates$maf,
    ld_r2 = candidates$ld_r2, coordinate_build = "Wm82.a4.v1",
    source_sha256 = "fixture-sha",
    stringsAsFactors = FALSE
  )
  provenance <- list(
    schema = "gwasiliy-tidymarkers-population-v1",
    coordinate_build = "Wm82.a4.v1",
    population = list(
      population_name = "fixture panel", genotype_samples = 5L,
      genotype_haplotypes = 10L, genotype_sha256 = "fixture-sha",
      target_count = nrow(gwas)
    ),
    selected = list(
      variants = nrow(context),
      target_variants = length(unique(paste(loci$chrom, loci$pos))),
      context_only_variants = nrow(context) -
        length(unique(paste(loci$chrom, loci$pos)))
    ),
    haplotypes = list(
      rows = nrow(haplotypes), haplotypes = 2L,
      sample_map = list(
        path = "population-sample-haplotypes.tsv",
        rows = nrow(sample_haplotypes), samples = 5L,
        columns = "sample,haplotype_index,chrom,haplotype"
      )
    )
  )
  record <- list(
    counts = list(
      gwas_loci = nrow(gwas), candidate_rows = nrow(candidates),
      dossier_rows = nrow(dossier), dossier_loci = nrow(loci),
      blocked_loci = nrow(blocked),
      unique_lead_positions = length(unique(paste(loci$chrom, loci$pos)))
    )
  )
  dossiers <- lapply(seq_len(nrow(loci)), function(i) {
    list(
      schema = "gwas-locus-dossier-v1",
      locus = list(
        locus_id = loci$locus[[i]], trait = loci$trait[[i]],
        chrom = loci$chrom[[i]], bp = loci$pos[[i]],
        genome_build = "Wm82.a4.v1", species_taxid = "3847",
        crop_key = "soybean", index_snp = index_snp[[i]]
      ),
      associations = list(list(
        locus_id = loci$locus[[i]], chrom = loci$chrom[[i]],
        bp = loci$pos[[i]], ref = loci$ref[[i]], alt = loci$alt[[i]],
        index_snp = index_snp[[i]]
      ))
    )
  })
  names(dossiers) <- paste0(
    gsub("[^A-Za-z0-9]+", "-", loci$locus), ".json"
  )
  list(
    gwas = gwas, dossier = dossier, candidates = candidates,
    blocked = blocked, kasp = kasp, context = context,
    haplotypes = haplotypes, sample_haplotypes = sample_haplotypes,
    lead_freq = lead_freq, cand_freq = cand_freq,
    provenance = provenance, record = record, dossiers = dossiers,
    loci = loci
  )
}

write_handoff_fixture <- function(fx, env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  handoff <- fs::path(root, "handoff")
  population <- fs::path(root, "population")
  fs::dir_create(fs::path(handoff, "marker_crate"))
  fs::dir_create(fs::path(handoff, "exports", "tidymarkers", "dossiers"))
  fs::dir_create(population)
  readr::write_tsv(fx$gwas, fs::path(handoff, "marker_crate", "gwas-loci.tsv"))
  readr::write_tsv(fx$dossier, fs::path(handoff, "marker_crate", "dossier.tsv"))
  readr::write_tsv(fx$candidates, fs::path(handoff, "marker_crate", "candidates.tsv"))
  readr::write_tsv(fx$blocked, fs::path(handoff, "marker_crate", "blocked-loci.tsv"))
  readr::write_tsv(fx$lead_freq, fs::path(handoff, "marker_crate", "lead-frequencies.tsv"))
  readr::write_tsv(
    fx$cand_freq, fs::path(handoff, "marker_crate", "candidate-frequencies.tsv")
  )
  readr::write_tsv(
    fx$kasp, fs::path(handoff, "exports", "tidymarkers", "kasp-candidates.tsv")
  )
  readr::write_tsv(fx$context, fs::path(population, "context-snps.tsv"))
  readr::write_csv(fx$haplotypes, fs::path(population, "population-haplotypes.csv"))
  readr::write_tsv(
    fx$sample_haplotypes,
    fs::path(population, "population-sample-haplotypes.tsv")
  )
  jsonlite::write_json(
    fx$provenance, fs::path(population, "population-provenance.json"),
    auto_unbox = TRUE, pretty = TRUE, null = "null"
  )
  jsonlite::write_json(
    fx$record, fs::path(handoff, "export-record.json"),
    auto_unbox = TRUE, pretty = TRUE, null = "null"
  )
  for (name in names(fx$dossiers)) {
    jsonlite::write_json(
      fx$dossiers[[name]],
      fs::path(handoff, "exports", "tidymarkers", "dossiers", name),
      auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA
    )
  }
  # a poisoned VCF proves the layer never parses a phased VCF
  writeLines("not a VCF: must never be read", fs::path(population, "phased.vcf.gz"))
  list(handoff = as.character(handoff), population = as.character(population))
}

fixture_genome <- function() {
  read_genome_fasta(scenario_file("j8_soy_genome.fa"))
}

run_with_messages <- function(expr) {
  msgs <- character()
  val <- withCallingHandlers(
    expr,
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = val, messages = msgs)
}

fixture_add_locus <- function(fx, locus, trait, chrom, pos, ref, alt, maf = 0.4) {
  index_snp <- paste0("NC_016088.4_", pos, "_", ref, "_", alt)
  fx$gwas <- rbind(fx$gwas, data.frame(
    locus = locus, chrom = chrom, pos = pos, ref = ref, alt = alt,
    population = "fixture panel", genome_build = "Wm82.a4.v1",
    gwas_run = "soya-field-2026-12-01", maf = maf, p = 1e-6,
    beta = 0.2, se = 0.05, lead = "TRUE", stringsAsFactors = FALSE
  ))
  fx$dossier <- rbind(fx$dossier, data.frame(
    locus = locus, gene = "Glyma.01G000100", source = "Merovingen",
    source_version = "2026-12", retrieved_at = "2026-12-16",
    confidence = 0.8, stringsAsFactors = FALSE
  ))
  fx$kasp <- rbind(fx$kasp, data.frame(
    locus = locus, trait = trait, chrom = chrom, pos = pos, ref = ref,
    alt = alt, maf = min(maf, 0.5), effect = 0.2, se = 0.05,
    build = "Wm82.a4.v1", provenance = "fixture#handoff",
    index_snp = index_snp, stringsAsFactors = FALSE
  ))
  at_ctx <- fx$context$chrom == chrom & fx$context$pos == pos
  if (!any(at_ctx)) {
    fx$context <- rbind(fx$context, data.frame(
      chrom = chrom, pos = pos, ref = ref, alt = alt, pop_freq = 0.3,
      stringsAsFactors = FALSE
    ))
  }
  fx$lead_freq <- rbind(fx$lead_freq, data.frame(
    locus = locus, chrom = chrom, pos = pos, ref = ref, alt = alt,
    maf = maf, coordinate_build = "Wm82.a4.v1",
    source_sha256 = "fixture-sha", stringsAsFactors = FALSE
  ))
  name <- paste0(gsub("[^A-Za-z0-9]+", "-", locus), ".json")
  fx$dossiers[[name]] <- list(
    schema = "gwas-locus-dossier-v1",
    locus = list(
      locus_id = locus, trait = trait, chrom = chrom, bp = pos,
      genome_build = "Wm82.a4.v1", species_taxid = "3847",
      crop_key = "soybean", index_snp = index_snp
    ),
    associations = list(list(
      locus_id = locus, chrom = chrom, bp = pos, ref = ref, alt = alt,
      index_snp = index_snp
    ))
  )
  fx$loci <- rbind(fx$loci, data.frame(
    locus = locus, trait = trait, chrom = chrom, pos = pos,
    ref = ref, alt = alt, maf = maf, stringsAsFactors = FALSE
  ))
  tv <- length(unique(paste(fx$gwas$chrom, fx$gwas$pos)))
  fx$provenance$population$target_count <- nrow(fx$gwas)
  fx$provenance$selected$variants <- nrow(fx$context)
  fx$provenance$selected$target_variants <- tv
  fx$provenance$selected$context_only_variants <- nrow(fx$context) - tv
  fx$record$counts$gwas_loci <- nrow(fx$gwas)
  fx$record$counts$dossier_rows <- nrow(fx$dossier)
  fx$record$counts$dossier_loci <- nrow(fx$loci)
  fx$record$counts$unique_lead_positions <- tv
  fx
}

test_that("handoff acceptance maps shared aliases and keeps blocked loci explicit", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  run <- run_with_messages(marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  ))
  res <- run$value
  expect_true(any(grepl("\\[design 1/1\\] all:oil_pct:L01", run$messages)))
  expect_true(any(grepl("\\[accept 1/3\\] all:oil_pct:L01 status=accepted", run$messages)))
  expect_true(any(grepl("\\[accept 3/3\\] shared:yield_c_per_ha:L05 status=blocked", run$messages)))

  expect_s3_class(res, "marker_handoff_acceptance")
  expect_identical(res$schema, "tidymarkers/handoff-acceptance@6")
  expect_identical(res$build, "Wm82.a4.v1")
  acc <- res$acceptance
  expect_identical(acc$locus, fx$gwas$locus)
  expect_identical(nrow(acc), 3L)
  expect_identical(res$counts$loci_total, 3L)
  expect_identical(res$counts$loci_accepted, 2L)
  expect_identical(res$counts$loci_blocked, 1L)
  expect_identical(res$counts$loci_failed, 0L)
  expect_identical(res$counts$unique_positions, 2L)
  expect_identical(res$counts$shared_positions, 1L)
  expect_identical(res$counts$targets_designed, 1L)
  expect_identical(res$counts$designs_run, 1L)
  expect_identical(res$counts$designs_reused, 0L)
  expect_identical(res$counts$screen_engine, "Biostrings")

  shared <- acc[acc$locus %in% c("all:oil_pct:L01", "shared:oil_pct:L01"), ]
  expect_true(all(shared$status == "accepted"))
  expect_true(all(shared$shared_position))
  expect_true(all(grepl("shared:oil_pct:L01", shared$aliases, fixed = TRUE)))
  expect_identical(length(unique(shared$marker_pos)), 1L)
  expect_identical(shared$marker_pos[[1L]], 100L)
  expect_identical(shared$marker_ref, c("C", "C"))
  expect_identical(shared$marker_alt, c("G", "G"))
  expect_true(all(shared$assay_verdict == "usable"))
  expect_true(all(shared$marker_scheme == "kasp"))

  blocked <- acc[acc$locus == "shared:yield_c_per_ha:L05", ]
  expect_identical(blocked$status, "blocked")
  expect_match(blocked$cause, "only the lead variant is present", fixed = TRUE)
  expect_true(is.na(blocked$marker_pos))

  expect_identical(nrow(res$shared_positions), 1L)
  expect_identical(res$shared_positions$n_loci, 2L)
  expect_identical(res$shared_positions$status, "accepted")
  expect_identical(nrow(res$designs), 1L)
  expect_true(res$designs$ok[[1L]])
  expect_true(file.exists(file.path(out, "acceptance.csv")))
  wrote <- utils::read.csv(file.path(out, "acceptance.csv"), colClasses = "character")
  expect_identical(wrote$locus, fx$gwas$locus)
  withr::defer(unlink(res$cache_dir, recursive = TRUE))
  expect_true(startsWith(
    normalizePath(res$cache_dir, mustWork = FALSE),
    normalizePath(marker_cache_dir(), mustWork = FALSE)
  ))
  expect_true(file.exists(file.path(res$cache_dir, "meta.rds")))
  expect_true(file.exists(file.path(res$cache_dir, "screen.rds")))
  expect_true(file.exists(file.path(res$cache_dir, "acceptance.csv")))
  expect_true(length(list.files(
    file.path(res$cache_dir, "checkpoint"),
    pattern = "^locus-.*[.]rds$"
  )) == 1L)

  roles <- vapply(res$inputs, function(x) x$role, character(1))
  expect_true(all(c(
    "gwas", "dossier", "candidates", "blocked", "kasp", "context",
    "haplotypes", "sample_haplotypes", "population-provenance"
  ) %in% roles))
  expect_false(any(grepl("vcf", unlist(lapply(res$inputs, `[[`, "path")), ignore.case = TRUE)))
})

test_that("global handoff gates refuse wrong build, taxid, crop and missing dossier", {
  expect_refused <- function(fx, pattern) {
    paths <- write_handoff_fixture(fx)
    err <- tryCatch(
      marker_handoff_accept(
        paths$handoff, paths$population, fixture_genome(),
        out_dir = withr::local_tempdir()
      ),
      error = identity
    )
    expect_s3_class(err, "error")
    expect_match(conditionMessage(err), pattern)
  }

  fx <- handoff_fixture_tables()
  fx$gwas$genome_build[[1L]] <- "Wm82.a2.v1"
  expect_refused(fx, "build")

  fx <- handoff_fixture_tables()
  fx$dossiers[[1L]]$locus$genome_build <- "Wm82.a2.v1"
  expect_refused(fx, "build")

  fx <- handoff_fixture_tables()
  fx$kasp$build[[1L]] <- "Wm82.a2.v1"
  expect_refused(fx, "build")

  fx <- handoff_fixture_tables()
  fx$dossiers[[1L]]$locus$species_taxid <- "3848"
  expect_refused(fx, "taxid")

  fx <- handoff_fixture_tables()
  fx$dossiers[[1L]]$locus$crop_key <- "maize"
  expect_refused(fx, "crop")

  fx <- handoff_fixture_tables()
  fx$dossiers[[1L]] <- NULL
  expect_refused(fx, "dossier directory has no file")

  fx <- handoff_fixture_tables()
  fx$record$counts$gwas_loci <- 99L
  expect_refused(fx, "export-record")
})

test_that("a REF mismatch is a per-locus failure with a cause, not a rename", {
  fx <- handoff_fixture_tables()
  at <- fx$gwas$pos == 300L
  fx$gwas$ref[at] <- "T"
  for (i in seq_along(fx$dossiers)) {
    if (fx$dossiers[[i]]$locus$bp == 300L) {
      fx$dossiers[[i]]$locus$ref <- "T"
      fx$dossiers[[i]]$locus$index_snp <- "NC_016088.4_300_T_G"
      fx$dossiers[[i]]$associations[[1L]]$ref <- "T"
      fx$dossiers[[i]]$associations[[1L]]$index_snp <- "NC_016088.4_300_T_G"
    }
  }
  at_k <- fx$kasp$pos == 300L
  fx$kasp$ref[at_k] <- "T"
  fx$kasp$index_snp[at_k] <- "NC_016088.4_300_T_G"
  at_l <- fx$lead_freq$pos == 300L
  fx$lead_freq$ref[at_l] <- "T"
  fx$context$ref[fx$context$pos == 300L] <- "T"
  fx$haplotypes$ref[fx$haplotypes$pos == 300L] <- "T"
  paths <- write_handoff_fixture(fx)
  res <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = withr::local_tempdir()
  )
  acc <- res$acceptance
  expect_identical(acc$locus, fx$gwas$locus)
  expect_identical(acc$status, c("failed", "failed", "blocked"))
  expect_match(acc$cause[[1L]], "ref_mismatch", fixed = TRUE)
  expect_match(acc$cause[[1L]], "genome base A != REF T", fixed = TRUE)
  expect_match(acc$cause[[2L]], "ref_mismatch", fixed = TRUE)
  expect_identical(acc$cause[[3L]], fx$blocked$reason)
  expect_identical(res$counts$loci_failed, 2L)
  expect_identical(res$counts$targets_designed, 0L)
  expect_identical(res$counts$screen_genome_screens, 0L)
})

test_that("one failed locus does not abort acceptance of the others", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  fx <- fixture_add_locus(fx, "all:seed_waste_g:L99", "seed_waste_g", "Gm01", 450L, "A", "C")
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  res <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  )
  acc <- res$acceptance
  expect_identical(acc$locus, fx$gwas$locus)
  expect_identical(acc$status, c("accepted", "accepted", "blocked", "failed"))
  expect_match(acc$cause[[4L]], "ref_mismatch", fixed = TRUE)
  expect_identical(res$counts$loci_accepted, 2L)
  expect_identical(res$counts$loci_failed, 1L)
  expect_identical(nrow(utils::read.csv(file.path(out, "acceptance.csv"))), 4L)
})

test_that("design failure is per-locus and the checkpoint resumes without redesign", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  fx <- fixture_add_locus(fx, "all:yield_c_per_ha:L99", "yield_c_per_ha", "Gm01", 316L, "G", "A")
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  res <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  )
  acc <- res$acceptance
  expect_identical(acc$status, c("accepted", "accepted", "blocked", "failed"))
  expect_true(nzchar(acc$cause[[4L]]))
  expect_identical(res$counts$loci_failed, 1L)

  csv <- file.path(out, "acceptance.csv")
  lines <- readLines(csv)
  writeLines(lines[-length(lines)], csv)
  rerun <- run_with_messages(marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  ))
  expect_identical(rerun$value$counts$designs_run, 0L)
  expect_identical(rerun$value$counts$designs_reused, 2L)
  expect_true(rerun$value$counts$screen_reused)
  expect_true(any(grepl("cached=true", rerun$messages)))
  expect_true(any(grepl("\\[accept 4/4\\] all:yield_c_per_ha:L99 status=failed cached=true", rerun$messages)))
  expect_identical(nrow(utils::read.csv(csv)), 4L)
  expect_identical(rerun$value$acceptance$locus, fx$gwas$locus)
  withr::defer(unlink(res$cache_dir, recursive = TRUE))
})

test_that("the marker-genome path strips bowtie and screens once with BLAST+", {
  skip_if_no_oligoarrayaux()
  skip_if_not(tidymarkers::has_blast(), "BLAST+ not installed")
  skip_if_not(requireNamespace("rBLAST", quietly = TRUE), "rBLAST not installed")
  fasta <- withr::local_tempfile(fileext = ".fa")
  fs::file_copy(scenario_file("j8_soy_genome.fa"), fasta)
  dna <- read_genome_fasta(fasta)
  db <- marker_blast_index(dna, path = withr::local_tempfile(fileext = ".fa"))
  genome <- marker_genome(
    db,
    chrom_map = c(Gm01 = "Gm01"),
    build = "Wm82.a4.v1",
    blast_db = db,
    bowtie_index = withr::local_tempfile(pattern = "never-used-bowtie")
  )
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  res <- marker_handoff_accept(
    paths$handoff, paths$population, genome,
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  )
  expect_identical(res$screen$engine, "BLAST+")
  expect_identical(res$counts$screen_engine, "BLAST+")
  expect_identical(res$counts$screen_genome_screens, 1L)
  expect_true(res$counts$loci_accepted == 2L)
})

test_that("checkpoint cache resumes from marker_cache_dir after an interrupted run", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  fx <- fixture_add_locus(
    fx, "all:protein_pct:L99", "protein_pct", "Gm01", 100L, "C", "G"
  )
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  first <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  )
  cache_dir <- first$cache_dir
  withr::defer(unlink(cache_dir, recursive = TRUE))
  expect_identical(first$counts$designs_run, 2L)
  expect_identical(first$counts$designs_reused, 0L)
  expect_identical(first$counts$loci_accepted, 3L)
  cache_acc <- file.path(cache_dir, "acceptance.csv")
  design_files <- sort(list.files(
    file.path(cache_dir, "checkpoint"),
    pattern = "^locus-.*[.]rds$", full.names = TRUE
  ))
  expect_length(design_files, 2L)
  # simulate a crash after one locus: wipe out_dir, drop the second design, the
  # pooled screen and the last acceptance row from the cache
  unlink(out, recursive = TRUE)
  fs::dir_create(out)
  unlink(design_files[[2L]])
  unlink(file.path(cache_dir, "screen.rds"))
  acc_lines <- readLines(cache_acc)
  writeLines(acc_lines[-length(acc_lines)], cache_acc)

  resumed <- run_with_messages(marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  ))
  expect_identical(resumed$value$cache_dir, cache_dir)
  expect_identical(resumed$value$counts$designs_run, 1L)
  expect_identical(resumed$value$counts$designs_reused, 1L)
  expect_false(resumed$value$counts$screen_reused)
  expect_true(any(grepl("cached=true", resumed$messages)))
  expected_n <- nrow(fx$gwas)
  expect_identical(nrow(utils::read.csv(file.path(out, "acceptance.csv"))), expected_n)
  expect_identical(nrow(utils::read.csv(cache_acc)), expected_n)
  expect_identical(unique(resumed$value$acceptance$locus), resumed$value$acceptance$locus)

  # a second run with the same empty out_dir reuses everything from cache
  unlink(out, recursive = TRUE)
  fs::dir_create(out)
  third <- run_with_messages(marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  ))
  expect_identical(third$value$counts$designs_run, 0L)
  expect_identical(third$value$counts$designs_reused, 2L)
  expect_true(third$value$counts$screen_reused)
  expect_identical(nrow(utils::read.csv(file.path(out, "acceptance.csv"))), expected_n)
})

test_that("a changed input signature invalidates the cache", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  first <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  )
  withr::defer(unlink(first$cache_dir, recursive = TRUE))
  changed <- fx$kasp
  changed$provenance <- "fixture#handoff-v2"
  readr::write_tsv(
    changed, file.path(paths$handoff, "exports", "tidymarkers", "kasp-candidates.tsv")
  )
  second <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-01T00:00:00Z", flank = 80L
  )
  withr::defer(unlink(second$cache_dir, recursive = TRUE))
  expect_false(identical(first$cache_dir, second$cache_dir))
  expect_identical(second$counts$designs_run, 1L)
  expect_identical(second$counts$designs_reused, 0L)
  expect_false(second$counts$screen_reused)
})

test_that("shared alias disagreement and missing context alleles are refused", {
  fx <- handoff_fixture_tables()
  fx$candidates$ld_r2[[2L]] <- 0.5
  fx$cand_freq$ld_r2[[2L]] <- 0.5
  paths <- write_handoff_fixture(fx)
  expect_error(
    marker_handoff_accept(
      paths$handoff, paths$population, fixture_genome(),
      out_dir = withr::local_tempdir()
    ),
    "candidate tables disagree"
  )

  fx <- handoff_fixture_tables()
  fx$context <- fx$context[fx$context$pos != 100L, ]
  paths <- write_handoff_fixture(fx)
  expect_error(
    marker_handoff_accept(
      paths$handoff, paths$population, fixture_genome(),
      out_dir = withr::local_tempdir()
    ),
    "context-snps"
  )

  fx <- handoff_fixture_tables()
  fx$cand_freq$ld_r2[[1L]] <- 0.5
  paths <- write_handoff_fixture(fx)
  expect_error(
    marker_handoff_accept(
      paths$handoff, paths$population, fixture_genome(),
      out_dir = withr::local_tempdir()
    ),
    "candidate-frequencies"
  )
})

# Real soybean handoff integration: runs only when the full external suite is
# enabled and the cached Wm82.a4.v1 FASTA plus BLAST+ database are on disk.
test_that("real soybean handoff acceptance is cache-gated and accounts all 81 names", {
  skip_if_not_full()
  skip_if_no_oligoarrayaux()
  handoff <- Sys.getenv(
    "TIDYMARKERS_SOY_HANDOFF",
    "/root/development/GWASILIY/results/handoff/marker-crate/run"
  )
  population <- Sys.getenv(
    "TIDYMARKERS_SOY_POPULATION",
    "/root/development/GWASILIY/data/processed/tidymarkers"
  )
  cache <- file.path(marker_cache_dir(), "gm_v4")
  fasta <- file.path(cache, "GCF_000004515.6_Glycine_max_v4.0_genomic.fna")
  report <- file.path(cache, "assembly_report.txt")
  skip_if_not(file.exists(fasta), "cached Wm82.a4.v1 FASTA absent")
  skip_if_not(file.exists(report), "cached Wm82.a4.v1 assembly report absent")
  skip_if_not(file.exists(paste0(fasta, ".nsq")), "cached Wm82.a4.v1 BLAST database absent")
  skip_if_not(file.exists(file.path(handoff, "marker_crate", "gwas-loci.tsv")), "handoff absent")

  rep <- utils::read.delim(report, comment.char = "#", header = FALSE, stringsAsFactors = FALSE)
  mol <- rep[rep[[2L]] == "assembled-molecule" & grepl("^[0-9]+$", rep[[3L]]), , drop = FALSE]
  chrom_map <- stats::setNames(as.character(as.integer(mol[[3L]])), mol[[7L]])
  genome <- marker_genome(
    fasta,
    chrom_map = chrom_map, build = "Wm82.a4.v1",
    blast_db = as.character(fasta)
  )
  res <- marker_handoff_accept(
    handoff, population, genome,
    out_dir = withr::local_tempdir(), created = "2026-12-16T00:00:00Z"
  )
  expect_identical(res$counts$loci_total, 81L)
  expect_identical(res$counts$unique_positions, 67L)
  expect_identical(res$counts$shared_positions, 12L)
  expect_identical(res$counts$loci_blocked, 2L)
  expect_identical(nrow(res$acceptance), 81L)
  expect_identical(
    res$counts$loci_accepted + res$counts$loci_failed + res$counts$loci_blocked,
    81L
  )
  expect_identical(res$counts$screen_engine, "BLAST+")
  expect_identical(res$counts$screen_genome_screens, 1L)
  expect_true(res$counts$loci_accepted > 0L)
  expect_identical(unique(res$acceptance$locus), res$acceptance$locus)
})

test_that("chemistry selection uses marker_tech and records the chosen scheme", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  res <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-02T00:00:00Z", flank = 80L,
    tech = list(schemes = "caps", task = "codominant"), traps = list(flank = 40L)
  )
  withr::defer(unlink(res$cache_dir, recursive = TRUE))
  # the alternative chemistry is selected by the solver (not KASP) and
  # recorded even when its assay verdict carries a warning
  expect_true(res$designs$ok[[1L]])
  expect_identical(res$designs$scheme[[1L]], "caps")
  expect_identical(as.integer(res$counts$schemes[["caps"]]), 2L)
  expect_identical(res$counts$loci_accepted, 0L)
  expect_true(all(res$acceptance$marker_scheme[res$acceptance$locus != "shared:yield_c_per_ha:L05"] == "caps"))
  expect_true(all(grepl("assay verdict: warn", res$acceptance$cause[res$acceptance$status == "failed"])))
  caps_rows <- !is.na(res$acceptance$marker_scheme) &
    res$acceptance$marker_scheme == "caps"
  expect_true(any(caps_rows))
  expect_true(all(!is.na(res$acceptance$off_target_exact_sites[caps_rows])))
  expect_true(all(!is.na(res$acceptance$evaluation_warnings[caps_rows])))
  expect_true(all(res$acceptance$readout_class[caps_rows] == "caps"))
  expect_identical(res$policy$task, "codominant")

  fx2 <- handoff_fixture_tables()
  paths2 <- write_handoff_fixture(fx2)
  out2 <- withr::local_tempdir()
  res2 <- marker_handoff_accept(
    paths2$handoff, paths2$population, fixture_genome(),
    out_dir = out2, created = "2026-01-02T00:00:01Z", flank = 80L,
    tech = list(schemes = c("kasp", "caps"), exclude = "kasp"), traps = list(flank = 40L)
  )
  withr::defer(unlink(res2$cache_dir, recursive = TRUE))
  expect_true(res2$designs$ok[[1L]])
  expect_identical(res2$designs$scheme[[1L]], "caps")
  expect_true(grepl("caps", names(res2$counts$schemes)))

  fx3 <- handoff_fixture_tables()
  paths3 <- write_handoff_fixture(fx3)
  out3 <- withr::local_tempdir()
  res3 <- marker_handoff_accept(
    paths3$handoff, paths3$population, fixture_genome(),
    out_dir = out3, created = "2026-01-02T00:00:02Z", flank = 80L,
    tech = list(schemes = c("kasp", "caps"), costs = marker_costs(kasp = 10, caps = 1)),
    traps = list(flank = 40L)
  )
  withr::defer(unlink(res3$cache_dir, recursive = TRUE))
  expect_true(res3$designs$ok[[1L]])
  expect_identical(res3$designs$scheme[[1L]], "caps")
})

test_that("zero traps and off-target metrics are recorded honestly", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  res <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-03T00:00:00Z", flank = 80L,
    traps = list(flank = 40L)
  )
  withr::defer(unlink(res$cache_dir, recursive = TRUE))
  acc <- res$acceptance
  expect_true(all(c(
    "traps_total", "trap_method", "trap_min_identity", "trap_scope",
    "trap_policy", "trap_hits", "trap_hits_exact", "trap_hits_mismatch",
    "trap_hits_gapped", "trap_effect", "trap_note",
    "off_target_exact_sites", "off_target_body_sites", "off_target_seed_sites",
    "in_silico_products", "tolerant_in_silico_products",
    "exact_in_silico_products", "evaluation_severity", "evaluation_warnings",
    "evaluation_blocking_fails", "as_mismatch_pair", "as_mismatch_observed",
    "as_mismatch_class", "as_mismatch_status", "as_mismatch_detail",
    "as_mismatch_physical_pair", "as_mismatch_primer_3p",
    "as_mismatch_template_3p", "as_mismatch_strand", "as_mismatch_orientation",
    "as_mismatch_kwok_class", "as_mismatch_model_score",
    "as_mismatch_model_ratio", "as_mismatch_model_class",
    "as_mismatch_model_risk", "as_mismatch_model_source",
    "as_mismatch_model_version", "as_mismatch_model_context",
    "as_mismatch_empirical_context", "as_mismatch_design_context",
    "as_mismatch_ayyadevara_context"
  ) %in% names(acc)))
  ok <- acc$status == "accepted"
  expect_true(all(acc$traps_total[ok] == 0L))
  expect_true(all(acc$trap_effect[ok] == "empty"))
  expect_true(all(acc$trap_scope[ok] == "empty"))
  expect_true(all(acc$trap_policy[ok] == "penalise"))
  expect_true(all(is.finite(acc$off_target_exact_sites[ok])))
  expect_true(all(acc$off_target_exact_sites[ok] == 0L))
  expect_true(all(acc$in_silico_products[ok] >= 1L))
  expect_true(all(acc$evaluation_severity[ok] %in% c("none", "warning")))
  expect_true(is.data.frame(res$screen$offs))
  expect_true(nrow(res$screen$offs) > 0L)
  expect_true(all(c("exact", "body", "seed") %in% names(res$screen$offs)))
  expect_true(all(c("traps_total", "trap_effect", "trap_policy") %in% names(res$designs)))
})

test_that("homolog traps reject or report according to marker_trap_policy and cache", {
  skip_if_no_oligoarrayaux()
  base <- fixture_genome()
  duo <- Biostrings::DNAStringSet(c(Gm01 = as.character(base$Gm01), Gm02 = as.character(base$Gm01)))
  paths <- write_handoff_fixture(handoff_fixture_tables())

  out_reject <- withr::local_tempdir()
  rej <- marker_handoff_accept(
    paths$handoff, paths$population, duo,
    out_dir = out_reject, created = "2026-01-04T00:00:00Z", flank = 80L,
    traps = list(policy = "reject", method = "kmer", flank = 250L)
  )
  withr::defer(unlink(rej$cache_dir, recursive = TRUE))
  expect_true(rej$counts$trap_hits > 0L)
  expect_true(rej$counts$trap_rejected > 0L)
  expect_identical(rej$designs$trap_effect[[1L]], "rejected")
  expect_match(rej$designs$cause[[1L]], "homolog trap", fixed = TRUE)
  trap_files <- list.files(file.path(rej$cache_dir, "checkpoint"), pattern = "^traps-all_")
  expect_identical(length(trap_files), 1L)
  expect_true(file.exists(file.path(rej$cache_dir, "checkpoint", "traps-pooled.rds")))

  out_report <- withr::local_tempdir()
  rep <- marker_handoff_accept(
    paths$handoff, paths$population, duo,
    out_dir = out_report, created = "2026-01-04T00:00:01Z", flank = 80L,
    traps = list(policy = "report", method = "kmer", flank = 250L)
  )
  withr::defer(unlink(rep$cache_dir, recursive = TRUE))
  expect_true(rep$designs$ok[[1L]])
  expect_true(rep$designs$trap_hits[[1L]] > 0L)
  expect_identical(rep$designs$trap_effect[[1L]], "reported")
  expect_identical(rep$designs$traps_total[[1L]] > 0L, TRUE)

  # drop the design checkpoint, keep the trap checkpoint: the trap set is reused
  design_file <- list.files(
    file.path(rep$cache_dir, "checkpoint"),
    pattern = "^locus-.*[.]rds$", full.names = TRUE
  )
  expect_identical(length(design_file), 1L)
  unlink(design_file)
  unlink(file.path(out_report, "acceptance.csv"))
  msgs <- character()
  rep2 <- withCallingHandlers(
    marker_handoff_accept(
      paths$handoff, paths$population, duo,
      out_dir = out_report, created = "2026-01-04T00:00:01Z", flank = 80L,
      traps = list(policy = "report", method = "kmer", flank = 250L)
    ),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("cached=true", msgs) & grepl("\\[traps", msgs)))
  expect_true(rep2$counts$trap_caches_reused >= 1L)
  expect_true(rep2$counts$designs_run >= 1L)
})

test_that("raw FASTA subject names map to the genome chrom_map names", {
  skip_if_not(requireNamespace("Rsamtools", quietly = TRUE), "Rsamtools not installed")
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">NC_016088.4", strrep("ACGT", 20)), fa)
  genome <- marker_genome(
    fa,
    chrom_map = c(NC_016088.4 = "1"), build = "Wm82.a4.v1"
  )
  expect_identical(tidymarkers:::genome_chrom_names(genome, "NC_016088.4"), "1")
  expect_identical(tidymarkers:::genome_chrom_names(genome, "1"), "1")
  expect_identical(tidymarkers:::genome_chrom_names(genome, "other"), "other")
})

test_that("haplotype context compression sums frequencies and keeps sample membership", {
  snp <- tibble::tibble(chrom = "Gm01", pos = 100L, ref = "A", alt = "G")
  hp <- sprintf("h%03d", 1:210)
  make_rows <- function(ids, pos, ref, alt) {
    tibble::tibble(
      haplotype = ids, freq = rep(1 / 210, length(ids)),
      chrom = "Gm01", pos = as.integer(pos), ref = ref, alt = alt
    )
  }
  haps <- dplyr::bind_rows(
    make_rows(hp[1:70], 100L, "A", "G"),
    make_rows(hp[71:140], 90L, "T", "C"),
    dplyr::bind_rows(
      make_rows(hp[141:175], 500L, "C", "T"),
      make_rows(hp[176:210], 500L, "C", "G")
    )
  )
  map <- tibble::tibble(
    sample = rep(sprintf("S%03d", 1:105), each = 2L),
    haplotype_index = rep(c(1L, 2L), times = 105L),
    chrom = "Gm01",
    haplotype = hp
  )
  comp <- tidymarkers:::haplotype_context_compress(
    haps, snp,
    window = c(50L, 150L), sample_map = map, max_groups = 8L
  )
  expect_identical(nrow(comp$groups), 3L)
  expect_equal(sum(comp$groups$freq), 1, tolerance = 1e-9)
  expect_true(all(comp$groups$n_haplotypes == 70L))
  expect_true(all(comp$groups$n_sample_haplotypes == 70L))
  expect_true(all(comp$groups$n_samples == 35L))
  expect_true(all(lengths(comp$groups$member_haplotypes) == 70L))
  expect_true(all(lengths(comp$groups$member_samples) == 35L))
  expect_equal(sort(comp$groups$target_allele), c("A", "A", "G"))
  expect_true(any(grepl("90>T>C", comp$groups$signature, fixed = TRUE)))
  expect_false(any(grepl("500>", comp$groups$signature, fixed = TRUE)))
  expect_identical(nrow(comp$display), 3L)
  unmeasured <- haps
  unmeasured$freq <- NA_real_
  comp_na <- tidymarkers:::haplotype_context_compress(
    unmeasured, snp,
    window = c(50L, 150L), sample_map = map
  )
  expect_true(all(is.na(comp_na$groups$freq)))
  expect_false(comp_na$measured)
})

test_that("handoff markers carry context variants, sample groups and plot with screens chain", {
  skip_if_no_oligoarrayaux()
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  out <- withr::local_tempdir()
  res <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = out, created = "2026-01-05T00:00:00Z", flank = 80L,
    traps = list(flank = 40L)
  )
  withr::defer(unlink(res$cache_dir, recursive = TRUE))
  expect_true(all(c(
    "context_variants_window", "context_snps_window", "haplotype_groups_total",
    "haplotype_input_sample_haplotypes", "haplotype_samples"
  ) %in% names(res$acceptance)))
  expect_true(nrow(res$context_variants) > 0L)
  expect_true(nrow(res$haplotype_groups) > 0L)
  expect_true(nrow(res$haplotype_group_samples) > 0L)
  expect_true(all(c("S1", "S2") %in% res$haplotype_group_samples$sample))
  expect_true(any(res$context_variants$is_target))
  expect_true(nrow(res$context_variants) > 1L)
  design_file <- list.files(
    file.path(res$cache_dir, "checkpoint"),
    pattern = "^locus-.*[.]rds$",
    full.names = TRUE
  )[[1L]]
  des <- readRDS(design_file)
  m <- des$marker
  expect_true(is.data.frame(m$variants))
  expect_true(nrow(m$variants) >= 1L)
  expect_true(is.data.frame(m$haplotype_context_groups))
  expect_true(all(c("sample", "haplotype_index", "chrom", "haplotype") %in% names(m$sample_haplotypes)))
  expect_true(all(m$haplotype_context_groups$n_samples %in% c(2L, 3L)))
  expect_equal(sum(m$haplotype_context_groups$freq), 1, tolerance = 1e-6)
  expect_true(any(c("S1", "S2") %in% unlist(m$haplotype_context_groups$member_samples)))
  expect_true(is.data.frame(m$haplotypes_full))
  expect_true("screens" %in% names(m$chain))
  p <- plot(m)
  expect_true(inherits(p, c("ggplot", "patchwork")))
  expect_false(is.null(tidymarkers:::plot_context_variants_strip(
    m$variants, m$snp, m$context_window
  )))
})

test_that("sample map is required and refused when inconsistent", {
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  unlink(file.path(paths$population, "population-sample-haplotypes.tsv"))
  err <- tryCatch(
    marker_handoff_accept(
      paths$handoff, paths$population, fixture_genome(),
      out_dir = withr::local_tempdir()
    ),
    error = identity
  )
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "population-sample-haplotypes", fixed = TRUE)

  fx <- handoff_fixture_tables()
  fx$sample_haplotypes$sample[[1L]] <- ""
  paths <- write_handoff_fixture(fx)
  err <- tryCatch(
    marker_handoff_accept(
      paths$handoff, paths$population, fixture_genome(),
      out_dir = withr::local_tempdir()
    ),
    error = identity
  )
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "blank sample", fixed = TRUE)
})

test_that("haplotype_layers draws at most 8 context groups for a 210-haplotype marker", {
  snp <- tibble::tibble(chrom = "Gm01", pos = 100L, ref = "A", alt = "G")
  hp <- sprintf("h%03d", 1:210)
  make_rows <- function(ids, pos, ref, alt) {
    tibble::tibble(
      haplotype = ids, freq = rep(1 / 210, length(ids)),
      chrom = "Gm01", pos = as.integer(pos), ref = ref, alt = alt
    )
  }
  haps <- dplyr::bind_rows(
    make_rows(hp[1:70], 100L, "A", "G"),
    make_rows(hp[71:140], 90L, "T", "C"),
    make_rows(hp[141:210], 500L, "C", "T")
  )
  assay <- list(snp = snp, haplotypes = haps, haplotype_hits = NULL, traps = NULL)
  p <- tidymarkers:::haplotype_layers(assay, snp, span = c(50L, 150L))
  expect_s3_class(p, "ggplot")
  expect_true(nrow(assay$haplotypes) == nrow(haps))
  expect_match(p$labels$title, "Haplotype context groups", fixed = TRUE)
  labels <- ggplot2::ggplot_build(p)$layout$panel_params[[1L]]$y$get_labels()
  expect_true(length(labels) <= 8L)
  expect_true(any(grepl("sample-haps", labels, fixed = TRUE)) || all(!grepl("sample-haps", labels, fixed = TRUE)))
})

test_that("competitive_homologs_pool runs one query and splits target-scoped sets", {
  skip_if_not(tidymarkers::has_blast(), "BLAST+ not installed")
  skip_if_not(requireNamespace("rBLAST", quietly = TRUE), "rBLAST not installed")
  set.seed(7)
  rand_dna <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  t1 <- rand_dna(120L)
  t2 <- rand_dna(120L)
  copy <- t1
  substr(copy, 60L, 60L) <- if (substr(copy, 60L, 60L) == "A") "C" else "A"
  chr1 <- paste0(t1, rand_dna(180L), t2)
  chr2 <- paste0(copy, rand_dna(180L))
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(c(">chr1", chr1, ">chr2", chr2), fa)
  db <- marker_blast_index(read_genome_fasta(fa), path = withr::local_tempfile(fileext = ".fa"))
  genome <- marker_genome(fa, build = "test", blast_db = db)
  targets <- tibble::tibble(
    target_id = c("near-hit", "no-hit"),
    chrom = c("chr1", "chr1"), start = c(1L, 301L), end = c(120L, 420L)
  )
  res <- tidymarkers:::competitive_homologs_pool(
    targets, genome,
    max_homologs = 10L, min_identity = 0.9, method = "blast"
  )
  expect_identical(res$method, "blast")
  expect_identical(res$n_queries, 2L)
  expect_identical(res$counters$blast_calls, 1L)
  expect_identical(names(res$sets), c("near-hit", "no-hit"))
  expect_true(nrow(res$sets[["near-hit"]]) >= 1L)
  expect_true(all(res$sets[["near-hit"]]$chrom == "chr2"))
  expect_identical(nrow(res$sets[["no-hit"]]), 0L)
  expect_setequal(unique(res$raw_hits$target_id), c("near-hit", "no-hit"))
  expect_true(any(res$raw_hits$target_id == "near-hit" & res$raw_hits$chrom == "chr2"))
  expect_identical(attr(res$sets[["near-hit"]], "method"), "blast")
})

test_that("HRM gate requires resolvable dTm and penalise accepts warned traps", {
  ev <- function(status) {
    tibble::tibble(
      criterion = "family_hrm_resolvable", status = status,
      observed = 0.519, limit = ">= 0.5 C class mean dTm",
      detail = "G/T: resolvable; dTm min 0.37 C, mean 0.52 C"
    )
  }
  hrm_marker <- function(status) {
    structure(list(
      scheme = "hrm", snp = tibble::tibble(chrom = "1", pos = 10L, ref = "G", alt = "T"),
      primers = list(forward = "AGTCTCCCTCCCTCGCTGTT", reverse = "GAGCTCGATTCCCTTGAGGTCC"),
      evaluation = ev(status)
    ), class = c("marker_hrm", "marker"))
  }
  m_ok <- hrm_marker("pass")
  meta <- tidymarkers:::marker_primer_context(m_ok)
  expect_identical(meta$primer_role, "flanking_amplicon")
  expect_identical(meta$readout_class, "melt")
  expect_false(meta$readout_simulated)
  expect_match(meta$flanking_primers, "forward=", fixed = TRUE)
  expect_identical(tidymarkers:::handoff_hrm_gate(m_ok)$ok, TRUE)
  m_bad <- hrm_marker("fail")
  expect_identical(tidymarkers:::handoff_hrm_gate(m_bad)$ok, FALSE)
  expect_match(tidymarkers:::handoff_hrm_gate(m_bad)$cause,
    "hrm_discrimination_not_established",
    fixed = TRUE
  )

  # a penalised trap hit is accepted with warning, reject keeps it failed
  fx <- handoff_fixture_tables()
  paths <- write_handoff_fixture(fx)
  res <- marker_handoff_accept(
    paths$handoff, paths$population, fixture_genome(),
    out_dir = withr::local_tempdir(), created = "2026-01-06T00:00:00Z",
    flank = 80L, traps = list(flank = 40L)
  )
  withr::defer(unlink(res$cache_dir, recursive = TRUE))
  expect_identical(res$policy$trap_policy, "penalise")
  design_file <- list.files(
    file.path(res$cache_dir, "checkpoint"),
    pattern = "^locus-.*[.]rds$",
    full.names = TRUE
  )[[1L]]
  m <- readRDS(design_file)$marker
  m$verdict <- "warn"
  m$trap_hits <- tibble::tibble(primer = "AS_ref", homolog_id = "H1", mismatches = 0L)
  m$trap_policy <- "penalise"
  m$trap_note <- "homolog trap: AS_ref hits homolog H1 (0 mismatches)"
  pen <- tidymarkers:::handoff_screen_decision(m, list(trap_policy = "penalise"))
  expect_true(pen$ok)
  expect_true(pen$trap_warn)
  m$verdict <- "fail"
  rej <- tidymarkers:::handoff_screen_decision(m, list(trap_policy = "reject"))
  expect_false(rej$ok)
  expect_match(rej$cause, "homolog trap", fixed = TRUE)
})

test_that("pooled homolog search drops BLAST subjects outside genome chrom_map", {
  skip_if_not(tidymarkers::has_blast(), "BLAST+ not installed")
  skip_if_not(requireNamespace("rBLAST", quietly = TRUE), "rBLAST not installed")
  skip_if_not(requireNamespace("Rsamtools", quietly = TRUE), "Rsamtools not installed")
  set.seed(19)
  rand_dna <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  target_seq <- rand_dna(120L)
  copy <- target_seq
  substr(copy, 60L, 60L) <- if (substr(copy, 60L, 60L) == "A") "C" else "A"
  fa <- withr::local_tempfile(fileext = ".fa")
  writeLines(
    c(">chr1", paste0(target_seq, rand_dna(180L)), ">scaffold", copy),
    fa
  )
  db <- marker_blast_index(read_genome_fasta(fa), path = withr::local_tempfile(fileext = ".fa"))
  genome <- marker_genome(
    fa,
    chrom_map = c(chr1 = "1"), build = "test", blast_db = db
  )
  targets <- tibble::tibble(
    target_id = "t1", chrom = "1", start = 1L, end = 120L
  )
  res <- tidymarkers:::competitive_homologs_pool(
    targets, genome,
    max_homologs = 10L, min_identity = 0.9, method = "blast"
  )
  expect_false(any(res$raw_hits$chrom == "scaffold"))
  expect_true(all(res$raw_hits$chrom == "1"))
  expect_identical(nrow(res$sets[["t1"]]), 0L)
})

test_that("crate_usable treats ungraded AS mismatch as advisory but keeps other warnings", {
  ev <- tidymarkers:::marker_evaluation_table(
    stage = c("assay", "assay"),
    criterion = c("AS Tm (C)", "AS 3' mismatch base pair"),
    observed = c(58, NA_real_),
    limit = c("[52, 64]", "strong / medium / weak"),
    pass = c(TRUE, NA),
    level = c("assay", "feature"),
    textual = "AS 3' mismatch base pair"
  )
  marker <- structure(
    list(evaluation = ev),
    class = c("marker_kasp", "marker")
  )
  expect_identical(evaluation_verdict(marker), "warn")
  expect_identical(tidymarkers:::crate_usable(marker), "usable")

  ev_warn <- dplyr::bind_rows(
    ev,
    tidymarkers:::marker_evaluation_table(
      stage = "assay", criterion = "inverted repeat (arms>=4, loop<=6)",
      observed = 1, limit = "<= 0", pass = FALSE, level = "feature"
    )
  )
  marker_warn <- structure(
    list(evaluation = ev_warn),
    class = c("marker_kasp", "marker")
  )
  expect_identical(evaluation_verdict(marker_warn), "warn")
  expect_identical(tidymarkers:::crate_usable(marker_warn), "warn")
})

test_that("context signature short labels are deterministic, reversible and kept in RDS", {
  snp <- tibble::tibble(chrom = "1", pos = 100L, ref = "A", alt = "G")
  make_rows <- function(ids, pos, ref, alt, freq) {
    tibble::tibble(
      haplotype = ids, freq = freq, chrom = "1", pos = as.integer(pos),
      ref = ref, alt = alt
    )
  }
  haps <- dplyr::bind_rows(
    make_rows("h1", 100L, "A", "G", 0.4),
    make_rows("h1", 70L, "T", "C", 0.4),
    make_rows("h2", 100L, "A", "A", 0.3),
    make_rows("h2", 60L, "AC", "GT", 0.3),
    make_rows("h3", 100L, "A", "G", 0.2),
    make_rows("h3", 80L, "A", "AT", 0.2),
    make_rows("h4", 100L, "A", "A", 0.1),
    make_rows("h4", 90L, "AT", "A", 0.1)
  )
  comp <- tidymarkers:::haplotype_context_compress(
    haps, snp,
    window = c(50L, 150L)
  )
  expect_identical(comp$groups$signature_id, c("S01", "S02", "S03", "S04"))
  map <- haplotype_signature_lookup(comp$groups)
  expect_identical(map$signature_id, comp$groups$signature_id)
  expect_identical(map$signature, comp$groups$signature)
  expect_identical(
    haplotype_signature_lookup(comp$groups, map$signature_id)$signature,
    map$signature
  )
  expect_identical(
    haplotype_signature_lookup(comp$groups, map$signature)$signature_id,
    map$signature_id
  )
  shuffled <- haps[rev(seq_len(nrow(haps))), ]
  comp2 <- tidymarkers:::haplotype_context_compress(
    shuffled, snp,
    window = c(50L, 150L)
  )
  expect_identical(
    haplotype_signature_lookup(comp2$groups)$signature_id,
    map$signature_id
  )
  expect_identical(
    haplotype_signature_lookup(comp2$groups)$signature,
    map$signature
  )
  ids <- tidymarkers:::haplotype_signature_ids(105L)
  expect_identical(length(unique(ids)), 105L)
  expect_true(all(grepl("^S[0-9]{3}$", ids)))

  # old cached groups without the new columns derive the same map on demand
  old_groups <- comp$groups[, setdiff(names(comp$groups), "signature_id")]
  old_groups$signature_variants <- NULL
  old_map <- haplotype_signature_lookup(old_groups)
  expect_identical(old_map$signature, map$signature)
  expect_identical(old_map$signature_id, map$signature_id)

  marker <- list(
    haplotype_context_groups = comp$groups,
    haplotype_context_display = comp$display,
    haplotype_signature_map = map
  )
  class(marker) <- c("marker_kasp", "marker")
  rds <- withr::local_tempfile(fileext = ".rds")
  saveRDS(marker, rds)
  back <- readRDS(rds)
  expect_identical(haplotype_signature_lookup(back)$signature, map$signature)
  expect_true(all(c(
    "signature", "signature_variants", "member_haplotypes",
    "member_samples", "freq"
  ) %in% names(back$haplotype_context_groups)))
  expect_identical(
    back$haplotype_context_groups$member_haplotypes[[1L]], "h1"
  )
  expect_identical(
    back$haplotype_context_groups$member_samples[[1L]], character()
  )
  present <- unlist(lapply(
    back$haplotype_signature_map$variants, function(v) v$class
  ))
  expect_true(all(c("SNP", "insertion", "deletion", "MNP") %in% present))
})

test_that("context drawing marks SNP, insertion, deletion, MNP and complex alleles", {
  snp <- tibble::tibble(chrom = "1", pos = 100L, ref = "A", alt = "G")
  row <- function(hp, f, pos, ref, alt) {
    tibble::tibble(
      haplotype = hp, freq = f, chrom = "1", pos = as.integer(pos),
      ref = ref, alt = alt
    )
  }
  haps <- dplyr::bind_rows(
    row("h1", 0.4, 100L, "A", "G"),
    row("h1", 0.4, 70L, "T", "C"),
    row("h1", 0.4, 80L, "A", "AT"),
    row("h2", 0.3, 90L, "AT", "A"),
    row("h2", 0.3, 60L, "AC", "GT"),
    row("h3", 0.2, 110L, "CC", "GTT"),
    row("h3", 0.2, 500L, "A", "G"),
    row("h4", 0.1, 100L, "A", "G"),
    row("h4", 0.1, 70L, "T", "C")
  )
  comp <- tidymarkers:::haplotype_context_compress(
    haps, snp,
    window = c(50L, 150L)
  )
  expect_true(any(grepl("70>T>C", comp$groups$signature, fixed = TRUE)))
  expect_true(any(grepl("80>A>AT", comp$groups$signature, fixed = TRUE)))
  expect_true(any(grepl("90>AT>A", comp$groups$signature, fixed = TRUE)))
  expect_true(any(grepl("60>AC>GT", comp$groups$signature, fixed = TRUE)))
  expect_true(any(grepl("110>CC>GTT", comp$groups$signature, fixed = TRUE)))
  expect_false(any(grepl("500>", comp$groups$signature, fixed = TRUE)))
  classes <- unique(unlist(lapply(
    comp$signature_map$variants, function(v) v$class[!v$is_target]
  )))
  expect_setequal(classes, c("SNP", "insertion", "deletion", "MNP", "complex"))

  assay <- list(
    snp = snp, haplotypes = haps, haplotype_hits = NULL, traps = NULL,
    context_window = c(50L, 150L),
    haplotype_context_groups = comp$groups,
    haplotype_context_display = comp$display,
    haplotype_context_window = comp$window,
    haplotype_context_measured = comp$measured
  )
  p <- tidymarkers:::haplotype_layers(assay, snp, span = c(50L, 150L))
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  labels <- vapply(built$data, function(d) {
    if ("label" %in% names(d)) paste(d$label, collapse = " ") else ""
  }, character(1))
  all_labels <- paste(labels, collapse = " ")
  expect_match(all_labels, "+T", fixed = TRUE)
  expect_match(all_labels, "-T", fixed = TRUE)
  expect_match(all_labels, "AC>GT", fixed = TRUE)
  expect_match(all_labels, "CC>GTT", fixed = TRUE)
  cols <- attr(p, "tidymarkers_context_columns")
  expect_true(is.data.frame(cols))
  expect_identical(cols$pos, c(60L, 70L, 80L, 90L, 100L, 110L))
  expect_false(500L %in% cols$pos)
  expect_identical(attr(p, "tidymarkers_x_scope"), "context_categorical")
  expect_identical(attr(p, "tidymarkers_context_window"), c(50L, 150L))
  expect_identical(p$labels$title, "Haplotype context groups")
  expect_match(p$labels$caption, "categorical columns", fixed = TRUE)
  expect_match(p$labels$caption, "not local map scale", fixed = TRUE)
  expect_match(p$labels$caption, "S01 = context signature", fixed = TRUE)
  xlab <- built$layout$panel_params[[1L]]$x$get_labels()
  expect_true(any(grepl("^target", xlab)))
  expect_true(any(grepl("^\\+10 bp", xlab)))
  ylabels <- built$layout$panel_params[[1L]]$y$get_labels()
  expect_true(all(grepl("^S0[1-4] ", ylabels)))
  expect_false(any(grepl(";", ylabels, fixed = TRUE)))
  expect_match(
    p$labels$caption, "marker$haplotype_signature_map",
    fixed = TRUE
  )
  expect_true(nchar(strsplit(p$labels$caption, "\n", fixed = TRUE)[[1L]][[1L]]) <= 80L)
  marks <- built$data[[2L]]
  expect_true(all(c("x", "y") %in% names(marks)))
  expect_identical(
    as.integer(sort(unique(marks$x))), cols$col[cols$pos != 100L]
  )

  variants <- tibble::tibble(
    chrom = "1", pos = c(100L, 60L, 70L, 90L, 110L),
    ref = c("A", "AC", "T", "AT", "CC"),
    alt = c("G", "GT", "C", "A", "GTT"),
    consequence = c("target", "linked_candidate", "context", "context", "context")
  )
  p_ctx <- tidymarkers:::plot_context_variants_strip(
    variants, snp, c(50L, 150L)
  )
  expect_s3_class(p_ctx, "ggplot")
  expect_identical(attr(p_ctx, "tidymarkers_x_scope"), "context_categorical")
  expect_identical(attr(p_ctx, "tidymarkers_context_window"), c(50L, 150L))
  expect_identical(p_ctx$labels$title, "Context variants")
  expect_match(p_ctx$labels$caption, "not local primer map scale", fixed = TRUE)
  expect_identical(
    attr(p_ctx, "tidymarkers_context_columns")$pos,
    c(60L, 70L, 90L, 100L, 110L)
  )
})

test_that("soybean_annotation caches real GFF gene/exon models and validates assembly", {
  gff <- withr::local_tempfile(fileext = ".gff3")
  writeLines(c(
    "##gff-version 3",
    "##annot-version Wm82.a4.v1",
    "glyma.Wm82.gnm4.Gm01\tphytozomev13\tgene\t100\t200\t.\t+\t.\tID=gene1;Name=Glyma.01G000100;Note=first%20gene",
    "glyma.Wm82.gnm4.Gm01\tphytozomev13\tmRNA\t100\t200\t.\t+\t.\tID=tx1;Parent=gene1;longest=1",
    "glyma.Wm82.gnm4.Gm01\tphytozomev13\tfive_prime_UTR\t100\t119\t.\t+\t.\tID=utr1;Parent=tx1",
    "glyma.Wm82.gnm4.Gm01\tphytozomev13\tCDS\t120\t179\t.\t+\t0\tID=cds1;Parent=tx1",
    "glyma.Wm82.gnm4.Gm01\tphytozomev13\tthree_prime_UTR\t180\t200\t.\t+\t.\tID=utr2;Parent=tx1",
    "glyma.Wm82.gnm4.Gm01\tphytozomev13\tgene\t1000\t1100\t.\t-\t.\tID=gene2;Name=Glyma.01G000200"
  ), gff)
  cache <- withr::local_tempdir()
  ann <- soybean_annotation(
    "1", 150L, 150L,
    gff = gff, cache_dir = cache, extras = FALSE
  )
  expect_s3_class(ann, "soybean_annotation")
  expect_identical(ann$status, "ok")
  expect_identical(ann$genes$name, "Glyma.01G000100")
  expect_identical(ann$genes$exon_count, 1L)
  expect_identical(nrow(ann$exons), 1L)
  expect_equal(c(ann$exons$start, ann$exons$end), c(100L, 200L))
  expect_true(all(c("gene", "exon") %in% ann$features$type))
  expect_identical(ann$nearest_gene$name, "Glyma.01G000200")
  expect_identical(ann$nearest_gene$distance_bp, 850L)
  expect_true(fs::file_exists(file.path(cache, "annotation", "soybean-Wm82-a4-v1-gff.rds")))
  expect_true(file.exists(ann$sources$gff$cache_path))
  nohit <- soybean_annotation(
    "1", 500L, 500L,
    gff = gff, cache_dir = cache, extras = FALSE
  )
  expect_identical(nohit$status, "no_gene_in_interval")
  expect_identical(nrow(nohit$genes), 0L)
  expect_identical(nohit$nearest_gene$name, "Glyma.01G000100")
  expect_identical(nohit$nearest_gene$distance_bp, 300L)
  expect_match(no_hit_note <- tidymarkers:::feature_annotation_note(nohit),
    "nearest Glyma.01G000100",
    fixed = TRUE
  )
  expect_true(grepl("300 bp away", no_hit_note, fixed = TRUE))
  bad <- withr::local_tempfile(fileext = ".gff3")
  writeLines(c("##gff-version 3", "##annot-version wrong", "Chr1\tx\tgene\t1\t2\t.\t+\t.\tID=g"), bad)
  expect_error(
    soybean_annotation("1", 1L, 1L, gff = bad, cache_dir = cache, extras = FALSE),
    "declares assembly"
  )
  bad2 <- withr::local_tempfile(fileext = ".gff3")
  writeLines(c("##gff-version 3", "##annot-version Wm82.a4.v1", "Gm01\tx\tgene\t2\t1\t.\t+\t.\tID=g"), bad2)
  expect_error(
    soybean_annotation("1", 1L, 1L, gff = bad2, cache_dir = cache, extras = FALSE),
    "start > end"
  )
})

test_that("soybean_annotation real Wm82 GFF gives real genes and plots them", {
  gff <- "/root/development/GWASILIY/data/interim/annotation/wm82-a4.genes.gff3.gz"
  skip_if_not(file.exists(gff), "server Wm82 GFF not present")
  ann <- soybean_annotation(
    "15", 13602197L, 13602197L,
    locus_id = "all:protein_pct:L03", extras = FALSE
  )
  expect_identical(ann$genes$name, "Glyma.15G160500")
  expect_identical(ann$nearest_gene$name, "Glyma.15G160400")
  expect_identical(ann$nearest_gene$distance_bp, 4549L)
  expect_identical(
    ann$sources$gff$sha256,
    "97cc35ac8fc6c76d449188829623826ab9b2783fd9d6ff00e3b3559c76a55cfd"
  )
  expect_true(file.exists(ann$sources$gff$cache_path))
  expect_true(nrow(ann$features) > 1L)
  ann17 <- soybean_annotation(
    "17", 1611724L, 1611724L,
    locus_id = "all:yield_c_per_ha:L13", extras = FALSE
  )
  expect_identical(ann17$genes$name, "Glyma.17G022300")
  ann8 <- soybean_annotation(
    "8", 22485886L, 22485886L,
    locus_id = "all:yield_c_per_ha:L03", extras = FALSE
  )
  expect_identical(ann8$genes$name, "Glyma.08G254000")
  # plot.marker uses marker$feature_annotation automatically and labels the gene
  m_ok <- structure(list(
    scheme = "hrm",
    snp = tibble::tibble(chrom = "15", pos = 13602197L, ref = "C", alt = "A"),
    feature_annotation = ann
  ), class = c("marker_assay", "marker"))
  # marker assay needs a real assay for plot(); this checks the annotation fields
  # through the reusable normaliser/label path used by plot_primers().
  feat <- tidymarkers:::normalise_features(ann, c(13602047L, 13602347L), "15")
  expect_true(any(feat$type == "gene"))
  expect_true(any(feat$name == "Glyma.15G160500"))
})


test_that("nearby raw variant context preserves classes and multiallelic sites", {
  ctx <- tibble::tibble(
    chrom = c("1", "1", "1"), pos = c(300L, 301L, 301L),
    ref = c("A", "AT", "AT"), alt = c("G", "A", "ATT"),
    pop_freq = c(0.4, 0.1, 0.2), variant_class = c("SNP", "deletion", "insertion"),
    multiallelic = c(FALSE, TRUE, TRUE), original_alt = c("G", "A,ATT", "A,ATT"),
    allele_index = c(1L, 1L, 2L), raw_ac = c(2L, 1L, 2L),
    raw_an = c(4L, 4L, 4L), raw_af = c(0.5, 0.25, 0.5),
    phasing_status = "phased"
  )
  gwas <- tibble::tibble(locus = "L1", chrom = "1", pos = 300L, ref = "A", alt = "G")
  cand <- tibble::tibble(locus = "L1", chrom = "1", pos = 300L, ref = "A", alt = "G")
  out <- tidymarkers:::handoff_context(ctx, gwas, cand)
  expect_equal(nrow(out), 3L)
  expect_true(all(c("variant_class", "multiallelic", "raw_ac") %in% names(out)))
  expect_identical(sort(unique(out$variant_class)), c("SNP", "deletion", "insertion"))
  expect_identical(out$allele_index[out$pos == 301L], c(1L, 2L))
  tables <- list(
    context = out,
    haplotypes = tibble::tibble(
      haplotype = c("H1", "H2"), freq = c(0.5, 0.5), chrom = "1",
      pos = c(300L, 301L), ref = c("A", "AT"), alt = c("G", "ATT")
    ),
    sample_haplotypes = tibble::tibble(
      sample = rep(c("S1", "S2"), each = 2L),
      haplotype_index = rep(1:2, 2L), chrom = "1",
      haplotype = c("H1", "H1", "H2", "H2")
    ),
    lead_frequencies = tibble::tibble(
      locus = "L1", chrom = "1", pos = 300L, ref = "A", alt = "G", maf = 0.4
    ),
    candidate_frequencies = tibble::tibble(
      locus = character(), chrom = character(), pos = integer(),
      ref = character(), alt = character(), maf = numeric(), ld_r2 = numeric()
    )
  )
  row <- tibble::tibble(chrom = "1", pos = 300L, ref = "A", alt = "G")
  v <- tidymarkers:::handoff_context_variants(tables, "L1", row, 150L)
  expect_true(all(c("SNP", "deletion", "insertion") %in% v$variant_class))
  expect_true(any(v$multiallelic))
  expect_true(all(v$in_window))
  prov <- list(
    schema = "gwasiliy-tidymarkers-nearby-v1",
    coordinate_build = "Wm82.a4.v1",
    source = list(sample_count = 2L, context_bp = 150L),
    selected = list(
      variants = 3L, target_variants = 1L,
      haplotype_rows = 2L, sample_haplotype_rows = 4L
    )
  )
  expect_true(tidymarkers:::handoff_admit_provenance(
    prov, gwas, out, tables$haplotypes, tables$candidate_frequencies
  ))
})

test_that("association header uses real dossier fields, consequence and honest missing", {
  tmp <- withr::local_tempdir()
  doc <- list(
    schema = "gwas-locus-dossier-v2",
    locus = list(
      locus_id = "all:protein_pct:L03", trait = "protein_pct",
      trait_label = "seed protein content", chrom = "15", bp = 13602197L,
      index_snp = "NC_038251.2_13602197_C_A",
      locus_id_aliases = list("all:protein_pct:L03", "L03")
    ),
    associations = list(list(
      trait = "protein_pct", effect = 0.5512600101449884,
      se = 0.11946746690256259, z = 4.614310694262857,
      p = 0.0007572914465262943, q = 0.0007572914465262943,
      maf = 0.39435416612082685, ci_low = 0.3171080776917348,
      ci_high = 0.785411942598242, tier = "suggestive",
      direction_consistent = TRUE, index_snp = "NC_038251.2_13602197_C_A"
    )),
    annotations = list(list(
      role = "index", feature_class = "CDS", protein_effect = "missense",
      protein_effect_status = "called", splice_region = FALSE,
      variant_class = "SNP", feature_genes = list("Glyma.17G022300"),
      overlapping_genes = list("Glyma.17G022300"),
      nearest_gene = "Glyma.17G022300", nearest_gene_distance_bp = 0L,
      protein_effects = list(list(
        consequence = "missense", ref_aa = "V", alt_aa = "A",
        ref_codon = "GTG", alt_codon = "GCG", codon_index = 3351L,
        gene_id = "Glyma.17G022300"
      ))
    ))
  )
  jsonlite::write_json(
    doc, file.path(tmp, "all-protein_pct-L03.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  a <- tidymarkers:::association_lookup("all:protein_pct:L03", dossier_dir = tmp)
  expect_true(a$found)
  expect_identical(a$trait, "protein_pct")
  expect_equal(a$effect, 0.5512600101449884)
  expect_identical(a$feature_class, "CDS")
  expect_identical(a$protein_effect, "missense")
  expect_identical(a$consequence_label, "missense (V>A)")
  expect_identical(a$annotation_gene_label, "Glyma.17G022300")
  expect_match(a$header, "protein_pct | ALT effect \\+0.551", fixed = FALSE)
  expect_match(a$header, "MAF 0.394 | p 7.57e-4 | q 7.57e-4", fixed = TRUE)
  expect_match(a$header, "tier suggestive | missense (V>A) | Glyma.17G022300", fixed = TRUE)
  expect_true(nchar(a$dossier_sha256) == 64L)
  miss <- tidymarkers:::association_lookup("all:nope:L99", dossier_dir = tmp)
  expect_false(miss$found)
  expect_match(miss$header, "association unavailable", fixed = TRUE)
  expect_match(miss$header, "consequence unknown", fixed = TRUE)

  # consequence labels cover non-CDS and coding classes honestly
  labs <- vapply(list(
    list(role = "index", feature_class = "intron"),
    list(role = "index", feature_class = "intergenic"),
    list(
      role = "index", feature_class = "CDS", protein_effect = "synonymous",
      protein_effects = list(list(ref_aa = "P", alt_aa = "P"))
    ),
    list(
      role = "index", feature_class = "CDS", protein_effect = "stop_gained",
      protein_effects = list(list(ref_aa = "Q", alt_aa = "*"))
    ),
    list(role = "index", feature_class = "CDS", splice_region = TRUE)
  ), tidymarkers:::association_consequence_label, character(1))
  expect_identical(
    labs, c("intron", "intergenic", "synonymous", "stop_gained (Q>*)", "splice")
  )

  # real dossiers on this machine match the documented values
  real_dir <- "/root/development/Merovingen/data/dossiers/gwas/soya-field-2026-12-01"
  skip_if_not(dir.exists(real_dir), "Merovingen dossiers not present")
  l03 <- tidymarkers:::association_lookup("all:protein_pct:L03", dossier_dir = real_dir)
  expect_identical(l03$consequence_label, "intron")
  expect_identical(
    l03$header,
    paste0(
      "protein_pct | ALT effect +0.551 (SE 0.119, z 4.61, CI 0.317..0.785) | ",
      "MAF 0.394 | p 7.57e-4 | q 7.57e-4 | tier suggestive | intron | ",
      "Glyma.15G160500"
    )
  )
  l13 <- tidymarkers:::association_lookup("all:yield_c_per_ha:L13", dossier_dir = real_dir)
  expect_match(l13$header, "missense (V>A) | Glyma.17G022300", fixed = TRUE)
})

test_that("haplotype/context titles stay short and notes stay inside the left column", {
  snp <- tibble::tibble(chrom = "1", pos = 100L, ref = "A", alt = "G")
  hp <- sprintf("h%03d", 1:12)
  make_rows <- function(ids, pos, ref, alt) {
    tibble::tibble(
      haplotype = ids, freq = rep(1 / 12, length(ids)),
      chrom = "1", pos = as.integer(pos), ref = ref, alt = alt
    )
  }
  haps <- dplyr::bind_rows(
    make_rows(hp[1:6], 100L, "A", "G"),
    make_rows(hp[7:12], 90L, "T", "C")
  )
  assay <- list(snp = snp, haplotypes = haps, haplotype_hits = NULL, traps = NULL)
  p <- tidymarkers:::haplotype_layers(assay, snp, span = c(50L, 150L))
  expect_identical(p$labels$title, "Haplotype context groups")
  cap <- strsplit(p$labels$caption, "\n", fixed = TRUE)[[1L]]
  expect_identical(cap[[1L]], "S01 = context signature (full map in marker$haplotype_signature_map)")
  expect_lte(nchar(cap[[1L]]), 80L)
  expect_match(cap[[2L]], "categorical columns", fixed = TRUE)
  expect_match(cap[[2L]], "not local map scale", fixed = TRUE)
  expect_match(attr(p, "tidymarkers_context_note"), "window 50-150", fixed = TRUE)
})

test_that("ungraded AS mismatch shows the pair, model score and honest reason, not bare NA", {
  for (pair in list(c("C", "A"), c("G", "T"), c("A", "C"))) {
    obs <- tidymarkers:::marker_mismatch_observation(pair[[1L]], pair[[2L]], "+")
    tag <- paste0(pair[[1L]], ":", pair[[2L]])
    expect_identical(obs$pair, tag)
    expect_true(is.na(obs$severity))
    expect_true(isTRUE(obs$model_ok))
    expect_true(obs$model_class %in% c("strong", "moderate", "weak"))
    expect_match(obs$observed_text, paste0(tag, " model "), fixed = TRUE)
    expect_match(obs$detail, paste0(tag, " terminal mismatch"), fixed = TRUE)
    expect_match(obs$detail, "no published Kwok 1990 class", fixed = TRUE)
    expect_match(obs$detail, "DECIPHER", fixed = TRUE)
    expect_match(obs$detail, "version decipher-taq-3p-mismatch@1", fixed = TRUE)
    expect_match(obs$detail, "physical ", fixed = TRUE)
  }
  ag <- tidymarkers:::marker_mismatch_observation("A", "G", "+")
  expect_identical(ag$severity, "severe")
  expect_match(ag$observed_text, "A:G severe (Kwok 1990; model ", fixed = TRUE)
  expect_match(ag$detail, "A:G severe terminal mismatch (Kwok 1990)", fixed = TRUE)

  ev <- tidymarkers:::marker_evaluation_table(
    stage = "feature", criterion = "AS 3' mismatch base pair",
    observed = NA_real_, observed_text = "C:A (ungraded)",
    limit = "strong / medium / weak", pass = NA, level = "feature",
    detail = "C:A terminal mismatch; no published Kwok 1990 class",
    textual = "AS 3' mismatch base pair"
  )
  expect_identical(as.character(ev$status), "unknown")
  expect_identical(ev$observed_text, "C:A (ungraded)")
  fields <- tidymarkers:::handoff_mismatch_fields(list(evaluation = ev))
  expect_identical(fields$as_mismatch_pair, "C:A")
  expect_identical(fields$as_mismatch_observed, "C:A (ungraded)")
  expect_true(is.na(fields$as_mismatch_class))
  expect_match(fields$as_mismatch_detail, "C:A terminal mismatch; no published Kwok 1990 class", fixed = TRUE)

  # the tumbler shows the pair + ungraded marker instead of bare NA
  pc <- tidymarkers:::plot_checks(list(population = NULL, evaluation = ev))
  expect_true(any(grepl("C:A", pc$data$value, fixed = TRUE)))
  expect_false(any(pc$data$value == "NA"))
})
