# Cache-gated contract for the Arabidopsis 20-gene examples loader/script.

ath_cache_present <- function() {
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
  if (!file.exists(file.path(root, "dev", "ath-examples.R"))) {
    return(FALSE)
  }
  cache <- marker_cache_dir()
  genes <- c(
    "AT1G13440", "AT1G50010", "AT3G10390", "AT3G18780", "AT4G00650",
    "AT4G05320", "AT5G10140", "AT5G60390", "AT1G69120", "AT4G18960",
    "AT2G17950", "AT1G65480", "AT4G20370", "AT2G45660", "AT2G18790",
    "AT1G04400", "AT1G22770", "AT4G08150", "AT1G01040", "AT5G15800"
  )
  gene_files <- file.path(cache, paste0("arabidopsis_thaliana_", genes, ".json"))
  if (!all(file.exists(gene_files))) {
    return(FALSE)
  }
  var_files <- vapply(genes, function(id) {
    g <- tryCatch(tidymarkers::ensembl_gene(id, cache = cache), error = function(e) NULL)
    if (is.null(g)) {
      return(FALSE)
    }
    file.exists(file.path(
      cache,
      sprintf(
        "arabidopsis_thaliana_var_%s:%s-%s.json",
        sub("^Chr", "", g$chrom), g$start - 2000L, g$end + 2000L
      )
    ))
  }, logical(1))
  genome <- file.exists(file.path(cache, "Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz"))
  genome && all(file.exists(gene_files)) && all(var_files)
}

ath_examples_env <- function() {
  root <- normalizePath(testthat::test_path("..", ".."))
  script <- file.path(root, "dev", "ath-examples.R")
  if (!file.exists(script)) {
    testthat::skip("dev/ is not shipped in the installed package")
  }
  old <- setwd(root)
  on.exit(setwd(old), add = TRUE)
  withr::with_envvar(
    c(ATH_EXAMPLES_LIBRARY_ONLY = "1"),
    {
      env <- new.env(parent = globalenv())
      sys.source(script, envir = env)
      env
    }
  )
}

test_that("the 20-gene loader reads cached genes, variants and targets", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  expect_length(env$ATH_GENE_IDS, 20L)
  genes <- env$ath_load_genes()
  expect_equal(nrow(genes), 20L)
  expect_true(all(c("gene_id", "name", "chrom", "window_start", "window_end") %in% names(genes)))
  expect_identical(genes$name[genes$gene_id == "AT1G13440"], "GAPC2")

  v <- env$ath_gene_variants("AT4G00650")
  expect_true(nrow(v) > 0L)
  expect_true(all(c(
    "id", "chrom", "pos", "ref", "alt", "alt2", "variant_class", "consequence"
  ) %in% names(v)))
  expect_true(all(c("snp", "mnp", "insertion", "deletion") %in% c(
    v$variant_class, env$ath_gene_variants("AT1G01040")$variant_class
  )))

  targets <- env$ath_collect_targets(c("AT1G13440", "AT4G00650"))
  expect_true(nrow(targets) > 0L)
  target_cols <- names(targets)
  need <- c("gene_id", "chrom", "pos", "ref", "alt", "target_kind")
  expect_true(all(need %in% target_cols))
  expect_true(all(grepl("^[ACGT]+$", targets$ref)))

  plan <- env$ath_targets_syntax(targets[1L, , drop = FALSE], schemes = "kasp")
  expect_s3_class(plan, "marker_plan")
  expect_true("targets" %in% tidymarkers:::plan_layer_names(plan))
})

test_that("the examples script writes compact tables to its output path", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  out <- withr::local_tempdir()
  env$ATH_OUT <- out
  res <- suppressMessages(env$ath_main())
  expect_equal(nrow(res$genes), 20L)
  expect_true(nrow(res$targets) > 0L)
  expect_true(file.exists(file.path(out, "genes.csv")))
  expect_true(file.exists(file.path(out, "targets.csv")))
})

test_that("the cache-only loader fails clearly on a missing file", {
  env <- ath_examples_env()
  path <- tempfile(fileext = ".json")
  expect_error(
    env$ath_require_cache(path, "test record"),
    "missing cached test record"
  )
})

test_that("C1 constructs an honest multiallelic haplotype table from cached alleles", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  targets <- env$ath_collect_targets("AT1G13440")
  target <- targets[!is.na(targets$alt2), , drop = FALSE][1L, , drop = FALSE]
  haps <- env$ath_c1_haplotypes("AT1G13440", target)
  expect_true(all(c("haplotype", "freq", "chrom", "pos", "ref", "alt") %in% names(haps)))
  expect_gte(length(unique(haps$haplotype)), 3L)
  expect_true(all(is.na(haps$freq)))
  expect_true(all(c(target$alt, target$alt2) %in% haps$alt[haps$pos == target$pos]))
  groups <- haplotype_groups(haps, tibble::tibble(
    chrom = target$chrom, pos = as.integer(target$pos),
    ref = target$ref, alt = target$alt
  ), window = 50L)
  expect_equal(nrow(groups), length(unique(haps$haplotype)))
})

test_that("C3 anchors cached insertion and deletion records to the TAIR10 base", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  genome <- ath_genome()
  cand <- env$ath_c3_candidates(ids = "AT1G13440", genome = genome)
  expect_true(all(c("insertion", "deletion") %in% cand$variant_class))
  for (i in seq_len(nrow(cand))) {
    row <- cand[i, , drop = FALSE]
    obs <- as.character(genome_seq(
      genome, row$chrom, row$pos, row$pos + nchar(row$ref) - 1L
    ))
    expect_identical(toupper(obs), toupper(row$ref), info = row$variant_id)
    expect_true(nchar(row$ref) >= 1L && nchar(row$alt) >= 1L)
  }
  # insertion has anchored REF length 1; deletion has ALT length 1 and longer REF
  ins <- cand[cand$variant_class == "insertion", , drop = FALSE][1L, ]
  del <- cand[cand$variant_class == "deletion", , drop = FALSE][1L, ]
  expect_equal(nchar(ins$ref), 1L)
  expect_gt(nchar(ins$alt), nchar(ins$ref))
  expect_equal(nchar(del$alt), 1L)
  expect_gt(nchar(del$ref), nchar(del$alt))
})

test_that("C4 builds the dense window table and shared linked haplotypes honestly", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  gid <- env$ath_c4_dense_gene()
  expect_identical(gid, "AT4G20370")
  v <- env$ath_gene_variants(gid)
  target <- v[v$variant_class == "snp" & v$consequence == "missense_variant", , drop = FALSE][1L, ]
  ctx <- env$ath_c4_context(gid, target)
  expect_equal(nrow(ctx$variants), sum(v$variant_class == "snp"))
  expect_true(all(is.na(ctx$variants$pop_freq)))
  expect_true(all(c("consequence", "pop_freq") %in% names(ctx$variants)))
  at_target <- ctx$haplotypes$pos == target$pos & ctx$haplotypes$alt == target$alt
  alt_haps <- unique(ctx$haplotypes$haplotype[at_target])
  expect_gte(length(alt_haps), 2L)
  shared <- ctx$linked_picked$pos
  for (hp in alt_haps) {
    expect_true(all(shared %in% ctx$haplotypes$pos[ctx$haplotypes$haplotype == hp]))
  }
  expect_true(any(abs(shared - target$pos) > 150L))
  expect_true(all(is.na(ctx$haplotypes$freq)))
  expect_null(ctx$depth)
  expect_match(ctx$depth_note, "unavailable")
})

test_that("C2 finds real TAIR10 cross-locus exact seed hits and window sequences", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  genome <- ath_genome()
  target <- env$ath_c2_target(genome = genome)
  expect_identical(target$chrom, "Chr3")
  expect_identical(target$pos, 6476218L)
  expect_identical(target$ref, "C")
  expect_identical(target$alt, "T")
  obs <- as.character(genome_seq(genome, "Chr3", 6476218L, 6476218L))
  expect_identical(toupper(obs), "C")

  hits <- env$ath_c2_seed_hits(genome)
  expect_true(all(c("Chr1", "Chr2") %in% hits$chrom))
  expect_true(any(hits$chrom == "Chr1" & hits$pos == 18217304L))
  expect_true(any(hits$chrom == "Chr2" & hits$pos == 15780894L))
  self <- hits$chrom == "Chr3" & hits$pos >= 6472710L & hits$pos <= 6479204L
  expect_false(any(self))

  traps <- env$ath_c2_traps(genome, hits)
  expect_true(all(c("homolog_id", "chrom", "start", "end", "sequence") %in% names(traps)))
  expect_true(all(nchar(traps$sequence) == 201L))
  expect_match(attr(traps, "method"), "exact 18-mer seed scan", fixed = TRUE)
  expect_match(attr(traps, "method"), "seed_pos-100", fixed = TRUE)
  expect_true(all(c("Chr1", "Chr2") %in% traps$chrom))
  for (i in seq_len(nrow(traps))) {
    expect_identical(
      traps$sequence[[i]],
      as.character(genome_seq(genome, traps$chrom[[i]], traps$start[[i]], traps$end[[i]]))
    )
  }
})

test_that("C5 loads the cached 70 kb region and selects real depth-marked targets", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  reg <- env$ath_c5_region("chr4_230k_300k")
  expect_identical(reg$chrom, "Chr4")
  expect_equal(reg$end - reg$start + 1L, 70001L)
  v <- env$ath_region_variants(reg)
  expect_equal(nrow(v), 6874L)
  ctx <- env$ath_c5_context(env$ath_c5_eligible(v))
  expect_true(all(grepl("^[ACGT]+$", ctx$ref)))
  expect_true(all(grepl("^[ACGT]+$", ctx$alt)))

  picked <- env$ath_c5_pick(v, n = 2L)
  expect_equal(nrow(picked), 2L)
  expect_equal(anyDuplicated(picked$pos), 0L)
  expect_true(all(picked$id %in% v$id))

  genome <- ath_genome()
  plan <- marker_plan(
    genome,
    region = as.data.frame(reg[, c("chrom", "start", "end")])
  ) + marker_context(variants = ctx)
  tg <- region_targets(plan)
  expect_gt(nrow(tg), 5000L)
  expect_false(exists("ath_c5_depth", envir = env, inherits = FALSE))
})

test_that("C2 target-scoped trap plans key sets by target label and policy", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  genome <- ath_genome()
  target <- env$ath_c2_target(genome = genome)
  sibling <- env$ath_c2_sibling(genome = genome)
  traps <- env$ath_c2_traps(genome, env$ath_c2_seed_hits(genome))
  sets <- list(traps, traps[0L, , drop = FALSE])
  names(sets) <- c(target$label, sibling$label)
  plan <- env$ath_c2_scoped_plan(
    genome, list(target, sibling), sets,
    policy = "reject"
  )
  expect_s3_class(plan, "marker_plan")
  expect_identical(names(plan$traps), c(target$label, sibling$label))
  expect_equal(nrow(plan$traps[[target$label]]), nrow(traps))
  expect_equal(nrow(plan$traps[[sibling$label]]), 0L)
  expect_identical(plan$trap_policy, "reject")
})

test_that("C6 picks real cached coding missense SNPs for FLC, DCL1 and FRI", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  genome <- ath_genome()
  targets <- dplyr::bind_rows(lapply(
    c("AT5G10140", "AT1G01040", "AT4G00650"),
    function(id) env$ath_c6_target(id, genome = genome)
  ))
  expect_equal(nrow(targets), 3L)
  expect_identical(targets$gene_name, c("FLC", "DCL1", "FRI"))
  expect_true(all(targets$variant_class == "snp"))
  expect_true(all(grepl("^[ACGT]$", targets$ref)))
  expect_true(all(grepl("^[ACGT]$", targets$alt)))
  for (i in seq_len(nrow(targets))) {
    obs <- as.character(genome_seq(genome, targets$chrom[[i]], targets$pos[[i]], targets$pos[[i]]))
    expect_identical(toupper(obs), targets$ref[[i]])
    v <- env$ath_gene_variants(targets$gene_id[[i]])
    expect_true(targets$variant_id[[i]] %in% v$id)
  }
})

test_that("C7 target table holds a real cached MNP, transition, transversion and degenerate site", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  genome <- ath_genome()
  targets <- env$ath_c7_targets(genome = genome)
  expect_equal(nrow(targets), 4L)
  expect_true("mnp" %in% targets$variant_class)
  deg <- targets[!is.na(targets$alt2), , drop = FALSE]
  expect_equal(nrow(deg), 1L)
  expect_equal(deg$alt2, "T")
  expect_true("degenerate" %in% marker_site_class(deg$ref, c(deg$alt, deg$alt2))$class)
  snp <- targets[targets$variant_class == "snp" & is.na(targets$alt2), , drop = FALSE]
  transition <- (snp$ref %in% c("A", "G")) == (snp$alt %in% c("A", "G"))
  expect_true(any(transition))
  expect_true(any(!transition))
  expect_equal(variant_type("AT", "GT"), "MNP")
})

test_that("all20 target selection covers every named gene with a cached biallelic SNP", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  env <- ath_examples_env()
  targets <- dplyr::bind_rows(lapply(
    env$ATH_GENE_IDS,
    function(id) env$ath_all20_target(id)
  ))
  expect_equal(nrow(targets), 20L)
  expect_setequal(targets$gene_id, env$ATH_GENE_IDS)
  expect_true(all(targets$variant_class == "snp"))
  expect_true(all(is.na(targets$alt2)))
  expect_true(all(grepl("^[ACGT]$", targets$ref)))
  expect_true(all(grepl("^[ACGT]$", targets$alt)))
})

ath_out_dir <- function() {
  root <- normalizePath(testthat::test_path("..", ".."))
  file.path(root, "dev", "out", "ath-examples")
}

ath_out_csv <- function(name) {
  path <- file.path(ath_out_dir(), name)
  skip_if_not(file.exists(path), paste("run the ath-examples scenario for", name))
  utils::read.csv(path, stringsAsFactors = FALSE)
}

test_that("evaluation failure cause names the failing checks", {
  env <- ath_examples_env()
  marker <- list(evaluation = tibble::tibble(
    criterion = c("AS GC", "COM Tm", "unknown"),
    observed = c(0.37, 60, NA_real_),
    limit = c("[0.4, 0.6]", "[58, 63]", "<= 0"),
    pass = c(FALSE, TRUE, NA),
    status = c("fail", "pass", "unknown")
  ))
  cause <- env$ath_eval_fail_cause(marker)
  expect_match(cause, "AS GC = 0.37", fixed = TRUE)
  expect_false(grepl("COM Tm", cause, fixed = TRUE))
  expect_true(is.na(env$ath_eval_fail_cause(list(evaluation = NULL))))
  expect_true(is.na(env$ath_eval_fail_cause(list(evaluation = tibble::tibble()))))
})

test_that("C2 scenario outputs record policy verdicts and target-scoped causes", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  pol <- ath_out_csv("c2_policies.csv")
  expect_setequal(pol$policy, c("reject", "penalise", "report"))
  expect_identical(pol$verdict[pol$policy == "reject"], "fail")
  expect_false(pol$ok[pol$policy == "reject"])
  expect_identical(pol$verdict[pol$policy == "penalise"], "warn")
  expect_true(pol$ok[pol$policy == "penalise"])
  expect_identical(pol$verdict[pol$policy == "report"], "pass")
  expect_true(pol$ok[pol$policy == "report"])
  expect_true(all(pol$trap_hits_n[pol$policy %in% c("penalise", "report")] > 0L))

  scoped <- ath_out_csv("c2_target_scoped.csv")
  own <- scoped[scoped$plan_case == "own_set_vs_empty_set" & scoped$trap_scope == "target", ]
  empty <- scoped[scoped$plan_case == "own_set_vs_empty_set" & scoped$trap_scope == "empty", ]
  unchecked <- scoped[scoped$plan_case == "own_set_vs_no_set" & scoped$trap_scope == "unchecked", ]
  expect_identical(own$verdict, "fail")
  expect_identical(empty$verdict, "unknown")
  expect_match(empty$cause, "declared set is empty", fixed = TRUE)
  expect_identical(unchecked$verdict, "pass")

  sys <- ath_out_csv("c2_design_system.csv")
  alt <- sys[sys$role == "alt", , drop = FALSE]
  expect_identical(alt$verdict[alt$policy == "reject"], "fail")
  expect_true(alt$ok[alt$policy == "penalise"])
  expect_identical(alt$marker_verdict[alt$policy == "penalise"], "warn")
  expect_true(alt$ok[alt$policy == "report"])
  expect_identical(alt$marker_verdict[alt$policy == "report"], "pass")
})

test_that("C5 scenario outputs record region targets, failure cause and linkage", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  sm <- ath_out_csv("c5_region_summary.csv")
  expect_equal(nrow(sm), 2L)
  expect_identical(sm$targets_found, c(6219L, 4364L))
  expect_true(all(grepl("unavailable", sm$depth_note, fixed = TRUE)))

  des <- ath_out_csv("c5_region_designs.csv")
  expect_equal(sum(des$ok), 3L)
  failed <- des[!des$ok, , drop = FALSE]
  expect_identical(failed$target, "Chr4:230003 A>G")
  expect_match(failed$cause, "No AS primer survived", fixed = TRUE)
  linked <- des[des$target == "Chr5:3150019 A>T", , drop = FALSE]
  expect_identical(linked$linked_positions, "3150040;3150050;3150232")
  expect_identical(linked$linked_offsets, "172;182")
  expect_equal(linked$linked_baked, 2L)
  expect_equal(linked$linked_skipped, 1L)

  sys <- ath_out_csv("c5_design_system.csv")
  alt <- sys[sys$role == "alt", , drop = FALSE]
  expect_true(alt$ok)
  expect_identical(alt$verdict, "warn")
  expect_identical(alt$marker_verdict, "pass")
  rr <- ath_out_csv("c5_region_results.csv")
  expect_equal(nrow(rr), 0L)
})

test_that("C6 scenario outputs cover 17 chemistries with causes on failures", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  sys <- ath_out_csv("c6_system.csv")
  expect_equal(nrow(sys), 102L)
  expect_equal(sort(unique(sys$scheme)), sort(tidymarkers::marker_schemes()$scheme))
  expect_setequal(unique(sys$gene_name), c("FLC", "DCL1", "FRI"))
  bad <- sys[!sys$ok, , drop = FALSE]
  expect_true(all(!is.na(bad$cause) & nzchar(bad$cause)))
  asq <- sys[sys$gene_name == "FLC" & sys$scheme == "asq" & sys$role == "alt", , drop = FALSE]
  expect_true(asq$ok)
  expect_identical(asq$verdict, "fail")
  expect_identical(asq$marker_verdict, "pass")
  expect_match(asq$cause, "evaluation fail:", fixed = TRUE)
  expect_match(asq$cause, "AS GC", fixed = TRUE)
  expect_match(asq$cause, "off-target seed-mismatch sites", fixed = TRUE)
  mats <- ath_out_csv("c6_matrices.csv")
  expect_true(nrow(mats) > 0L)
  notes <- ath_out_csv("c6_matrix_notes.csv")
  expect_true(any(notes$shared_com %in% TRUE))
  summary <- ath_out_csv("c6_summary.csv")
  expect_true(all(summary$n_chemistries == 17L))
})

test_that("C7 and all20 scenario outputs record extras and verdicts", {
  skip_if_not(ath_cache_present(), "Arabidopsis example cache is cold")
  tg <- ath_out_csv("c7_targets.csv")
  mnp <- tg[tg$variant_class == "mnp", , drop = FALSE]
  expect_equal(nrow(mnp), 1L)
  expect_false(mnp$ok)
  expect_match(mnp$cause, "No AS primer survived", fixed = TRUE)
  expect_true(all(tg$ok[tg$variant_class == "snp"]))
  deg <- tg[!is.na(tg$alt2), , drop = FALSE]
  expect_equal(deg$site_class, "degenerate")
  expect_equal(deg$site_code, "K")
  expect_true(all(grepl("[ACGT]{18,}K$", deg$alt_degen)))

  panel <- ath_out_csv("c7_panel.csv")
  expect_true(all(panel$ok))
  expect_true(all(panel$one_pot_unassigned == 0L))
  tubes <- ath_out_csv("c7_tubes.csv")
  expect_equal(nrow(tubes), 3L)
  expect_true(all(tubes$pass))
  dimer <- ath_out_csv("c7_dimer.csv")
  expect_true(nrow(dimer) > 0L)
  expect_true(all(dimer$pass))
  figs <- ath_out_csv("c7_figures.csv")
  expect_equal(nrow(figs), 2L)
  expect_true(all(figs$ok & figs$bytes > 0))

  all20 <- ath_out_csv("all20_genes.csv")
  expect_equal(nrow(all20), 20L)
  expect_true(all(all20$ok))
  expect_identical(sort(unique(all20$gene_name)), sort(c(
    "GAPC2", "TUA2", "FLD", "ACT2", "FRI", "UBQ10", "FLC", "EF-Tu",
    "AP1", "AG", "WUS", "FT", "TSF", "SOC1", "PHYB", "CRY2", "GI",
    "KNAT1", "DCL1", "SEP1"
  )))
})
