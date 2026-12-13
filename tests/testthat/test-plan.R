# The layered plan grammar: build with +, solve, tubes, plot, export.
# Solved against the bundled, real Arabidopsis example panel (marker_example()).

# The shipped panel needs the TAIR10 genome; use it when it is cached, otherwise
# skip -- a synthetic genome would not exercise the real targets, and a test
# must never download (helper-demo-cache.R).
# The TAIR10 genome is ~35 MB compressed: read it once per file, not once per plan.
example_genome <- local({
  value <- NULL
  function() {
    if (is.null(value)) {
      if (!demo_cache_warm("genome")) {
        return(NULL)
      }
      value <<- ath_genome()
    }
    value
  }
})

example_plan <- function(ids = c("ENSVATH01332998", "ENSVATH02162468"), preset = "kasp") {
  ex <- marker_example()
  ex <- ex[ex$id %in% ids, , drop = FALSE]
  genome <- example_genome()
  if (is.null(genome) || !nrow(ex)) {
    return(NULL)
  }
  marker_plan(genome) + marker_targets(data = ex) + marker_tech(preset = preset)
}

# Solving is deterministic, and every report/plot test needs the same solved
# panel.  Solve it once so the tests assert the same design without repeating
# the search (and keep its cache for the cache-reuse test).
solved_example <- local({
  value <- NULL
  function() {
    if (is.null(value)) {
      plan <- example_plan()
      if (is.null(plan)) {
        return(NULL)
      }
      value <<- suppressWarnings(
        marker_solve(plan, flank = 150L, cores = 1L, progress = FALSE)
      )
    }
    value
  }
})

# a tiny stand-in genome for the pure-logic layers (nothing is designed)
dummy_plan <- function() {
  marker_plan(Biostrings::DNAStringSet(c(Chr1 = "ACGTACGTACGTACGT")))
}

test_that("the real example panel targets carry id labels and their alt2", {
  ex <- marker_example()
  p <- dummy_plan() + marker_targets(data = ex)
  expect_equal(nrow(p$targets), nrow(ex))
  expect_identical(p$targets$label, ex$id)
  expect_true(all(c("label", "chrom", "pos", "ref", "alt", "alt2", "type") %in% names(p$targets)))
  # the multi-allelic target keeps its second ALT
  multi <- ex$id[ex$type == "SNP" & !is.na(ex$alt2)][1L]
  expect_false(is.na(p$targets$alt2[p$targets$label == multi]))
})

test_that("a multi-allelic site is declarable in the grammar form (1602)", {
  p <- dummy_plan() +
    marker_targets(chrom = "Chr1", pos = 4L, ref = "T", alt = "a", alt2 = "c")
  expect_identical(p$targets$alt, "A")
  expect_identical(p$targets$alt2, "C") # upper-cased like `alt`
  alts <- marker_snp_alts(target_snp(p$targets[1L, ]))
  expect_setequal(alts$alts_in, c("A", "C"))
  expect_true(alts$degenerate)
  # a single-allelic target leaves `alt2` absent, not filled with the REF
  one <- dummy_plan() +
    marker_targets(chrom = "Chr1", pos = 4L, ref = "T", alt = "A")
  expect_true(is.na(one$targets$alt2))
})

test_that("a target row needs a chromosome and a positive POS", {
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = 0L, ref = "A", alt = "G"),
    "positive integer `pos`.*row 1 is 0"
  )
  expect_error(
    dummy_plan() +
      marker_targets(chrom = "Chr1", pos = NA_integer_, ref = "A", alt = "G"),
    "positive integer `pos`.*row 1 is NA"
  )
  expect_error(
    dummy_plan() +
      marker_targets(chrom = NA_character_, pos = 4L, ref = "A", alt = "G"),
    "no chromosome name"
  )
  # a fraction used to be truncated to a locus nobody named
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = 250.9, ref = "A", alt = "G"),
    "positive integer `pos`.*row 1 is 250.9"
  )
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = Inf, ref = "A", alt = "G"),
    "positive integer `pos`.*row 1 is Inf"
  )
  # a non-number used to reach round() and raise a base R error instead
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = "abc", ref = "A", alt = "G"),
    "positive integer `pos`.*row 1 is abc"
  )
  # a data table goes through the same admission, not only the grammar form
  expect_error(
    dummy_plan() + marker_targets(data = tibble::tibble(
      chrom = "Chr1", pos = -1L, ref = "A", alt = "G"
    )),
    "positive integer `pos`"
  )
  expect_error(
    dummy_plan() + marker_targets(data = tibble::tibble(
      chrom = "Chr1", pos = 250.9, ref = "A", alt = "G"
    )),
    "positive integer `pos`.*row 1 is 250.9"
  )
})

test_that("a target needs two DNA alleles that differ", {
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = 4L, ref = "A", alt = "A"),
    "`ref` equal to `alt`"
  )
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = 4L, ref = "A", alt = ""),
    "needs DNA alleles in `ref` and `alt`"
  )
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = 4L, ref = "A", alt = NA),
    "needs DNA alleles in `ref` and `alt`"
  )
  expect_error(
    dummy_plan() + marker_targets(chrom = "Chr1", pos = 4L, ref = "XYZ", alt = "G"),
    "needs DNA alleles in `ref` and `alt`"
  )
  expect_error(
    dummy_plan() +
      marker_targets(chrom = "Chr1", pos = 4L, ref = "A", alt = "G", alt2 = "A?"),
    "`alt2` = A\\?"
  )
})

test_that("a plan composes in layers with + and prints without solving", {
  p <- dummy_plan() +
    marker_targets(chrom = "Chr1", pos = 4L, ref = "T", alt = "A") +
    marker_context(variants = tibble::tibble(chrom = "Chr1", pos = 6L, alt = "G"))
  expect_s3_class(p, "marker_plan")
  expect_equal(nrow(p$targets), 1L)
  expect_output(print(p), "marker_plan")
  expect_error(p + 1, "layer")
})

test_that("legacy marker_context() calls still build a plan layer", {
  v <- tibble::tibble(chrom = "Chr1", pos = 6L, alt = "G")
  h <- tibble::tibble(
    haplotype = "H1", freq = 1, chrom = "Chr1", pos = 6L, ref = "C", alt = "G"
  )
  layer <- marker_context(variants = v, haplotypes = h)
  expect_true(inherits(layer, "marker_layer"))
  p <- dummy_plan() + layer
  expect_identical(p$variants, v)
  expect_identical(p$haplotypes, h)
})

test_that("marker_tech orders schemes cheapest-first and honours exclude", {
  p <- dummy_plan() + marker_tech(preset = "kasp")
  s <- plan_schemes(p)
  expect_identical(s[1L], "kasp")
  expect_false(is.unsorted(unname(KASP_TECH_COSTS[s])))
  p2 <- dummy_plan() + marker_tech(preset = "lab", exclude = "caps")
  expect_false("caps" %in% plan_schemes(p2))
  expect_true("hrm" %in% plan_schemes(p2))
})

test_that("the default Omsk plan is KASP-only and carries no linked target", {
  p <- dummy_plan() + marker_tech(schemes = "kasp")
  expect_identical(plan_schemes(p), "kasp")
  # linked targets are opt-in: the plan has no linked layer until a caller adds
  # one, and the terminal design stays on the lead SNP
  expect_false("linked" %in% names(p))
  expect_false("linked" %in% tidymarkers:::plan_layer_names(p))
})

test_that("marker_costs overrides merge over the defaults", {
  expect_identical(marker_costs(), tidymarkers:::KASP_TECH_COSTS)
  c1 <- marker_costs(hrm = 1.2)
  expect_equal(unname(c1[["hrm"]]), 1.2)
  expect_equal(unname(c1[["kasp"]]), 1)
  expect_error(marker_costs(1), "named")
  expect_error(marker_costs(hmr = 2), "Unknown chemistry cost.*hmr")
  expect_error(marker_costs(hrm = -1), "non-negative")
  expect_error(marker_costs(hrm = NA_real_), "finite")
  expect_error(marker_costs(hrm = "1"), "finite")
})

test_that("a tech layer refuses a malformed cost vector", {
  expect_error(marker_tech(costs = c(1, 2)), "named numeric")
  expect_error(marker_tech(costs = c(hmr = 1)), "Unknown chemistry cost")
  expect_error(marker_tech(costs = c(kasp = -1)), "non-negative")
  expect_error(marker_tech(costs = c(kasp = NA_real_)), "finite")
})

test_that("a region expands only to its in-block variants and sweeps them", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 40L)))
  variants <- tibble::tibble(
    chrom = "Chr1", pos = c(20L, 40L, 140L),
    ref = "T", alt = c("G", "C", "A")
  )
  region <- GenomicRanges::GRanges("Chr1", IRanges::IRanges(10L, 60L))
  p <- marker_plan(genome, region = region) +
    marker_context(variants = variants) +
    marker_tech(schemes = "kasp")
  expect_equal(p$region$start, 10L)
  expect_output(print(p), "region: Chr1:10-60")
  tg <- region_targets(p)
  expect_setequal(tg$pos, c(20L, 40L))
  expect_true(all(tg$type == "region"))
  # seed the cache so the sweep is checked without running a designer
  cache <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(tg))) {
    assign(
      paste(target_key(tg[i, , drop = FALSE]), "kasp", "", sep = "||"),
      marker_doomed("test", "as", tg[i, , drop = FALSE], NULL),
      envir = cache
    )
  }
  solved <- marker_solve(p, cache = cache, progress = FALSE)
  expect_setequal(solved$report$pos, c(20L, 40L))
  expect_false(140L %in% solved$report$pos)
  # a region with no variant in it is an error, never an empty sweep
  empty <- marker_plan(
    genome,
    region = GenomicRanges::GRanges("Chr1", IRanges::IRanges(100L, 120L))
  ) + marker_context(variants = variants)
  expect_error(region_targets(empty), "No variant")
  # and a region without context is refused
  bare <- marker_plan(genome, region = region)
  expect_error(region_targets(bare), "variant context")
  # an empty chromosome name is not a region on the unnamed sequence
  expect_error(
    tidymarkers:::normalise_region(list(chrom = "", start = 1L, end = 10L)),
    "valid 1-based"
  )
  # a fractional bound is not a coordinate: as.integer() used to shift it
  expect_error(
    tidymarkers:::normalise_region(list(chrom = "Chr1", start = 10.5, end = 20L)),
    "whole"
  )
  expect_error(
    tidymarkers:::normalise_region(list(chrom = "Chr1", start = 10L, end = "20.5")),
    "whole"
  )
})

test_that("a solved region carries a haplotype -> signal table inside the block", {
  W <- withr::with_seed(4L, paste(sample(c("A", "C", "G", "T"), 500L, TRUE), collapse = ""))
  ref <- function(p) substring(W, p, p)
  alt_of <- function(p) setdiff(c("A", "C", "G", "T"), ref(p))[1L]
  genome <- Biostrings::DNAStringSet(c(Chr1 = W))
  snp <- tibble::tibble(
    chrom = "Chr1", pos = 250L, ref = ref(250L), alt = alt_of(250L)
  )
  haps <- tibble::tibble(
    haplotype = c("H1", "H2", "H2", "H3", "H3", "H2"),
    freq = c(0.5, 0.3, 0.3, 0.2, 0.2, 0.3),
    chrom = "Chr1", pos = c(240L, 250L, 260L, 250L, 260L, 400L),
    ref = c(ref(240L), ref(250L), ref(260L), ref(250L), ref(260L), ref(400L)),
    alt = c("A", alt_of(250L), "A", alt_of(250L), "A", alt_of(400L))
  )
  region <- GenomicRanges::GRanges("Chr1", IRanges::IRanges(200L, 300L))
  plan <- marker_plan(genome, region = region) +
    marker_context(haplotypes = haps) +
    marker_tech(schemes = "kasp")
  tg <- region_targets(plan)
  # the out-of-block variant is never a target
  expect_setequal(tg$pos, c(240L, 250L, 260L))
  # seed a haplotype-aware winner for the target and a doomed marker elsewhere
  hv <- haplotype_variants(haps, snp)
  hits <- haplotype_hits(haps, snp, as_start = 235L, as_end = 255L, alt_hap = hv$alt)
  winner <- structure(list(haplotype_hits = hits), class = c("marker_assay", "marker"))
  cache <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(tg))) {
    m <- if (tg$pos[[i]] == 250L) {
      winner
    } else {
      marker_doomed("test", "as", tg[i, , drop = FALSE], NULL)
    }
    assign(paste(target_key(tg[i, , drop = FALSE]), "kasp", "", sep = "||"), m, envir = cache)
  }
  solved <- marker_solve(plan, cache = cache, progress = FALSE)
  sig <- solved$signals
  expect_true(all(c(
    "target", "haplotype", "target_allele", "primer", "signal",
    "within_phased_block"
  ) %in% names(sig)))
  expect_true(nrow(sig) > 0L)
  expect_true(all(nzchar(sig$signal)))
  expect_true(all(sig$within_phased_block))
  expect_setequal(sig$haplotype, c("H1", "H2", "H3"))
  # the artefact carries the table, with a non-empty signal column
  art <- marker_artefact(solved, dir = withr::local_tempdir())
  path <- fs::path(art$dir, "signals.csv")
  expect_true(fs::file_exists(path))
  back <- readr::read_csv(path, show_col_types = FALSE)
  expect_true("signal" %in% names(back))
  expect_true(all(nzchar(back$signal)))
  expect_identical(art$manifest$counts$signals, nrow(back))
})

test_that("marker_solve designs the real example targets and reports", {
  skip_if_no_oligoarrayaux()
  solved <- solved_example()
  skip_if(is.null(solved), "TAIR10 genome not available")
  expect_s3_class(solved, "marker_solved")
  expect_equal(nrow(solved$report), 2L)
  # ENSVATH01332998 carries a primer with a second exact genome match on
  # TAIR10, but the second site does not pair into an amplicon at the gate
  # radius, so the pair-level gate no longer dooms it; both targets design.
  expect_equal(solved$report$ok, c(TRUE, TRUE))
  expect_true(all(c("label", "scheme", "cost", "ok", "tried", "marker") %in% names(solved$report)))
  expect_output(print(solved), "marker_solved")
  expect_gte(nrow(solved$attempts), 2L)
})

test_that("marker_solve reuses its cache", {
  skip_if_no_oligoarrayaux()
  s1 <- solved_example()
  skip_if(is.null(s1), "TAIR10 genome not available")
  # re-solving with the cache the first solve used must return the same answer
  s2 <- suppressWarnings(
    marker_solve(s1$plan, flank = 150L, cores = 1L, progress = FALSE, cache = s1$cache)
  )
  expect_identical(s1$report$scheme, s2$report$scheme)
  expect_identical(s1$report$marker[[1L]], s2$report$marker[[1L]])
  # the second solve read the first solve's designs: the cache reports its hits
  expect_gt(attr(s2$cache, "hits"), 0L)
})

test_that("a target's design key includes alt2 and strand", {
  # two rows at one locus can ask for different designs: the allele on the other
  # strand, or a second ALT.  The de-dup/cache key must not collapse them.
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 40L)))
  tagged <- function(tag) {
    structure(list(scheme = "kasp", tag = tag), class = c("marker_assay", "marker"))
  }
  seed <- function(tg, tags) {
    cache <- new.env(parent = emptyenv())
    for (i in seq_len(nrow(tg))) {
      assign(
        paste(target_key(tg[i, , drop = FALSE]), "kasp", "", sep = "||"),
        tagged(tags[[i]]),
        envir = cache
      )
    }
    cache
  }
  base <- marker_plan(genome) + marker_tech(schemes = "kasp")
  strands <- base +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", strand = "-") +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", strand = "+")
  tg <- strands$targets
  solved <- marker_solve(strands, cache = seed(tg, c("minus", "plus")), progress = FALSE)
  expect_identical(
    unname(vapply(solved$report$marker, function(m) m$tag, character(1))),
    c("minus", "plus")
  )
  multi <- base +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", alt2 = "A") +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G")
  tg <- multi$targets
  solved <- marker_solve(multi, cache = seed(tg, c("multi", "single")), progress = FALSE)
  expect_identical(
    unname(vapply(solved$report$marker, function(m) m$tag, character(1))),
    c("multi", "single")
  )
  # the same row twice is still one design, not two solves
  twice <- base +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G") +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G")
  tg <- twice$targets
  solved <- marker_solve(twice, cache = seed(tg, c("b", "b")), progress = FALSE)
  expect_identical(
    unname(vapply(solved$report$marker, function(m) m$tag, character(1))),
    c("b", "b")
  )
})

test_that("a target strand outside the two-value set is refused", {
  # The orientation branch read "not '-'" as plus, so a typed "x", a blank or an
  # NA from a join designed on the plus-strand alleles while the row said minus.
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 40L)))
  base <- marker_plan(genome) + marker_tech(schemes = "kasp")
  for (s in list("x", "", NA_character_, "minus")) {
    expect_error(
      base + marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", strand = s),
      "strand"
    )
  }
  table_row <- data.frame(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", strand = "minus")
  expect_error(base + marker_targets(table_row), "strand")
  # designers reach the orientation step without a plan
  snp <- tibble::tibble(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", strand = "x")
  expect_error(tidymarkers:::normalise_locus_strand(snp), "strand")
  plus <- tibble::tibble(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", strand = "+")
  expect_identical(tidymarkers:::normalise_locus_strand(plus)$strand, "+")
  minus <- tibble::tibble(chrom = "Chr1", pos = 20L, ref = "T", alt = "G", strand = "-")
  expect_identical(tidymarkers:::normalise_locus_strand(minus)$ref, "A")
})

test_that("marker_primers pulls the oligos out of a solved marker", {
  skip_if_no_oligoarrayaux()
  solved <- solved_example()
  skip_if(is.null(solved), "TAIR10 genome not available")
  pm <- marker_primers(solved$report$marker[[which(solved$report$ok)[1L]]])
  expect_true(all(c("AS_ref", "AS_alt", "COM") %in% names(pm)))
  expect_true(all(nzchar(pm)))
})

test_that("marker_tubes screens every pair of solved markers", {
  skip_if_no_oligoarrayaux()
  solved <- solved_example()
  skip_if(is.null(solved), "TAIR10 genome not available")
  tb <- marker_tubes(solved)
  expect_true(all(c("a", "b", "n_pairs", "worst_run", "pass") %in% names(tb)))
  expect_equal(nrow(tb), 1L) # both targets design, so there is one pair
})

test_that("marker_plot and marker_export work off a solved plan", {
  skip_if_no_oligoarrayaux()
  skip_if_not_installed("ggplot2")
  solved <- solved_example()
  skip_if(is.null(solved), "TAIR10 genome not available")
  expect_s3_class(marker_plot(solved), "ggplot")
  dir <- withr::local_tempdir()
  marker_export(solved, dir = dir)
  for (f in c(
    "markers.csv", "attempts.csv", "primers.csv", "solved.rds",
    # the artefact sidecars: the manifest, the decision log, the gate table
    "artefact.json", "decisions.csv", "checks.csv", "targets.csv"
  )) {
    expect_true(fs::file_exists(fs::path(dir, f)), info = f)
  }
  expect_true("solved.rds" %in% list.files(dir))
})

# --- the artefact (YP3): provenance, decisions, replay ----------------------
# A synthetic poly-A reference, so the rejection path runs without OligoArrayAux,
# the TAIR10 download or a full chemistry ladder: every candidate is doomed by
# the GC filter, which is exactly the row a decision log must never leave blank.
rejected_solve <- local({
  value <- NULL
  function() {
    if (is.null(value)) {
      genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("A", 600L)))
      plan <- marker_plan(genome) +
        marker_targets(chrom = "Chr1", pos = 300L, ref = "A", alt = "G") +
        marker_tech(schemes = "kasp")
      value <<- suppressWarnings(
        marker_solve(plan, min_disc = 0.4, progress = FALSE)
      )
    }
    value
  }
})

test_that("a knob that differs from the designer default is its own manifest field", {
  ov <- artefact_overrides(list(min_disc = 0.4, flank = 150L, cores = 1L), "kasp")
  expect_equal(ov$argument, "min_disc")
  expect_equal(ov$default[[1L]], 0.5)
  expect_true(ov$overridden[[1L]])
  # a knob is compared only against the scheme that declares it: `probe_gc` is
  # a dPCR argument, so KASP is not reported as having left it alone
  one <- artefact_overrides(list(probe_gc = 0.5), c("kasp", "dpcr"))
  expect_equal(unique(one$scheme), "dpcr")
  # a knob no designer declares is kept, with an unknown default, so a typo
  # shows up in the manifest instead of silently changing nothing
  odd <- artefact_overrides(list(not_a_knob = 1), "kasp")
  expect_equal(odd$argument, "not_a_knob")
  expect_true(is.na(odd$default[[1L]]))
  expect_true(is.na(odd$scheme[[1L]]))
})

test_that("the artefact records its inputs, its id and every rejection's reason", {
  solved <- rejected_solve()
  art <- marker_artefact(solved, dir = withr::local_tempdir())
  expect_s3_class(art, "marker_artefact")
  expect_match(art$id, "^[0-9a-f]{64}$")
  m <- art$manifest
  expect_identical(m$schema, "tidymarkers/artefact@2")
  expect_equal(m$counts$targets, 1L)
  expect_equal(m$counts$rejected, 1L)
  # the reference is named and hashed, and an installed engine is never dropped
  expect_equal(m$inputs[[1L]]$role, "genome")
  expect_true(nzchar(m$inputs[[1L]]$sha256))
  expect_identical(names(m$engine_stamp), marker_engine_names)
  # every rejected candidate says why, and at which stage
  dec <- art$decisions
  expect_true(nrow(dec) >= 1L)
  rej <- dec[dec$outcome == "rejected", , drop = FALSE]
  expect_true(all(nzchar(rej$reason)))
  expect_true(all(nzchar(rej$stage)))
  # the override travels as a field of its own, not buried in `parameters`
  ov <- jsonlite::fromJSON(fs::path(art$dir, "artefact.json"), simplifyVector = FALSE)$overrides
  expect_equal(purrr::map_chr(ov, "argument"), "min_disc")
  expect_equal(purrr::map_dbl(ov, "value"), 0.4)
  # Z7.6: a snp design places no deliberate mismatch, so the limitation list is
  # present and empty - the field never claims a mechanism the design lacks
  expect_true("limitations" %in% names(m))
  expect_length(m$limitations, 0L)
  js <- jsonlite::fromJSON(fs::path(art$dir, "artefact.json"), simplifyVector = FALSE)
  expect_identical(js$limitations, list())
})

test_that("a decision row is chosen only for its own target's winner", {
  # the attempt matrix is longer than the report (one row per target), so the
  # `chosen` flag must be built per target: a recycled report vector would mark
  # a different target's row
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 40L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G") +
    marker_targets(chrom = "Chr1", pos = 40L, ref = "T", alt = "C") +
    marker_tech(schemes = c("kasp", "caps"))
  tg <- plan$targets
  cache <- new.env(parent = emptyenv())
  winner <- structure(list(scheme = "kasp"), class = c("marker_assay", "marker"))
  assign(paste(target_key(tg[1L, , drop = FALSE]), "kasp", "", sep = "||"), winner, envir = cache)
  assign(
    paste(target_key(tg[2L, , drop = FALSE]), "kasp", "", sep = "||"),
    marker_doomed("no AS primer passed", "as", tg[2L, , drop = FALSE], NULL),
    envir = cache
  )
  solved <- structure(
    list(
      report = tibble::tibble(
        label = tg$label, chrom = tg$chrom, pos = tg$pos, ref = tg$ref,
        alt = tg$alt, type = tg$type, scheme = c("kasp", NA_character_),
        cost = c(1, NA), ok = c(TRUE, FALSE), tried = c("kasp", "snp, caps"),
        marker = list(winner, NULL)
      ),
      attempts = tibble::tibble(
        label = c(tg$label[1L], tg$label[2L], tg$label[2L]),
        scheme = c("kasp", "kasp", "caps"), cost = c(1, 1, 10),
        ok = c(TRUE, FALSE, FALSE)
      ),
      plan = plan, schemes = c("kasp", "caps"), cache = cache, knobs = list()
    ),
    class = "marker_solved"
  )
  dec <- artefact_decisions(solved)
  expect_equal(nrow(dec), 3L)
  expect_equal(sum(dec$chosen), 1L)
  expect_identical(dec$target[dec$chosen], as.character(tg$label[1L]))
  expect_true(all(nzchar(dec$reason[!dec$chosen])))
  expect_identical(dec$stage[!dec$chosen][[1L]], "as")
  # YP4: an agent reads the outcome as typed columns, never as prose to parse
  expect_true(all(c("outcome", "verdict", "relaxed", "violated", "risk") %in% names(dec)))
  expect_type(dec$outcome, "character")
  expect_true(all(c("chosen", "rejected") %in% dec$outcome))
  expect_true(all(dec$outcome != ""))
})

test_that("a scheme whose design errors is an attempt row that carries the cause (ZY2)", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("ACGT", 40L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = 20L, ref = "T", alt = "G") +
    marker_tech(schemes = c("kasp", "caps"))
  # the real snp designer runs (it rejects this tiny locus); the caps designer
  # errors.  A faulty engine now reaches the report as a message instead of
  # vanishing into a NULL
  testthat::local_mocked_bindings(
    design_caps_marker_engine = function(...) stop("Tm engine exploded"),
    .package = "tidymarkers"
  )
  solved <- suppressWarnings(marker_solve(plan, flank = 100L, progress = FALSE))
  a <- solved$attempts
  expect_equal(nrow(a), 2L)
  # a rejected design is not an error: it carries its own cause, not the message
  expect_false(a$ok[a$scheme == "kasp"])
  expect_false(is.na(a$cause[a$scheme == "kasp"]))
  caps <- a[a$scheme == "caps", , drop = FALSE]
  expect_equal(nrow(caps), 1L)
  expect_false(caps$ok)
  expect_identical(caps$cause, "Tm engine exploded")
  # re-solve off the same cache: the message survives, it is not lost with the NULL
  again <- suppressWarnings(marker_solve(plan, flank = 100L, progress = FALSE, cache = solved$cache))
  expect_identical(again$attempts$cause, a$cause)
  # the message is written to the artefact too, as the rejection's reason
  dec <- marker_artefact(solved, dir = withr::local_tempdir())$decisions
  expect_identical(dec$reason[dec$scheme == "caps"], "Tm engine exploded")
  expect_identical(dec$stage[dec$scheme == "caps"], "design")
})

test_that("a target where every scheme fails reports every reason, one per row (ZY2)", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("A", 600L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = 300L, ref = "A", alt = "G") +
    marker_tech(costs = marker_costs(kasp = 1, caps = 2, hrm = 3)) +
    marker_tech(schemes = c("kasp", "caps", "hrm"))
  msgs <- c(kasp = "no AS primer met the Tm window", caps = "no dCAPS site", hrm = "no amplicon")
  # the message is built at call time, not when the binding is created
  fail_with <- function(scheme) {
    function(...) stop(msgs[[scheme]], call. = FALSE)
  }
  testthat::local_mocked_bindings(
    assemble_kasp_assay = fail_with("kasp"),
    design_caps_marker_engine = fail_with("caps"),
    design_hrm_marker_engine = fail_with("hrm"),
    .package = "tidymarkers"
  )
  solved <- suppressWarnings(marker_solve(plan, progress = FALSE))
  a <- solved$attempts
  # every scheme was tried, in the plan's cost order, and none was dropped
  expect_identical(a$scheme, c("kasp", "caps", "hrm"))
  expect_equal(a$cost, c(1, 2, 3))
  expect_false(any(a$ok))
  expect_identical(a$cause, unname(msgs[a$scheme]))
  expect_equal(length(unique(a$cause)), 3L)
  expect_false(solved$report$ok)
  dec <- marker_artefact(solved, dir = withr::local_tempdir())$decisions
  expect_identical(dec$reason, unname(msgs[dec$scheme]))
})

test_that("marker_replay re-runs the design and compares the verdicts", {
  solved <- rejected_solve()
  art <- marker_artefact(solved, dir = withr::local_tempdir())
  # a fresh cache: a replay that reads the original cache tests nothing
  rp <- suppressWarnings(marker_replay(art))
  expect_s3_class(rp, "marker_replay")
  expect_true(rp$inputs_match)
  expect_true(rp$match)
  expect_equal(nrow(rp$table), 1L)
  expect_identical(rp$table$recorded_verdict, rp$table$replayed_verdict)
  expect_output(print(rp), "marker_replay")
  # the id is a property of the design, not of when it was written
  again <- marker_artefact(solved, dir = withr::local_tempdir())
  expect_identical(art$id, again$id)
  # YP5: an outcome is bound to that id, not to a file path
  out <- marker_record_outcome(art, "fails", notes = "synthetic reference")
  expect_identical(out$id, art$id)
  expect_false(any(out$calibrated))
})

test_that("marker_replay carries no reserved-but-unread argument (ZV140)", {
  expect_false("tolerance" %in% names(formals(marker_replay)))
  solved <- rejected_solve()
  art <- marker_artefact(solved, dir = withr::local_tempdir())
  expect_error(
    suppressWarnings(marker_replay(art, tolerance = 1e-6)),
    "unused argument"
  )
})

test_that("a replay from replay.csv never opens solved.rds (ZV13.3)", {
  solved <- rejected_solve()
  dir <- withr::local_tempdir()
  art <- marker_artefact(solved, dir = dir)
  expect_identical(art$manifest$files$replay, "replay.csv")
  path <- fs::path(dir, "replay.csv")
  recorded <- utils::read.csv(path, colClasses = "character")
  expect_named(recorded, c("label", "scheme", "verdict"))
  fs::file_delete(fs::path(dir, "solved.rds"))
  # without a trusted solve the record names the limit instead of executing anything
  expect_error(marker_replay(art), "solved.rds")
  rp <- suppressWarnings(marker_replay(art, solved = solved))
  expect_true(rp$match)
  expect_identical(rp$table$recorded_verdict, rp$table$replayed_verdict)
  # a record's claim is what is checked: a changed row is a DIFFERENT replay
  recorded$verdict[[1L]] <- "pass"
  utils::write.csv(recorded, path, row.names = FALSE)
  rp2 <- suppressWarnings(marker_replay(art, solved = solved))
  expect_false(rp2$match)
  expect_identical(rp2$table$recorded_verdict, "pass")
})

test_that("a trusted solve cannot replay a record that recorded no verdicts", {
  # artefact@1 has no replay.csv: its verdicts live only in its own RDS, so a
  # trusted `solved` would be compared with itself and always match
  solved <- rejected_solve()
  dir <- withr::local_tempdir()
  art <- marker_artefact(solved, dir = dir)
  fs::file_delete(fs::path(dir, "replay.csv"))
  expect_error(
    suppressWarnings(marker_replay(art, solved = solved)),
    "compared with itself"
  )
  # its own RDS is the documented artefact@1 path and still replays
  rp <- suppressWarnings(marker_replay(art))
  expect_true(rp$match)
})

test_that("a replay checks the record's row set, not just the rows it kept", {
  genome <- Biostrings::DNAStringSet(c(Chr1 = strrep("A", 800L)))
  plan <- marker_plan(genome) +
    marker_targets(chrom = "Chr1", pos = c(300L, 500L), ref = "A", alt = "G") +
    marker_tech(schemes = "kasp")
  solved <- suppressWarnings(marker_solve(plan, min_disc = 0.4, progress = FALSE))
  dir <- withr::local_tempdir()
  art <- marker_artefact(solved, dir = dir)
  path <- fs::path(dir, "replay.csv")
  recorded <- utils::read.csv(path, colClasses = "character")
  expect_equal(nrow(recorded), 2L)
  fs::file_delete(fs::path(dir, "solved.rds"))
  # a record that dropped a verdict must not pass by never mentioning the target
  utils::write.csv(recorded[-1L, ], path, row.names = FALSE)
  rp <- suppressWarnings(marker_replay(art, solved = solved))
  expect_false(rp$match)
  expect_equal(nrow(rp$table), 2L)
  expect_true(any(is.na(rp$table$recorded_verdict)))
  # a table with a header and no rows claims nothing, so it cannot pass
  utils::write.csv(recorded[0L, ], path, row.names = FALSE)
  expect_false(suppressWarnings(marker_replay(art, solved = solved))$match)
  # the complete record still matches
  utils::write.csv(recorded, path, row.names = FALSE)
  expect_true(suppressWarnings(marker_replay(art, solved = solved))$match)
})

test_that("a replay refuses a table that does not name one verdict per target", {
  solved <- rejected_solve()
  dir <- withr::local_tempdir()
  art <- marker_artefact(solved, dir = dir)
  path <- fs::path(dir, "replay.csv")
  recorded <- utils::read.csv(path, colClasses = "character")
  fs::file_delete(fs::path(dir, "solved.rds"))
  # two verdicts for one target: the record does not say which one is its claim
  utils::write.csv(rbind(recorded, recorded), path, row.names = FALSE)
  expect_error(
    suppressWarnings(marker_replay(art, solved = solved)),
    "names a target twice"
  )
  recorded$label[[1L]] <- ""
  utils::write.csv(recorded, path, row.names = FALSE)
  expect_error(
    suppressWarnings(marker_replay(art, solved = solved)),
    "names no target"
  )
})

test_that("a replay names the engine that moved, not the model (ZW2.3)", {
  solved <- rejected_solve()
  dir <- withr::local_tempdir()
  art <- marker_artefact(solved, dir = dir)
  # a library upgrade bumps one engine's version; the design inputs are unchanged
  path <- fs::path(dir, "artefact.json")
  json <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  json$engine_stamp[["Biostrings"]] <- "9.9.9"
  # a record written under that engine would carry its own id; the reader checks it
  json$id <- tidymarkers:::artefact_id(json)
  writeLines(
    jsonlite::toJSON(json, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA),
    path
  )
  rp <- NULL
  expect_warning(rp <- marker_replay(art), "Engine changed")
  expect_false(rp$engine_match)
  expect_equal(rp$engines_changed, "Biostrings")
  # the verdict itself did not move: the difference is the engine, and it is named
  expect_true(rp$match)
  expect_true(rp$inputs_match)
  # a manifest that recorded no stamp is unknown, never a silent match
  no_stamp <- tidymarkers:::artefact_engine_match(NULL)
  expect_true(is.na(no_stamp$match))
})

# roadmap X: the two-pass design wiring.  The second pass screens the pairing the
# first one ranked; it may only change *how many candidates are considered*, never
# the verdict (ZW0).

# The verdict as a plan reports it: a classed marker, `"none"`, or `"doomed"`.
design_verdict <- function(m) {
  if (is.null(m)) {
    return("none")
  }
  if (inherits(m, "marker_doomed")) {
    return("doomed")
  }
  class(m)[1L]
}

# Count the ladder passes a design runs.  The count is taken at its one source
# of truth, the ladder: every call past the first is a fail-fast re-pick after
# the confirmation rejected the candidate, so `screened - 1` is the number of
# alternatives walked, and the walk never exceeds `KASP_CONFIRM_WALK`.
# (`confirm()` calls `in_silico_pcr()`/`pair_screen_ok()` from the designer's
# own closure, so those helpers cannot be counted with
# `with_mocked_bindings()`.)
screened_design <- function(design) {
  pick <- tidymarkers:::select_with_ladder
  n <- 0L
  m <- testthat::with_mocked_bindings(
    withCallingHandlers(
      suppressMessages(suppressWarnings(design())),
      message = function(m) invokeRestart("muffleMessage")
    ),
    select_with_ladder = function(...) {
      n <<- n + 1L
      pick(...)
    },
    .package = "tidymarkers"
  )
  list(verdict = design_verdict(m), screened = n)
}

test_that("two_pass_schemes() names the schemes whose design has a genome-level second pass", {
  tp <- tidymarkers:::two_pass_schemes()
  expect_true(all(tp %in% marker_schemes()$scheme))
  # the schemes that read the genome first have no genome-free ranking to walk
  expect_setequal(setdiff(marker_schemes()$scheme, tp), c(
    "primer", "castpcr", "crispr", "dpcr", "lamp", "rpa", "snapshot", "taqman"
  ))
})

test_that("every non-KASP ladder runs fail-fast and never invents a candidate", {
  skip_if_no_oligoarrayaux()
  f <- snp_fixture()
  # each scheme with its own fixture: the SNP for all but the InDel scheme
  fixture <- list(
    caps = f$snp, arms = f$snp, sanger = f$snp,
    ssr = f$snp, hrm = f$snp,
    indel_size = tibble::tibble(chrom = "Chr1", pos = f$snp$pos, ref = "A", alt = "AAAA")
  )
  for (sc in names(fixture)) {
    design <- function() {
      rlang::exec(
        get(paste0("design_", sc, "_marker_engine"), envir = asNamespace("tidymarkers")),
        f$genome, fixture[[sc]],
        flank = 250L
      )
    }
    runs <- screened_design(design)
    # `hrm` walks its own widened shortlist instead of `select_flanking_pair()`,
    # so it is covered by the scheme list and the end-to-end test below, not here
    if (sc == "hrm") next
    # a scheme that answers came out of a ladder pass, so the ladder ran at all
    if (runs$verdict != "none") {
      expect_gte(runs$screened, 1L, label = paste(sc, "ladder pass"))
    }
    # a doomed scheme either never ranks a candidate (its cheap gates stop it
    # before the ladder) or walks at most the fail-fast cap of confirmations;
    # the old exhaustive second pass is gone, so there is no unbounded walk
    if (runs$verdict == "none") {
      expect_lte(
        runs$screened, tidymarkers:::KASP_CONFIRM_WALK + 1L,
        label = paste(sc, "doomed walk")
      )
    }
  }
})

test_that("the scheme registry is a typed input to marker_tech", {
  schemes <- marker_schemes()
  expect_s3_class(schemes, "schemes")
  ids <- as_scheme_ids(schemes)
  expect_identical(ids, unique(schemes$scheme))
  expect_identical(as_scheme_ids(c("kasp", "kasp", "hrm")), c("kasp", "hrm"))
  expect_null(as_scheme_ids(NULL))
  expect_error(as_scheme_ids(tibble::tibble(x = 1)), "scheme")
  expect_error(as_scheme_ids(c("kasp", NA_character_)), "missing")

  genome <- read_genome_fasta(system.file(
    "extdata", "example_region.fa",
    package = "tidymarkers"
  ))
  plan <- marker_plan(genome) + marker_tech(schemes = schemes)
  expect_identical(plan$schemes, ids)
})

test_that("a misspelt scheme or exclusion is refused at marker_tech()", {
  # ADR 0189: `marker_tech(exclude = "hrh")` dropped nothing and said nothing,
  # while `costs` and `priors` in the same call already name their unknown ids.
  expect_error(marker_tech(exclude = "hrh"), "Unknown marker scheme")
  expect_error(marker_tech(schemes = c("kasp", "hrh")), "Unknown marker scheme")
  expect_error(marker_tech(schemes = "hrh", exclude = "hrh"), "hrh")
  p <- dummy_plan() + marker_tech(schemes = c("kasp", "hrm"), exclude = "hrm")
  expect_identical(plan_schemes(p), "kasp")
})
