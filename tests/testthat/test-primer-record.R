test_that("a primer record is the engine values under one condition set", {
  seq <- "GAAGGTGACCAAGTTCATGCT"
  cond <- reaction_conditions(Na = 50, Mg = 2, dNTPs = 0.2, DMSO = 0, temperature = 37)
  rec <- primer_record(seq, cond)
  thermo <- primer_thermo(seq)
  dimer <- dimer_thermo(c(p = seq), conditions = cond)

  expect_equal(rec$sequence, seq)
  expect_equal(rec$len, nchar(seq))
  expect_equal(rec$tm, primer_tm(seq, conditions = cond))
  expect_equal(rec$gc, gc_frac(seq))
  expect_equal(rec$hairpin_dg, thermo$hairpin_dg)
  expect_equal(rec$terminal_dg, thermo$terminal_dg)
  expect_equal(rec$homodimer, dimer$dg[dimer$a == "p" & dimer$b == "p"])
  expect_equal(rec$run, has_run(seq))
  expect_equal(rec$palindrome, has_palindrome(seq))
})

test_that("a primer record caches by sequence and conditions", {
  seq <- "ACGTACGTACGTACGTACGT"
  cond <- reaction_conditions(temperature = 37)
  primer_record(seq, cond)
  n <- length(ls(tidymarkers:::.marker_state$primers, all.names = TRUE))
  primer_record(seq, cond)
  expect_equal(length(ls(tidymarkers:::.marker_state$primers, all.names = TRUE)), n)

  primer_record(seq, reaction_conditions(temperature = 60))
  expect_gt(length(ls(tidymarkers:::.marker_state$primers, all.names = TRUE)), n)
})

test_that("a primer record carries a hit table cached per chromosome", {
  seq <- "ACGTACGTACGTACGTACGT"
  genome <- Biostrings::DNAStringSet(c(
    chr1 = paste0(strrep("A", 20), seq, strrep("A", 20)),
    chr2 = paste0(strrep("C", 20), seq, strrep("C", 20))
  ))
  cond <- c(reaction_conditions(), list(genome = genome, max_mismatch = 0L, scheme = "pcr"))
  primer_record(seq, cond)
  n <- length(ls(tidymarkers:::.marker_state$primer_hits, all.names = TRUE))
  expect_equal(n, 2L)
  primer_record(seq, cond)
  expect_equal(length(ls(tidymarkers:::.marker_state$primer_hits, all.names = TRUE)), n)

  hits <- primer_record(seq, cond)$hits[[1L]]
  expect_equal(
    hits,
    primer_hit_table(seq, genome, 0L, "pcr", side = "f")
  )
})

test_that("designers do not call the four primer engines directly", {
  src_root <- testthat::test_path("..", "..", "R")
  skip_if_not(dir.exists(src_root), "R/ is not shipped in the installed package")
  files <- c(
    "marker_assemble_kasp.R", "marker_design.R", "marker_caps.R",
    "marker_hrm.R", "marker_arms.R", "marker_asq.R", "marker_dpcr.R",
    "marker_taqman.R", "marker_crispr.R", "marker_lamp.R", "marker_rpa.R",
    "marker_sanger.R", "marker_snapshot.R", "marker_ssr.R",
    "marker_indel_size.R"
  )
  calls <- c("primer_thermo", "dimer_thermo", "has_palindrome", "primer_hit_table")
  for (f in files) {
    txt <- readLines(file.path(src_root, f), warn = FALSE)
    for (fn in calls) {
      expect_false(
        any(grepl(paste0("\\b", fn, "[[:space:]]*\\("), txt)),
        info = paste(f, "calls", fn)
      )
    }
  }
})
