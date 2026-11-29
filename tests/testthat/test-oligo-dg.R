# OligoArrayAux wrapper: the thermodynamics must be finite, physical, symmetric.

test_that("oligo_dg returns a finite dG for normal oligos", {
  skip_if_no_oligoarrayaux()
  s <- "ACGTACGTACGTACGTACGT"
  expect_length(oligo_dg(s, s), 1L)
  expect_true(is.finite(oligo_dg(s, s))) # duplex mode
  expect_true(is.finite(oligo_dg(s))) # hairpin mode (hybrid-ss-min)
})

test_that("a strand pairs far more strongly with its reverse complement", {
  skip_if_no_oligoarrayaux()
  s <- "ACGTACGTACGTACGTACGT"
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
  unrelated <- "TTTTTTTTTTTTTTTTTTTT"
  # more negative = stronger; perfect duplex must beat an unrelated strand
  expect_lt(oligo_dg(s, rc), oligo_dg(s, unrelated))
})

test_that("duplex dG is symmetric in its two arguments", {
  skip_if_no_oligoarrayaux()
  a <- "ACGTACGTACGTACGTACGT"
  b <- "TTTTGGGGCCCCAAAATTTT"
  expect_equal(oligo_dg(a, b), oligo_dg(b, a), tolerance = 1e-6)
})

test_that("a self-complementary oligo folds into a hairpin; poly-A cannot", {
  skip_if_not(nzchar(Sys.which("hybrid-ss-min")), "OligoArrayAux not on PATH")
  palindrome <- "GCGCGCGCGCGCGCGCGCGC" # perfect self-complementary stem
  poly_a <- "AAAAAAAAAAAAAAAAAAAA" # nothing to pair with
  expect_lt(oligo_dg(palindrome), oligo_dg(poly_a))
  # UNAFold's "no structure" sentinel is ~+1000 kcal/mol from -q; it must be
  # mapped to 0, not passed through (it poisons any mean or sum over primers).
  expect_identical(oligo_dg(poly_a), 0)
  expect_identical(oligo_dg("A", "A"), 0)
})

test_that("an unspecified base has no dG; both engines answer NA", {
  # `N` is "any base". UNAFold's DNA engine still folds it and prints a number,
  # and that number is the best fold a sequence can have (0 for all-N), so an
  # unknown oligo passed every dimer/hairpin gate. primer_tm() refuses the
  # alphabet and the internal dG engine has no parameter for N and answers NA;
  # the UNAFold adapter now answers the same (ADR 0175).
  skip_if_no_oligoarrayaux()
  expect_warning(oligo_dg("NNNNNNNNNNN"), "has no dG")
  expect_true(is.na(suppressWarnings(oligo_dg("NNNNNNNNNNN"))))
  expect_true(is.na(suppressWarnings(oligo_dg("ACGTNCGTACGTACGTACGT"))))
  expect_true(is.na(suppressWarnings(
    oligo_dg("ACGTACGTACGTACGTACGT", "ACGTNCGTACGTACGTACGT")
  )))
  # a measured oligo still answers
  expect_true(is.finite(oligo_dg("ACGTACGTACGTACGTACGT")))
  # the sibling engine already agreed before the adapter did
  expect_true(is.na(tidymarkers:::internal_duplex_dg(
    "ACGTNCGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"
  )))
})


test_that("the UNAFold data directory is passed as an environment variable", {
  # system2(env=) turns a "UNAFOLDDAT=..." string into an argv element on
  # Windows, where the program reads it as a sequence; with_envvar() needs the
  # named vector this helper returns.
  expect_identical(tidymarkers:::oligoarrayaux_env(NA_character_), character(0))
  expect_identical(tidymarkers:::oligoarrayaux_env(NULL), character(0))
  expect_identical(
    tidymarkers:::oligoarrayaux_env("/opt/oaa/share/oligoarrayaux"),
    c(UNAFOLDDAT = "/opt/oaa/share/oligoarrayaux")
  )
})

test_that("oligo_dg() hands UNAFOLDDAT to the child as an environment variable", {
  # a stub executable proves the variable reaches the child's environment and
  # not its argv (where the old system2(env=) put it on Windows), and the
  # `dg < 0` smoke gate rejects the +1.75 that bug produced
  skip_on_os("windows")
  skip_if(!nzchar(Sys.which("sh")), "no POSIX shell for the stub executable")
  root <- withr::local_tempdir()
  bin <- fs::path(root, "bin")
  dat <- fs::path(root, "share", "oligoarrayaux")
  fs::dir_create(c(bin, dat))
  exe <- fs::path(bin, "hybrid-min")
  writeLines(
    c(
      "#!/bin/sh",
      'printf "%s\\n" "${UNAFOLDDAT-<unset>}" > "$STUB_OUT/env"',
      'printf "%s\\n" "$@" > "$STUB_OUT/argv"',
      'cat "$STUB_OUT/value"'
    ),
    exe
  )
  Sys.chmod(exe, "0755")
  out <- withr::local_tempdir()
  withr::local_envvar(c(STUB_OUT = out))
  withr::local_options(tidymarkers.oligoarrayaux = root)
  writeLines("1.75", fs::path(out, "value"))
  expect_equal(oligo_dg("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"), 1.75)
  expect_identical(readLines(fs::path(out, "env")), as.character(dat))
  expect_false(any(grepl("UNAFOLDDAT", readLines(fs::path(out, "argv")))))
  expect_false(tidymarkers:::oligoarrayaux_works(bin, dat))
  writeLines("-18.585", fs::path(out, "value"))
  expect_true(tidymarkers:::oligoarrayaux_works(bin, dat))
})

test_that("no 'tables missing' warning when the ambient UNAFOLDDAT supplies them", {
  skip_on_os("windows")
  skip_if(!nzchar(Sys.which("sh")), "no POSIX shell for the stub executable")
  if (exists("oaa_dat_missing", envir = tidymarkers:::.marker_state$hints)) {
    rm(list = "oaa_dat_missing", envir = tidymarkers:::.marker_state$hints)
  }
  root <- withr::local_tempdir()
  bin <- fs::path(root, "bin")
  fs::dir_create(bin)
  exe <- fs::path(bin, "hybrid-min")
  writeLines(c("#!/bin/sh", "echo -18.585"), exe)
  Sys.chmod(exe, "0755")
  withr::local_options(tidymarkers.oligoarrayaux = root)
  # with_envvar(character(0), ...) leaves the ambient value in place, so the
  # child has working tables even though the resolver saw no share/ directory
  withr::local_envvar(c(UNAFOLDDAT = tempdir()))
  expect_no_warning(oligo_dg("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"))
  # the plain missing-tables case must still warn (the point of dd2a214)
  withr::local_envvar(c(UNAFOLDDAT = NA))
  expect_warning(
    oligo_dg("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"),
    "no UNAFold data tables"
  )
})

# Conditions / engines seam ---------------------------------------------------

test_that("reaction_conditions() defaults are the historical conditions", {
  cond <- reaction_conditions()
  expect_identical(names(cond), c("Na", "Mg", "dNTPs", "DMSO", "temperature"))
  expect_equal(cond$Na, 50)
  expect_equal(cond$Mg, 1.5)
  expect_equal(cond$dNTPs, 0.6)
  expect_equal(cond$DMSO, 0)
  expect_equal(cond$temperature, 37)
})

test_that("reaction_conditions() validates its fields", {
  expect_error(reaction_conditions(Na = c(50, 100)), "single finite")
  expect_error(reaction_conditions(DMSO = -1), "negative")
  expect_error(reaction_conditions(temperature = NA_real_), "single finite")
})

test_that("reaction_conditions() refuses a temperature at or below absolute zero", {
  expect_error(reaction_conditions(temperature = -300), "above absolute zero")
  expect_error(reaction_conditions(temperature = -273.15), "above absolute zero")
  expect_error(as_reaction_conditions(list(temperature = -300)), "above absolute zero")
  expect_equal(reaction_conditions(temperature = -40)$temperature, -40)
})

test_that("oligo_dg() defaults reproduce the explicit 50 mM / 37 C call", {
  skip_if_no_oligoarrayaux()
  s <- "ACGTACGTACGTACGTACGT"
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
  cond <- reaction_conditions()
  expect_equal(oligo_dg(s, rc), oligo_dg(s, rc, na = cond$Na / 1000, temp = cond$temperature))
})

test_that("oligo_dg() dG depends on the reaction temperature and salt", {
  skip_if_no_oligoarrayaux()
  s <- "ACGTACGTACGTACGTACGT"
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
  expect_false(isTRUE(all.equal(oligo_dg(s, rc, temp = 60), oligo_dg(s, rc))))
  expect_false(isTRUE(all.equal(oligo_dg(s, rc, na = 1), oligo_dg(s, rc))))
})

test_that("primer_tm() reproduces the legacy conditions and honours overrides", {
  s <- "ACGTACGTACGTACGTACGT"
  expect_equal(primer_tm(s), primer_tm(s, DMSO = 0))
  expect_equal(primer_tm(s), primer_tm(s, conditions = reaction_conditions()))
  expect_false(isTRUE(all.equal(
    primer_tm(s), primer_tm(s, conditions = reaction_conditions(Na = 200))
  )))
  expect_false(isTRUE(all.equal(
    primer_tm(s), primer_tm(s, conditions = reaction_conditions(DMSO = 5))
  )))
})

test_that("primer_tm() returns an empty numeric for an empty input", {
  # A design whose window leaves no candidate primer calls primer_tm() on a
  # zero-length vector; TmCalculator aborted there, before the caller could
  # reach its own, clearer message.
  expect_identical(primer_tm(character(0)), numeric(0))
  expect_identical(primer_tm(NULL), numeric(0))
})

test_that("primer_tm() fills a partial conditions list from the defaults", {
  s <- "ACGTACGTACGTACGTACGT"
  expect_equal(
    primer_tm(s, conditions = list(Na = 50)),
    primer_tm(s, conditions = reaction_conditions())
  )
  expect_error(primer_tm(s, conditions = list(salt = 50)), "Unknown reaction condition")
})

test_that("primer_tm() with explicit default conditions matches the pre-seam call", {
  s <- c("ACGTACGTACGTACGTACGT", "GAAGGTGACCAAGTTCATGCT", "TTTTGGCGCGCCGATATATAT")
  # the pre-seam call: the conditions were a global, DMSO was the only argument
  legacy <- primer_tm(s, DMSO = 0)
  expect_equal(primer_tm(s), legacy)
  expect_equal(primer_tm(s, conditions = NULL), legacy)
  expect_equal(primer_tm(s, conditions = reaction_conditions()), legacy)
  expect_equal(
    primer_tm(s, conditions = list(Na = 50, Mg = 1.5, dNTPs = 0.6, DMSO = 0)),
    legacy
  )
})

test_that("primer_tm() takes salt, dNTP and DMSO from the conditions", {
  s <- "GAAGGTGACCAAGTTCATGCT"
  base <- primer_tm(s)
  expect_gt(primer_tm(s, conditions = reaction_conditions(Na = 100)), base)
  expect_lt(primer_tm(s, conditions = reaction_conditions(DMSO = 5)), base)
  expect_false(isTRUE(all.equal(
    primer_tm(s, conditions = reaction_conditions(dNTPs = 0.2)), base
  )))
  # an explicit DMSO still wins over the conditions field
  expect_equal(
    primer_tm(s, DMSO = 2, conditions = reaction_conditions(DMSO = 5)),
    primer_tm(s, DMSO = 2)
  )
})

test_that("primer_tm() temperature is informational (the NN model gives Tm)", {
  s <- "GAAGGTGACCAAGTTCATGCT"
  expect_equal(
    primer_tm(s, conditions = reaction_conditions(temperature = 60)),
    primer_tm(s)
  )
})

test_that("scheme_conditions() encodes the documented reaction temperatures", {
  window <- function(scheme) attr(scheme_conditions(scheme), "temperature_range")
  # PCR-style chemistries: one 60 C point, the anneal/extension temperature the
  # package already uses for pcr_efficiency()
  expect_equal(window("pcr"), c(60, 60))
  for (scheme in c("snp", "indel", "multi", "duplex", "taqman", "hrm")) {
    expect_equal(scheme_conditions(scheme)$temperature, 60)
  }
  # isothermal windows, as recorded in R/marker_lamp.R and R/marker_rpa.R
  expect_equal(window("lamp"), c(60, 65))
  expect_equal(window("rpa"), c(37, 42))
  expect_equal(scheme_conditions("lamp")$temperature, 65)
  expect_equal(scheme_conditions("rpa")$temperature, 42)
  # room-temperature methods, and a CAPS digest is not a 60 C reaction
  expect_equal(scheme_conditions("caps")$temperature, 25)
  expect_equal(window("ambient"), c(25, 25))
})

test_that("scheme_conditions() keeps the historical buffer for every scheme", {
  for (scheme in c("pcr", "snp", "lamp", "rpa", "ambient")) {
    cond <- scheme_conditions(scheme)
    expect_equal(cond[c("Na", "Mg", "dNTPs", "DMSO")], reaction_conditions()[c("Na", "Mg", "dNTPs", "DMSO")])
  }
  # an id in no table and no registry names no chemistry, so it is refused
  # rather than answered with the 60 C PCR window (ADR 0192)
  expect_error(scheme_conditions("not_a_scheme"), "Unknown marker scheme")
  expect_error(scheme_conditions(c("lamp", "rpa")), "single scheme id")
  expect_error(scheme_conditions(NA_character_), "single scheme id")
})

test_that("scheme_conditions() names the additives no engine models", {
  # the buffer seam is empty today, so a scheme's conditions are the plain PCR
  # buffer at that scheme's temperature - nothing is silently invented
  lamp <- scheme_conditions("lamp")
  expect_equal(
    lamp[names(reaction_conditions())],
    reaction_conditions(temperature = attr(lamp, "temperature_range")[2L])
  )
  # what no engine here can model is reported, not dropped
  expect_equal(attr(scheme_conditions("lamp"), "unmodelled"), "betaine")
  expect_equal(attr(scheme_conditions("rpa"), "unmodelled"), "crowding")
  expect_equal(attr(scheme_conditions("crispr"), "unmodelled"), "crowding")
  expect_length(attr(scheme_conditions("snp"), "unmodelled"), 0L)
  expect_error(scheme_conditions("not_a_scheme"), "Unknown marker scheme")
})

test_that("RPA is not gated on a PCR-style Tm", {
  # RPA's Tm window is open by construction: the recombinase needs primer length,
  # not an annealing Tm, and its crowded buffer is not this NN model
  expect_equal(tidymarkers:::RPA_NO_TM, c(0, 200))
  expect_equal(attr(scheme_conditions("rpa"), "temperature_range"), tidymarkers:::RPA_TEMP)
  expect_equal(scheme_conditions("rpa")$temperature, max(tidymarkers:::RPA_TEMP))
  # the schemes that run their primers through RPA carry the open Tm window and
  # are flagged informational, so a design can never be failed on that Tm
  expect_true(attr(scheme_conditions("rpa"), "tm_informational"))
  expect_true(attr(scheme_conditions("crispr"), "tm_informational"))
  expect_false(attr(scheme_conditions("pcr"), "tm_informational"))
  expect_false(attr(scheme_conditions("lamp"), "tm_informational"))
  tm <- c(20, 60, 120)
  expect_true(all(dplyr::between(tm, tidymarkers:::RPA_NO_TM[1L], tidymarkers:::RPA_NO_TM[2L])))
})

test_that("the encoded temperatures are the ones the method files already use", {
  # scheme_conditions() repeats the windows as literals (RPA_TEMP collates after
  # marker_core.R); this pins them to the method files so they cannot drift
  expect_equal(attr(scheme_conditions("rpa"), "temperature_range"), tidymarkers:::RPA_TEMP)
  # LAMP runs 60-65 C (R/marker_lamp.R header); it is not an exported constant
  expect_equal(attr(scheme_conditions("lamp"), "temperature_range"), c(60, 65))
  # PCR-style = the anneal/extension temperature already used for pcr_efficiency()
  expect_equal(scheme_conditions("pcr")$temperature, tidymarkers:::PCR_EFF$temp)
  # the buffer is the historical PCR buffer for every family (no invented recipe)
  pcr <- reaction_conditions()
  for (scheme in c("pcr", "lamp", "rpa", "ambient")) {
    cond <- scheme_conditions(scheme)
    expect_equal(cond$Na, pcr$Na)
    expect_equal(cond$Mg, pcr$Mg)
    expect_equal(cond$dNTPs, pcr$dNTPs)
    expect_equal(cond$DMSO, pcr$DMSO)
  }
})

test_that("the thermo engine advertises its capabilities", {
  eng <- marker_engines()$thermo
  expect_true(capabilities(eng, "tm"))
  expect_true(capabilities(eng, "temperature"))
  expect_identical(capabilities(eng, "duplex_dg"), has_oligoarrayaux())
  expect_identical(capabilities(eng, "not_a_capability"), "unknown")
})
