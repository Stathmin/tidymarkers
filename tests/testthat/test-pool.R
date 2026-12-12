# The pairwise primer-pool compatibility report and its tube-level wrapper.

test_that("primer_set_compatibility reports one row per unordered pair", {
  cc <- primer_set_compatibility(c(AS1 = "GAAGGTGACCAAGTTCATGCT", AS2 = "GAAGGTCGGAGTCAACGGATT"))
  expect_true(all(c("a", "b", "kind", "run", "dg", "pass") %in% names(cc)))
  expect_equal(sum(cc$kind == "self"), 2L)
  expect_equal(sum(cc$kind == "cross"), 1L)
  # a primer and its own reverse complement form a full-length cross-dimer
  p <- "ACGTACGTACGTACGTACGT"
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(p)))
  bad <- primer_set_compatibility(c(x = p, y = rc))
  expect_false(bad$pass[bad$kind == "cross"])
})

test_that("an empty pool answers its columns, not an internal error (ZV191)", {
  empty <- primer_set_compatibility(character(0))
  expect_equal(nrow(empty), 0L)
  expect_named(empty, c("a", "b", "kind", "run", "dg", "pass"))
  expect_type(empty$a, "character")
  expect_type(empty$run, "integer")
  expect_type(empty$dg, "double")
  expect_type(empty$pass, "logical")
  # the same absence arrives as an empty list or a list of empty vectors
  expect_equal(primer_set_compatibility(list()), empty)
  expect_equal(primer_set_compatibility(list(pool = character(0))), empty)
})

test_that("a pool entry that was not given is refused by its name (ZV193)", {
  # `NA` used to die inside purrr without naming the argument, and a blank
  # string came back as a clean `pass` row
  expect_error(
    primer_set_compatibility(c(ok = "ACGTACGTACGT", gap = NA)),
    "`primers` has no oligo for `gap`"
  )
  expect_error(
    primer_set_compatibility(c(ok = "ACGTACGTACGT", blank = "")),
    "`primers` has no oligo for `blank`"
  )
  expect_error(
    primer_set_compatibility(list(ACGT = 1:3)),
    "`primers` must be a character vector"
  )
  # an unnamed gap is reported by the label the screen would have used
  expect_error(
    primer_set_compatibility(c("ACGTACGTACGT", NA)),
    "`primers` has no oligo for `p2`"
  )
})

test_that("tube_compatibility pools oligos, drops duplicates and tolerates modified bases", {
  expect_null(tube_compatibility(character(0)))
  expect_null(tube_compatibility(c(only = "ACGTACGTACGT")))
  expect_null(tube_compatibility(c(a = "ACGTACGTACGT", b = "ACGTACGTACGT"))) # same oligo
  cc <- tube_compatibility(c(
    fwd = "GAAGGTGACCAAGTTCATGCT", rev = "GAAGGTCGGAGTCAACGGATT",
    probe = "FAM-ACGTXACGT" # a modified probe (non-ACGT marks) must not error
  ))
  expect_true(all(c("a", "b", "kind", "run", "pass") %in% names(cc)))
  expect_equal(nrow(cc), 6L) # 3 self + 3 cross
})

test_that("primer_set_compatibility reports dg at the caller's reaction conditions (Z3)", {
  skip_if_no_oligoarrayaux()
  p <- c(AS1 = "GAAGGTGACCAAGTTCATGCT", AS2 = "GAAGGTCGGAGTCAACGGATT")
  base <- primer_set_compatibility(p)
  # no conditions = the historical 50 mM Na / 37 C, byte for byte
  expect_equal(primer_set_compatibility(p, conditions = reaction_conditions())$dg, base$dg)
  expect_equal(primer_set_compatibility(p, conditions = NULL)$dg, base$dg)
  # one row per (scheme, oligo pair): the reported dg is the scheme-temperature
  # dimer_thermo() value, and every scheme that runs warmer than 37 C differs
  # from the default (a warmer duplex is weaker, i.e. a less negative dG)
  grid <- tidyr::expand_grid(
    scheme = c("kasp", "lamp", "rpa", "castpcr", "taqman", "caps"),
    row = seq_len(nrow(base))
  )
  out <- purrr::map(seq_len(nrow(grid)), function(k) {
    scheme <- grid$scheme[k]
    r <- grid$row[k]
    ref <- dimer_thermo(p, conditions = scheme_conditions(scheme))
    same <- (ref$a == base$a[r] & ref$b == base$b[r]) |
      (ref$a == base$b[r] & ref$b == base$a[r])
    got <- primer_set_compatibility(p, conditions = scheme_conditions(scheme))
    tibble::tibble(
      scheme = scheme, row = r, expected = ref$dg[same][[1L]],
      observed = got$dg[r], default = base$dg[r]
    )
  }) |>
    purrr::list_rbind()
  expect_equal(out$observed, out$expected)
  # the `pass` verdict reads the base-pair runs only: temperature never moves it
  for (s in unique(grid$scheme)) {
    expect_equal(primer_set_compatibility(p, conditions = scheme_conditions(s))$pass, base$pass)
  }
  hot <- out[out$scheme %in% c("kasp", "lamp", "rpa"), ]
  expect_true(all(hot$observed != hot$default))
  # an ambient scheme (25 C) is *more* stable than the 37 C default
  amb <- out[out$scheme == "caps", ]
  expect_true(all(amb$observed != amb$default))
  expect_true(all(amb$observed < amb$default))
})

test_that("tube_compatibility forwards its reaction conditions", {
  skip_if_no_oligoarrayaux()
  set <- c(fwd = "GAAGGTGACCAAGTTCATGCT", rev = "GAAGGTCGGAGTCAACGGATT")
  hot <- tube_compatibility(set, conditions = scheme_conditions("lamp"))
  cold <- tube_compatibility(set)
  expect_equal(hot$dg, primer_set_compatibility(set, conditions = scheme_conditions("lamp"))$dg)
  expect_true(all(hot$dg > cold$dg)) # 65 C duplexes are weaker than at 37 C
  expect_equal(hot$pass, cold$pass)
})

test_that("primer_set_compatibility names its two base-pair limits", {
  p <- c(AS1 = "GAAGGTGACCAAGTTCATGCT", AS2 = "GAAGGTCGGAGTCAACGGATT")
  # 6.5 used to let a 6 bp cross run pass; Inf/NA/vector made the verdict fail
  # or error without naming the argument
  for (bad in list(6.5, -1L, NA, Inf, c(6L, 7L), "6")) {
    expect_error(primer_set_compatibility(p, min_cross_run = bad), "`min_cross_run`")
    expect_error(primer_set_compatibility(p, max_selfcomp = bad), "`max_selfcomp`")
  }
  whole <- primer_set_compatibility(p)
  expect_equal(primer_set_compatibility(p, min_cross_run = 6, max_selfcomp = 5), whole)
})

test_that("a pool entry the engine cannot read is refused by its name (ZV194)", {
  ok <- "GAAGGTGACCAAGTTCATGCT"
  # before: a character entry outside the engine's alphabet stopped the screen
  # inside Biostrings::DNAString() with `key 49 (char '1') not in lookup table`,
  # naming neither the function nor the entry (ADR 0144)
  for (bad in c("123", "ACGTU", "ACGT ACGT", "6FAM-ACGTACGTACGTACGT")) {
    expect_error(primer_set_compatibility(c(A = ok, B = bad)), "has no DNA oligo for `B`")
    expect_error(primer_set_compatibility(c(ok, bad)), "has no DNA oligo for `p2`")
  }
  # what the engine does read still reaches the screen unchanged
  expect_equal(nrow(primer_set_compatibility(c(A = ok, B = "GAAGGTGACCAAGTTCATGCR"))), 3L)
  expect_equal(nrow(primer_set_compatibility(c(A = ok, B = "GAAGGT+GACCAAGTTCATGC"))), 3L)
  expect_equal(
    primer_set_compatibility(c(A = ok, B = tolower(ok)))$pass,
    primer_set_compatibility(c(A = ok, B = ok))$pass
  )
})
