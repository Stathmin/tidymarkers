# The decision graph is an invariant of the executed code: every gate node is
# the record `marker_scheme_gates()` returns to `marker_gates_run()`, so a
# chemistry cannot advertise a gate it does not run (or run one the graph hides).

# ---- A: the graph's gate set is the registry's gate set ---------------------

test_that("A: every scheme's graph gate set equals marker_scheme_gates()", {
  for (sc in marker_schemes()$scheme) {
    g <- marker_decision_graph(scheme = sc)
    n <- tibble::as_tibble(g)
    graph_gates <- sub("^.*:gate:", "", n$name[n$kind == "gate"])
    registry <- vapply(marker_scheme_gates(sc), `[[`, character(1), "name")
    expect_setequal(graph_gates, registry)
    # every graph gate node carries the record's class, cost and stage
    recs <- marker_scheme_gates(sc)
    by_name <- stats::setNames(recs, vapply(recs, `[[`, character(1), "name"))
    for (nm in graph_gates) {
      node <- n[n$name == paste0(by_name[[nm]]$stage, ":gate:", nm), ]
      expect_equal(nrow(node), 1L, info = paste(sc, nm))
      expect_identical(as.character(node$class), by_name[[nm]]$class, info = paste(sc, nm))
      expect_equal(node$cost, by_name[[nm]]$cost, info = paste(sc, nm))
      expect_identical(as.character(node$stage), by_name[[nm]]$stage, info = paste(sc, nm))
    }
  }
})

# ---- B: the graph is built from the registry, not a hand-written table -----

test_that("B: registering a gate makes a node appear; removing it removes it", {
  sc <- "hrm"
  before <- tibble::as_tibble(marker_decision_graph(scheme = sc))
  expect_false("mutation_probe" %in% before$name)
  gate <- marker_gate(
    "mutation_probe", 2.5,
    function(candidate) TRUE,
    class = "H", stage = "hrm", title = "mutation probe"
  )
  marker_gate_register(sc, gate)
  on.exit(marker_gate_unregister(sc, "mutation_probe"), add = TRUE)
  during <- tibble::as_tibble(marker_decision_graph(scheme = sc))
  node <- during[during$name == "hrm:gate:mutation_probe", ]
  expect_equal(nrow(node), 1L)
  expect_equal(node$label, "mutation probe")
  expect_equal(node$cost, 2.5)
  marker_gate_unregister(sc, "mutation_probe")
  after <- tibble::as_tibble(marker_decision_graph(scheme = sc))
  expect_false("hrm:gate:mutation_probe" %in% after$name)
})

# ---- C: a predicate runs only when the registry is the list it was given ----

test_that("C: no gate predicate runs during graph construction", {
  sc <- "caps"
  seen <- new.env(parent = emptyenv())
  seen$n <- 0L
  gate <- marker_gate(
    "spy_gate", 0.5,
    function(candidate) {
      seen$n <- seen$n + 1L
      TRUE
    },
    class = "H", stage = "caps", title = "spy"
  )
  marker_gate_register(sc, gate)
  on.exit(marker_gate_unregister(sc, "spy_gate"), add = TRUE)
  invisible(marker_decision_graph(scheme = sc))
  expect_equal(seen$n, 0L)
  gates <- marker_scheme_gates(sc)
  expect_true("spy_gate" %in% vapply(gates, `[[`, character(1), "name"))
  # only a gate handed to the runner is executed; the registry is that list
  marker_gates_run(list(gate), list(marker = NULL, primers = "ACGTACGTACGTACGT"))
  expect_equal(seen$n, 1L)
  seen$n <- 0L
  # a predicate that is not in the registry cannot be reached from the graph
  expect_false("unregistered" %in% vapply(marker_scheme_gates(sc), `[[`, character(1), "name"))
  expect_silent(invisible(marker_decision_graph(scheme = sc)))
  expect_equal(seen$n, 0L)
})

# ---- the registry table -----------------------------------------------------

test_that("the H registry names every scheme and every agreed gate", {
  shared <- c("dna_alphabet", "primer_length", "target_in_amplicon", "amplicon_window")
  chemistry <- list(
    primer = character(0),
    kasp = c("kasp_3p_allele", "kasp_snp_offset", "kasp_3p_window", "kasp_tm_competition"),
    asq = c("asq_allele_base", "asq_extension_base"),
    duplex = c("duplex_distinct", "duplex_cross_dimer"),
    caps = c("caps_site", "caps_site_count", "caps_fragment_delta", "caps_primer_clean"),
    arms = c("arms_opposite_strands", "arms_inner_3p", "arms_band_delta", "arms_outer_flanks"),
    hrm = c("hrm_amplicon_melt", "hrm_dtm"),
    castpcr = c("castpcr_mutant_3p", "castpcr_blocker_wt"),
    crispr = c("crispr_pam", "crispr_polyt", "crispr_seed_offtarget"),
    dpcr = c("dpcr_probe_overlap", "dpcr_probe_5p_g", "dpcr_probe_g_run"),
    indel_size = c("indel_delta", "indel_unique_flanks", "indel_product_ceiling"),
    lamp = c("lamp_regions", "lamp_distances", "lamp_cross_dimer"),
    rpa = c("rpa_length", "rpa_homopolymer"),
    sanger = c("sanger_read_distance", "sanger_unique_site"),
    snapshot = c("snapshot_adjacent"),
    ssr = c("ssr_motif", "ssr_unique_flanks", "ssr_product_detection"),
    taqman = c("taqman_probe_overlap", "taqman_probe_5p_g", "taqman_probe_g_run")
  )
  expect_setequal(names(chemistry), marker_schemes()$scheme)
  for (sc in marker_schemes()$scheme) {
    recs <- marker_scheme_gates(sc)
    names <- vapply(recs, `[[`, character(1), "name")
    expect_setequal(names, c(shared, chemistry[[sc]]))
    expect_equal(anyDuplicated(names), 0L, info = sc)
    for (g in recs) {
      expect_true(g$class %in% c("H", "P", "S"), info = paste(sc, g$name))
      expect_true(is.finite(g$cost) && g$cost >= 0, info = paste(sc, g$name))
      expect_true(nzchar(g$stage), info = paste(sc, g$name))
      expect_true(nzchar(g$title), info = paste(sc, g$name))
    }
    # the shared gates are one record each, priced before the chemistry's own
    shared_recs <- recs[names %in% shared]
    own_recs <- recs[!names %in% shared]
    if (length(own_recs)) {
      shared_cost <- vapply(shared_recs, `[[`, numeric(1), "cost")
      own_cost <- vapply(own_recs, `[[`, numeric(1), "cost")
      expect_true(max(shared_cost) < min(own_cost))
    }
  }
})


test_that("every registered H gate is falsifiable: stubbing its input changes the verdict", {
  for (sc in marker_schemes()$scheme) {
    cand <- h_candidate(sc)
    gates <- marker_scheme_gates(sc)
    pass <- marker_gates_run(gates, cand)
    expect_equal(pass$status, "pass", info = sc)
    for (gate in gates) {
      hit <- gate$predicate(cand)
      expect_identical(marker_gate_answer(hit), "pass", info = paste(sc, gate$name))
      bad <- h_breaker(gate$name, cand)
      answer <- marker_gate_answer(gate$predicate(bad))
      expect_true(answer %in% c("fail", "unknown"), info = paste(sc, gate$name))
      expect_false(identical(answer, "pass"), info = paste(sc, gate$name))
    }
  }
})

test_that("a missing field is unknown, and it names the field", {
  gate <- marker_gate("needs_site", 1, function(candidate) marker_gate_unknown("marker$site"))
  out <- marker_gates_run(list(gate), list())
  expect_equal(out$status, "unknown")
  expect_match(out$gates$answer[[1L]], "marker[$]site")
})
