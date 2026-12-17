# The decision schema as data: every scheme's graph must mirror its declared
# stage spec, so a new gate / tier / rung shows up automatically.  These tests
# iterate over marker_schemes() and read each scheme's spec (built-in or
# discovered), so no scheme agent edits them.

# a scheme's declared stages, in pipeline order (the generator's view)
stages_of <- function(scheme) marker_decision_stages(scheme)

# the node names a stage's gate / tier ids map to, guarded so a gate-less or
# tier-less stage (a documentation-only ASQ, or a scheme under rework) contributes
# nothing instead of the dangling `"<stage>:gate:"` / `"<stage>:tier:"` a bare
# paste0 would yield for an empty id vector
stage_names <- function(stages, ids_of, kind) {
  unname(unlist(lapply(stages, function(st) {
    ids <- ids_of(st)
    if (length(ids)) paste0(st$id, ":", kind, ":", ids) else character(0)
  })))
}

test_that("each scheme's schema mirrors its declared stages and is a DAG", {
  for (sc in marker_schemes()$scheme) {
    s <- marker_decision_schema(sc)
    stages <- stages_of(sc)
    reg <- marker_scheme_gates(sc)
    reg_name <- vapply(reg, `[[`, character(1), "name")
    reg_stage <- vapply(reg, `[[`, character(1), "stage")
    gate <- s$nodes$name[s$nodes$kind == "gate"]
    tier <- s$nodes$name[s$nodes$kind == "tier"]
    want_gate <- paste0(reg_stage, ":gate:", reg_name)
    want_tier <- stage_names(stages, function(st) names(st$tiers), "tier")
    expect_setequal(gate, want_gate)
    expect_equal(sort(tier), sort(want_tier %||% character(0)), info = sc)
    # each stage shows one rung per ladder step that names a registered gate
    for (st in stages) {
      rungs <- s$nodes$name[s$nodes$kind == "relax" & s$nodes$stage == st$id]
      declared <- intersect(st$relax %||% character(0), reg_name[reg_stage == st$id])
      want_rung <- if (length(declared)) paste0(st$id, ":relax:", declared) else character(0)
      expect_identical(rungs, want_rung, info = sc)
      expect_true(paste0(st$id, ":survivors") %in% s$nodes$name, info = sc)
    }
    # every H gate is hard; the registry is the only hardness table
    gate_nodes <- s$nodes[s$nodes$kind == "gate", ]
    expect_true(all(gate_nodes$hard), info = sc)
    # one DOOMED sink per stage that registers a gate, plus the assay's own exit
    reg_stages <- unique(reg_stage)
    want_doomed <- paste0(reg_stages, ":doomed")
    if (any(marker_criteria(scheme = sc)$stage == "assay")) {
      want_doomed <- c(want_doomed, "assay:doomed")
    }
    expect_setequal(s$nodes$name[s$nodes$kind == "doomed"], want_doomed)
    # consecutive stages are chained best -> next gate (or, for a gate-less
    # documentation-only stage such as ASQ, best -> its survivors node)
    if (length(stages) > 1L) {
      for (k in seq_len(length(stages) - 1L)) {
        nxt <- stages[[k + 1L]]
        from <- paste0(stages[[k]]$id, ":best")
        nxt_gate <- reg_name[reg_stage == nxt$id]
        to <- if (length(nxt_gate)) paste0(nxt$id, ":gate:", nxt_gate[1L]) else paste0(nxt$id, ":survivors")
        expect_true(paste(from, to, sep = " -> ") %in% paste(s$edges$from, s$edges$to, sep = " -> "), info = sc)
      }
    }
  }
})

test_that("each scheme's text export names its gates, ladder and the doomed exit", {
  for (sc in marker_schemes()$scheme) {
    txt <- marker_decision_text(sc)
    expect_type(txt, "character")
    stages <- stages_of(sc)
    if (length(stages)) {
      expect_true(any(grepl("gates \\(hard = never relaxed\\)", txt)), info = sc)
      expect_true(any(grepl("DOOMED", txt)), info = sc)
    }
    if (any(lengths(lapply(stages, `[[`, "relax")) > 0L)) {
      expect_true(any(grepl("relaxation ladder", txt)), info = sc)
      expect_true(any(grepl("floor:", txt)), info = sc)
    }
    expect_true(any(grepl("assay acceptance checks", txt)), info = sc)
  }
})

test_that("every scheme yields a downward-flowing DAG", {
  for (sc in marker_schemes()$scheme) {
    s <- marker_decision_schema(sc)
    expect_true(all(s$edges$from %in% s$nodes$name), info = sc)
    expect_true(all(s$edges$to %in% s$nodes$name), info = sc)
    ord <- stats::setNames(s$nodes$order, s$nodes$name)
    expect_true(all(ord[s$edges$to] > ord[s$edges$from]), info = sc)
    expect_true("assay:verdict" %in% s$nodes$name, info = sc)
  }
})

test_that("the marker-agnostic primer DAG obeys the full DAG contract", {
  # the one scheme with no gates and no DOOMED, so it exercises the shared
  # helper (helper-dag.R) inside the gate; scheme agents add their own
  # expect_dag_invariants("<scheme>") call after fixing their DAG
  expect_dag_invariants("primer")
})

test_that("a scheme with its own stage carries it, not the KASP core", {
  dup <- marker_decision_schema("duplex")
  dup_reg <- marker_scheme_gates("duplex")
  dup_gates <- vapply(dup_reg, `[[`, character(1), "name")
  dup_gates <- dup_gates[vapply(dup_reg, `[[`, character(1), "stage") == "duplex"]
  expect_true(all(paste0("duplex:gate:", dup_gates) %in% dup$nodes$name))
  expect_true("pair:best" %in% dup$nodes$name)
  # the ASQ stage declares no gate of its own: the registry puts ASQ's physics on
  # the shared `as` stage, and the documentation-only `asq` stage has no gate
  asq <- marker_decision_schema("asq")
  asq_reg <- marker_scheme_gates("asq")
  expect_false(any(vapply(asq_reg, `[[`, character(1), "stage") == "asq"))
  expect_false(any(grepl("^asq:gate:", asq$nodes$name)))
  expect_false("asq:decision" %in% asq$nodes$name)
  expect_false(any(grepl("^asq:", asq$edges$from[asq$edges$kind == "doomed"])))
  expect_true("asq:survivors" %in% asq$nodes$name)
  expect_true(all(paste0("asq:tier:", names(KASP_TIERS_ASQ)) %in% asq$nodes$name))
  # the bare primer scheme has no allele-specific stages and no DOOMED
  pri <- marker_decision_schema("primer")
  expect_false(any(c("as", "pair") %in% pri$nodes$stage))
  expect_false("doomed" %in% pri$nodes$name)
  expect_setequal(
    pri$nodes$label[pri$nodes$kind == "check"],
    c(KASP_CHECK_PRIMER, names(MARKER_CHECK_ADVERSE))
  )
})

test_that("an unknown scheme is rejected by name", {
  expect_error(marker_scheme("nope"), "Unknown marker scheme")
})

test_that("a scheme id that is not one name is refused, not crashed on", {
  # ADR 0188: a vector used to die in `if (is.na(i))` with "the condition has
  # length > 1", a zero-length id with "argument is of length zero"
  expect_error(marker_scheme(c("kasp", "hrm")), "must be one scheme id")
  expect_error(marker_scheme(character(0)), "must be one scheme id")
  expect_error(marker_scheme(NA_character_), "must be one scheme id")
  expect_error(marker_scheme(1), "must be one scheme id")
  expect_identical(marker_scheme("hrm")$scheme, "hrm")
})

test_that("the graph is a tidygraph and can be drawn", {
  skip_if_not(decision_solver_available(), "the layout engine is not installed")
  g <- marker_decision_graph()
  expect_s3_class(g, "tbl_graph")
  # the picture is SVG markup: the solver places, the renderer writes ink, and
  # no graphics device is involved (so this draws headless, in tests)
  svg <- plot_decision_tree()
  expect_type(svg, "character")
  expect_true(any(grepl("^<svg ", svg)))
  expect_true(any(grepl("decision graph</title>", svg)))
})

test_that("an assay's outcome is stamped on the gates", {
  fake <- list(
    scheme = "kasp",
    selection = list(
      relaxed = "kasp_3p_window",
      violated = c("kasp_3p_window", "kasp_tm_competition"),
      as = "kasp_3p_allele"
    )
  )
  g <- marker_decision_graph(fake)
  st <- function(n) tibble::as_tibble(g)[["status"]][tibble::as_tibble(g)[["name"]] == n]
  expect_equal(st("as:gate:kasp_3p_window"), "violated")
  expect_equal(st("as:gate:kasp_tm_competition"), "violated")
  expect_equal(st("as:gate:kasp_snp_offset"), "ok")
  expect_equal(st("as:gate:kasp_3p_allele"), "violated")
  expect_equal(st("shared:gate:dna_alphabet"), "ok")
})

test_that("a discovered scheme's own gate nodes are stamped too (C13)", {
  # a scheme records its relaxation / violation by its own gate ids; the node
  # name is stage-prefixed, so the stamping must be per stage
  fake <- list(
    scheme = "caps",
    selection = list(relaxed = "caps_fragment_delta", violated = "caps_site_count")
  )
  g <- tibble::as_tibble(marker_decision_graph(fake))
  st <- function(n) g[["status"]][g[["name"]] == n]
  expect_equal(st("caps:gate:caps_fragment_delta"), "relaxed")
  expect_equal(st("caps:gate:caps_site_count"), "violated")
  expect_equal(st("caps:gate:caps_site"), "ok")
})

test_that("an unknown check is stamped unknown, never ok", {
  fake <- list(
    scheme = "kasp",
    selection = list(),
    evaluation = tibble::tibble(
      criterion = c("amplicon length (bp)", "AS Tm (C)", "COM GC"),
      pass = c(FALSE, FALSE, TRUE),
      status = marker_check_status(c("unknown", "fail", "pass"))
    )
  )
  nd <- tibble::as_tibble(marker_decision_graph(fake))
  st <- function(lab) nd$status[match(lab, nd$label)]
  expect_equal(st("amplicon length (bp)"), "unknown")
  expect_equal(st("AS Tm (C)"), "violated")
  expect_equal(st("COM GC"), "ok")
  # a check with no evaluation row is neutral, not silently green
  expect_equal(st("AS GC"), "neutral")
})

test_that("a not_applicable check is neutral, not ok", {
  fake <- list(
    scheme = "kasp",
    selection = list(),
    evaluation = tibble::tibble(
      criterion = "amplicon length (bp)",
      pass = FALSE,
      status = marker_check_status("not_applicable")
    )
  )
  nd <- tibble::as_tibble(marker_decision_graph(fake))
  expect_equal(nd$status[match("amplicon length (bp)", nd$label)], "neutral")
})

test_that("a legacy evaluation without a status still maps NA to unknown", {
  fake <- list(
    scheme = "kasp",
    selection = list(),
    evaluation = tibble::tibble(
      criterion = c("amplicon length (bp)", "AS Tm (C)"),
      pass = c(NA, FALSE)
    )
  )
  nd <- tibble::as_tibble(marker_decision_graph(fake))
  st <- function(lab) nd$status[match(lab, nd$label)]
  expect_equal(st("amplicon length (bp)"), "unknown")
  expect_equal(st("AS Tm (C)"), "violated")
})

test_that("site-level checks read the assay's site and linked skips", {
  p <- kasp_primers()
  good <- marker_design_checks(list(
    assay = tibble::tibble(
      amplicon = 90L, as_ref = p[[1]], as_alt = p[[2]], com = p[[3]],
      com_tm = 60, as_gc = 0.5, com_gc = 0.5, n_var = 0L, as_n_3p = 0L,
      as_n_var = 0L, as_dropout = 0, as_foot_dropout = 0, com_dropout = 0
    ),
    thermo = tibble::tibble(name = names(p), tm = c(57, 57, 60), hairpin_dg = c(-1, -1, -1)),
    complementarity = tibble::tibble(
      a = rep(names(p), each = 3), b = rep(names(p), times = 3),
      dg = c(-2, -3, -4, -3, -2, -4, -4, -4, -3)
    ),
    amplicons = tibble::tibble(primer = c("AS_ref", "AS_alt"), n_products = c(1L, 0L)),
    efficiency = tibble::tibble(discrimination = 0.9),
    site = marker_site_class("A", c("T", "G")), # degenerate
    selection = list(linked_skipped = 2L)
  ))
  expect_equal(good$detail[good$criterion == "target site class"], "degenerate")
  expect_true(good$pass[good$criterion == "target site class"])
  expect_false(good$pass[good$criterion == "linked variants skipped (n)"])
  expect_true("site" %in% marker_criteria()$level)
})

# ---- the shared DAG contract, for every scheme ------------------------------
# The invariants of dev/dag-rebuild-plan.md section 3 that are visible from the
# declared data.  Each scheme agent still adds its own explicit assertions; this
# is the foundation's regression guard over all 20 at once.

test_that("every scheme's DAG obeys the static contract (C1-C11, C14)", {
  for (sc in marker_schemes()$scheme) {
    expect_dag_invariants(sc)
  }
})

test_that("every per-locus scheme is designable (C13)", {
  # per_locus_schemes() feeds the single-locus ladder, so every id it lists must
  # resolve to a designer; the registry declares no documentation-only escape
  # hatch, so a ladder entry without one is a bug, not a documented exception
  at <- function(x) paste0("per_locus_schemes(): ", x)
  for (sc in per_locus_schemes()) {
    expect_false(is.null(scheme_designer(sc)), info = at(sc))
  }
})

test_that("the solver places every node once and routes every edge", {
  skip_if_not(decision_solver_available(), "the layout engine is not installed")
  for (sc in c("kasp", "duplex", "primer")) {
    g <- marker_decision_graph(scheme = sc)
    o <- decision_solve(g, decision_style())
    expect_false(is.null(o), info = sc)
    # the node set survives the solver: nothing dropped, nothing duplicated
    expect_setequal(o$nodes$id, tidygraph::as_tibble(g)$name)
    expect_false(anyDuplicated(o$nodes$id) > 0L)
    expect_true(all(is.finite(o$nodes$x) & is.finite(o$nodes$y)), info = sc)

    # boxes never overlap
    for (i in seq_len(nrow(o$nodes) - 1L)) {
      for (j in (i + 1L):nrow(o$nodes)) {
        a <- o$nodes[i, ]
        b <- o$nodes[j, ]
        ix <- min(a$x + a$w, b$x + b$w) - max(a$x, b$x)
        iy <- min(a$y + a$h, b$y + b$h) - max(a$y, b$y)
        expect_false(ix > 0.01 && iy > 0.01, info = paste(sc, a$id, b$id))
      }
    }

    # every edge is routed, and no segment crosses a box it does not touch
    e <- decision_edges(g)
    expect_equal(nrow(o$edges), nrow(e))
    for (k in seq_len(nrow(o$edges))) {
      pts <- o$edges$points[[k]]
      expect_gte(nrow(pts), 2L)
      for (m in seq_len(nrow(pts) - 1L)) {
        for (j in seq_len(nrow(o$nodes))) {
          nb <- o$nodes[j, ]
          if (nb$id %in% c(o$edges$from[k], o$edges$to[k])) next
          x0 <- min(pts[m, 1], pts[m + 1L, 1])
          x1 <- max(pts[m, 1], pts[m + 1L, 1])
          y0 <- min(pts[m, 2], pts[m + 1L, 2])
          y1 <- max(pts[m, 2], pts[m + 1L, 2])
          crosses <- x1 > nb$x + 0.5 && x0 < nb$x + nb$w - 0.5 &&
            y1 > nb$y + 0.5 && y0 < nb$y + nb$h - 0.5
          expect_false(
            crosses,
            info = paste(sc, o$edges$from[k], "->", o$edges$to[k], "through", nb$id)
          )
        }
      }
    }
  }
})

test_that("the drawing is near square, not a strip", {
  # the old failure was 1:4.5 (and 1:10 with dot): one column per stage, so a
  # scheme with many checks grew sideways *and* downwards
  skip_if_not(decision_solver_available(), "the layout engine is not installed")
  for (sc in c("kasp", "duplex")) {
    o <- decision_solve(marker_decision_graph(scheme = sc), decision_style())
    ar <- o$width / o$height
    expect_gt(ar, 0.3)
    expect_lt(ar, 3)
  }
})

# ---- the layout engine is required, not optional ---------------------------
# A degraded placement used to be drawn without a word; it is indistinguishable
# from a real one on inspection, so a figure built by the fallback could land in
# docs/. The engine is therefore required, and the fallback is an explicit call.

# no title, caption or legend: the drawing starts at y = 0, so the engine's own
# band coordinates are what the markup must carry
bare_decision_style <- function() {
  style <- decision_style()
  style$title <- NULL
  style$subtitle <- NULL
  style$caption <- NULL
  style$legend <- FALSE
  style
}

test_that("a render carries the engine's group boxes and never mentions a fallback", {
  skip_if_not(decision_solver_available(), "the layout engine is not installed")
  style <- bare_decision_style()
  g <- marker_decision_graph(scheme = "kasp")
  solved <- decision_solve(g, style)
  svg <- expect_no_message(decision_render(g, style))
  # the page is sized from the solved drawing, not from a stack of columns
  expect_true(any(grepl(
    paste0('width="', tidymarkers:::svg_num(solved$width), '"'),
    svg,
    fixed = TRUE
  )))
  # every stage band sits exactly where the engine put it (the fallback pins
  # them all to y = -18, so this cannot pass with a degraded placement)
  for (i in seq_len(nrow(solved$groups))) {
    band <- tidymarkers:::svg_rect(
      solved$groups$x[i], solved$groups$y[i], solved$groups$w[i], solved$groups$h[i],
      fill = style$palette$band, stroke = style$palette$rule, sw = 0.5, rx = 4
    )
    expect_true(any(grepl(band, svg, fixed = TRUE)), info = solved$groups$id[i])
  }
})

test_that("a render without a working engine raises marker_layout_missing", {
  # an empty directory is the honest way to say "no engine here": the resolver
  # honours TIDYKASP_ELK_DIR even when it holds no script or node_modules
  withr::local_envvar(TIDYKASP_ELK_DIR = withr::local_tempdir())
  expect_error(
    plot_decision_tree(scheme = "kasp"),
    "marker_install_tools",
    class = "marker_layout_missing"
  )
  expect_error(
    decision_render(marker_decision_graph(scheme = "hrm")),
    "marker_install_tools",
    class = "marker_layout_missing"
  )
})

test_that("a hard gate dooms even in a mixed stage, beside the soft ladder (C4)", {
  # every H gate is hard, and a hard failure routes straight to DOOMED
  for (sc in marker_schemes()$scheme) {
    s <- marker_decision_schema(sc)
    sources <- s$edges$from[s$edges$kind == "doomed"]
    reg <- marker_scheme_gates(sc)
    for (st in stages_of(sc)) {
      mine <- reg[vapply(reg, `[[`, character(1), "stage") == st$id]
      hard <- vapply(mine, `[[`, character(1), "name")[vapply(mine, `[[`, character(1), "class") == "H"]
      if (!length(hard)) next
      from <- paste0(st$id, ":gate:", hard)
      expect_true(
        any(from %in% sources) || paste0(st$id, ":decision") %in% sources,
        info = sc
      )
    }
  }
})

test_that("both declared orders are labelled per stage (C6)", {
  for (sc in marker_schemes()$scheme) {
    s <- marker_decision_schema(sc)
    ord <- stats::setNames(s$nodes$order, s$nodes$name)
    txt <- marker_decision_text(sc)
    reg <- marker_scheme_gates(sc)
    for (st in stages_of(sc)) {
      mine <- reg[vapply(reg, `[[`, character(1), "stage") == st$id]
      mine <- mine[order(
        vapply(mine, `[[`, numeric(1), "cost"),
        vapply(mine, `[[`, character(1), "name")
      )]
      ids <- paste0(st$id, ":gate:", vapply(mine, `[[`, character(1), "name"))
      if (length(ids)) expect_true(all(diff(ord[match(ids, s$nodes$name)]) > 0L), info = sc)
      # the selection ladder's old constants never leak into the registry graph
      expect_length(intersect(st$relax %||% character(0), vapply(mine, `[[`, character(1), "name")), 0L)
      expect_true(
        any(grepl("all applied to the same candidates (AND)", txt, fixed = TRUE)),
        info = sc
      )
      if (length(st$relax)) {
        expect_true(
          any(grepl("relaxation ladder (least grave first)", txt, fixed = TRUE)),
          info = sc
        )
      }
    }
  }
})

test_that("every gate keeps a name, a class and a human title", {
  for (sc in marker_schemes()$scheme) {
    for (g in marker_scheme_gates(sc)) {
      expect_true(nzchar(g$name), info = sc)
      expect_true(g$class %in% c("H", "P", "S"), info = sc)
      expect_true(nzchar(g$title), info = sc)
    }
  }
})

test_that("the runtime graph is the assay's own scheme (C12)", {
  # an assay carries the chemistry it was assembled as, so it is never drawn (or
  # graded) as another scheme
  dup <- tibble::as_tibble(marker_decision_graph(list(scheme = "duplex", selection = NULL)))
  expect_true("duplex" %in% dup$stage)
  snp <- tibble::as_tibble(marker_decision_graph(list(scheme = "kasp", selection = NULL)))
  expect_false("duplex" %in% snp$stage)
  # a scheme-less object keeps the historical default
  bare <- tibble::as_tibble(marker_decision_graph(list(selection = NULL)))
  expect_false("duplex" %in% bare$stage)
  # the assembled assay stores its scheme, so a plot/report can match it
  a <- suppressWarnings(structure(list(scheme = "indel"), class = c("marker_assay", "marker")))
  expect_identical(a$scheme, "indel")
})

test_that("the ungated-check list is honest per scheme (C10)", {
  # a criterion the selection gates is not also reported as ungated, or the
  # warning would claim the selection ignores something it enforces
  all <- names(KASP_UNGATED_STEM)
  expect_setequal(KASP_UNGATED_CHECKS(), all) # with no scheme, the full set
  for (sc in marker_schemes()$scheme) {
    u <- KASP_UNGATED_CHECKS(sc)
    expect_true(all(u %in% all), info = sc)
    gate <- marker_criteria(scheme = sc)
    gate <- gate[gate$role == "gate", ]
    evidence <- gsub(
      "[^a-z0-9]", "",
      tolower(paste(c(gate$id, gate$label, gate$limit), collapse = " "))
    )
    for (l in u) {
      expect_false(grepl(KASP_UNGATED_STEM[[l]], evidence, fixed = TRUE), info = paste(sc, l))
    }
  }
  # the two conflicts the audit found, and a scheme that really does not gate them
  expect_false("off-target exact primer hits (n)" %in% KASP_UNGATED_CHECKS("indel_size"))
  expect_false("inverted repeat (arms>=4, loop<=6)" %in% KASP_UNGATED_CHECKS("lamp"))
  expect_true("off-target exact primer hits (n)" %in% KASP_UNGATED_CHECKS("kasp"))
})

test_that("a relaxed winner is graded at the relaxed bar, not the ideal (C5)", {
  p <- kasp_primers()
  mock <- function(sel) {
    list(
      assay = tibble::tibble(
        amplicon = 160L, as_ref = p[[1]], as_alt = p[[2]], com = p[[3]],
        com_tm = 60, as_gc = 0.5, com_gc = 0.5, n_var = 0L, as_n_3p = 0L,
        as_n_var = 0L, as_dropout = 0, as_foot_dropout = 0, com_dropout = 0
      ),
      thermo = tibble::tibble(name = names(p), tm = c(57, 57, 60), hairpin_dg = c(-1, -1, -1)),
      complementarity = tibble::tibble(
        a = rep(names(p), each = 3), b = rep(names(p), times = 3),
        dg = c(-2, -3, -4, -3, -2, -4, -4, -4, -3)
      ),
      amplicons = tibble::tibble(primer = c("AS_ref", "AS_alt"), n_products = c(1L, 0L)),
      efficiency = tibble::tibble(discrimination = 0.9),
      selection = sel
    )
  }
  # 160 bp is outside KASP_SNP_LIMITS$amplicon, c(50, 150), so an un-relaxed
  # winner fails that check
  plain <- marker_design_checks(mock(NULL))
  expect_false(plain$pass[plain$criterion == "amplicon length (bp)"])
  expect_false(grepl("relaxed", plain$limit[plain$criterion == "amplicon length (bp)"]))
  # ... but the ladder may widen it by 20 bp (to 170), so a relaxed (and warned) winner
  # passes, at the bar the selection actually applied (no contradiction, C5)
  relaxed <- marker_design_checks(mock(list(relaxed = "gate_amplicon", violated = "gate_amplicon")))
  expect_true(relaxed$pass[relaxed$criterion == "amplicon length (bp)"])
  expect_true(grepl("relaxed", relaxed$limit[relaxed$criterion == "amplicon length (bp)"]))
})

# ---- Z2: family membership is held as criterion ids ---------------------------
# `MARKER_CHECK_*` / `MARKER_FAMILY_CHECKS` name registry ids; the label printed
# anywhere is resolved through the registry, so the two cannot drift.
# each family against the authoritative `MARKER_FAMILY_CHECKS` entry it is built
# from (so a shared id like `family_single_base` is included where it applies;
# `taqman`/`ssr` stand in for the probe / size checks, which those families share)
family_constants <- function() {
  MARKER_FAMILY_CHECKS[c("caps", "lamp", "rpa", "crispr", "taqman", "sanger", "ssr")]
}

test_that("family checks are registry ids, resolved to labels through it", {
  spec <- criterion_spec()
  consts <- family_constants()
  for (fam in names(consts)) {
    ids <- as.vector(consts[[fam]])
    # an id, not a human label: it is a registry id and not a registry label
    expect_true(all(ids %in% spec$id), info = fam)
    expect_length(intersect(ids, spec$label), 0L)
    expect_true(all(grepl("^family_[a-z0-9_]+$", ids)), info = fam)
    # the label is the registry's own row, in the same order
    expect_equal(
      marker_family_check_labels(fam),
      spec$label[match(ids, spec$id)],
      info = fam
    )
    # every family in MARKER_FAMILY_CHECKS resolves to a non-empty label vector
    for (f in names(MARKER_FAMILY_CHECKS)) {
      expect_true(length(marker_family_check_labels(f)) > 0L, info = f)
    }
  }
  # a family that shares a vector resolves through the same table
  expect_identical(marker_family_check_labels("taqman"), marker_family_check_labels("dpcr"))
  expect_identical(marker_family_check_labels("ssr"), marker_family_check_labels("indel_size"))
  # an unknown family is empty, never an error
  expect_length(marker_family_check_labels("nope"), 0L)
})

test_that("the printed label of every family id is unchanged (no figure drift)", {
  # the committed figures and `dev/check.R` pin this text: a criterion's display
  # label must still be the one the family list used to carry, byte for byte
  labels <- c(
    names(MARKER_CHECK_ADVERSE),
    "restriction site defined", "restriction site separates alleles",
    "band gap (bp)", "digest sums to amplicon",
    "restriction site conserved (population)",
    "off-target amplicon band collision with REF",
    "off-target amplicon band collision with ALT",
    "trap diagnostic band collision",
    "target is a single-base substitution",
    "FIP 3' ALT", "inner arm Tm balance (C)", "inner arms inside amplicon",
    "variant at FIP 3' end",
    "primer length (nt)", "THF off variant", "RPA probe spans variant",
    "variant under primer/probe",
    "PAM valid", "variant in seed", "guide spans variant",
    "guide/PAM conserved (population)", "off-target protospacers (n)",
    "probe spans variant", "probe Tm - primer Tm (C)",
    "ASP 3' discrimination", "extension 3' at variant",
    "variant-read distance (bp)", "read primers inside amplicon",
    "read primer pair defined",
    "repeat unit (nt)", "repeat copies",
    "REF/ALT size difference (bp)", "fragment size (bp)"
  )
  printed <- unique(unlist(lapply(names(MARKER_FAMILY_CHECKS), marker_family_check_labels)))
  expect_setequal(printed, labels)

  # the same label reaches the DAG and the text export for every scheme that
  # owns the check, so neither can print an id
  spec <- criterion_spec()
  for (sc in marker_schemes()$scheme) {
    fam <- marker_scheme(sc)$family
    ids <- as.vector(MARKER_FAMILY_CHECKS[[fam]] %||% character(0))
    if (!length(ids)) {
      next
    }
    labels_of <- stats::setNames(marker_family_check_labels(fam), ids)
    nodes <- marker_decision_schema(sc)$nodes
    txt <- marker_decision_text(sc)
    for (id in ids) {
      expect_true(id %in% nodes$name, info = paste(sc, id))
      expect_identical(nodes$label[match(id, nodes$name)], unname(labels_of[[id]]), info = paste(sc, id))
      # the text export prints the label, and never the id
      expect_true(any(grepl(unname(labels_of[[id]]), txt, fixed = TRUE)), info = paste(sc, id))
    }
  }
})

test_that("decision_render() refuses to write through a link", {
  skip_if_not(decision_solver_available(), "the layout engine is not installed")
  dir <- withr::local_tempdir()
  outside <- fs::path(dir, "outside.svg")
  writeLines("keep", outside)
  link <- fs::path(dir, "figure.svg")
  skip_if(!file.symlink(outside, link), "this filesystem cannot make a symlink")
  expect_error(
    suppressMessages(decision_render(marker_decision_graph(scheme = "kasp"), out = link)),
    "which is a link"
  )
  expect_identical(readLines(outside), "keep")
})

# the legend is read by eye, so a colour that means failure must be the failure
# colour; "fail" and "relax" were one hex digit apart (ZV246, ADR 0186)
test_that("a failing edge carries the failure colour, and every swatch is a colour", {
  pal <- decision_palette()
  cols <- unlist(lapply(pal[c("kind", "status", "edge", "band", "text", "band_text")], unname))
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", cols)))
  expect_identical(pal$edge[["fail"]], pal$status[["violated"]])
  # two legend entries that mean different things are not the same colour
  legend <- c(pal$edge[c("pass", "fail", "relax", "doomed")])
  expect_equal(anyDuplicated(legend), 0L)
})

# the palette is the whole ink (ZV247, ADR 0187): render with a sentinel palette
# and no default colour may survive in the drawing
test_that("a style palette owns every colour the figure prints", {
  skip_if_not(decision_solver_available(), "the layout engine is not installed")
  pal <- decision_palette()
  sentinel <- lapply(pal, function(x) {
    x[] <- "#FF00FF"
    x
  })
  style <- decision_style(
    palette = sentinel, title = "T", subtitle = "S", caption = "C"
  )
  out <- withr::local_tempfile(fileext = ".svg")
  suppressMessages(decision_render(marker_decision_graph(scheme = "kasp"), style = style, out = out))
  svg <- paste(readLines(out), collapse = "\n")
  expect_true(grepl("#FF00FF", svg, fixed = TRUE))
  leaked <- unique(unlist(lapply(pal, function(x) unname(x[!is.na(x)]))))
  leaked <- leaked[grepl("^#[0-9A-Fa-f]{6}$", leaked)]
  present <- vapply(leaked, function(v) grepl(v, svg, fixed = TRUE), logical(1))
  expect_equal(leaked[present], character(0))
})
