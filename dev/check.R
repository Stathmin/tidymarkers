# =============================================================================
#  dev/check.R  --  the internal gate: check a change before it lands
# =============================================================================
#  The local gate: CI runs `R CMD check --as-cran` too, and this script adds the
#  checks CI does not render (style, figures, artifact hashes).  Runs the checks
#  a "best package" runs, in order:
#
#    1. NAMESPACE / man/ are in sync with the roxygen comments
#    2. R/ and tests/ are styler-clean and lintr-clean
#   2a. prose is free of filler phrases and comment antipatterns (see
#       dev/prose-tics.R; the contrastive "X, not Y" style is never gated)
#   2b. every hand-rolled sequence primitive is registered with a reason
#   2b2. every write is guarded or registered with a reason (dev/check-writers.R)
#   2b2b. man/ examples and vignettes follow the clean-script contract: no
#         unregistered seam, no copied oligo, no engine subprocess, no write
#         outside tempdir (dev/examples.yml)
#   2b2c. every rendering/exporting terminal names the chain of inputs it
#         carries, or registers the entry it cannot represent (dev/terminals.yml)
#   2b3. every position cast is guarded or registered with a reason (dev/check-casts.R)
#   2b3b. every formal is read or registered, and an exported `...` is read (dev/check-formals.R)
#   2b3c. every random draw is seeded or preserves the caller's stream (dev/check-rng.R)
#   2b3d. every reduction that drops a missing value is registered with a reason
#         (dev/check-missing.R)
#   2b3e. every bare `tibble::tibble()` is registered with a reason
#         (dev/check-empty-schema.R)
#   2b3f. every base predicate folds case or is registered (dev/check-case.R)
#   2b3g. every measured R idiom quoted in AGENTS.md is re-measured (dev/check-idioms.R)
#   2b3h. every top-level helper no body names is removed or registered
#         (dev/check-dead.R)
#   2b3i. no two functions share a body unless dev/deps-duplicates.yml declares
#         them, and no import or internal is unused (dev/audit-deps.R --strict)
#   2b3j. every `dev/check-*.R` is run by a step of this gate, and this map
#         names every step banner exactly once
#   2b3k. an assignment no code reads is removed or registered with a reason
#         (dev/check-unused.R)
#   2b3l. the newest shift commit (`fix(`/`docs(roadmap`) has a self-repair
#         log row dated its own day (dev/check-repair-row.R)
#   2b3m. a panel-level yield is 53 loci or a scoped pilot (dev/check-panel-yield.R)
#   2b3n. the wheat system's allele x arm matrix has a REF product and
#         allele-specific ALT arms (dev/check-wheat.R; skips without the
#         genome, naming the variable)
#   2b3o. no symbol ADR 0233 deleted survives anywhere in the tree
#         (dev/deleted.yml, dev/check-no-ghost.R)
#   2b3p. a speed-labelled wave has a dated profile artifact
#         (docs/metrics/profile/<date>-<label>/, dev/check-profile.R)
#   2b4. the current day's run metrics match the row contract (dev/metrics.R)
#   2c. every declared licence is installed or exempt (dev/check-licenses.R)
#   2d. the MCP contract is consistent (dev/check-mcp-parity.R)
#   2e. the exported surface is consistent (dev/check-user-api.R) and every
#       user-facing entry has at most eight arguments (dev/check-api-size.R)
#    3. every criterion is falsifiable; docs/INDEX.md and the artifact manifest
#       are consistent and fresh
#   3b. each registered replacement becomes a `supersedes` edge in the graph,
#       and every cross-file call is an edge
#    3c. every Rd example runs on a host without OligoArrayAux -- the macOS CI
#       leg installs BLAST+ only, so an example that reaches `pcr_efficiency()`
#       must sit in `\dontrun{}` (see dev/check-examples-noengine.R)
#    3d. the formal model's dependency-free selftest (dev/formal/README.md);
#       the CrossHair checks themselves need a venv and take ~5 min, so they
#       stay a manual run
#    4. spelling -- only with `--spelling`: English prose (README, man/, vignettes/)
#       is checked against `inst/WORDLIST`; the Russian NEWS.md/ROADMAP.md are out
#       of scope because `spelling` has no per-file exclusion
#    5. figures -- regenerate the figures from the engine and fail if a committed
#       one (man/figures, vignettes/figures/decision-*.svg) changed, so the
#       diagrams never drift from the pipeline (see dev/render-all.R).  By
#       default only the fast, offline decision trees are refreshed; `--render`
#       also redraws the heavy panels (target panel - needs genome
#       data/OligoArrayAux).  Skip the step with `--no-render`.
#    6. install smoke -- R CMD INSTALL must succeed
#    7. BiocCheck -- only with `--full`: the Bioconductor gate on the built
#       tarball.  Rule E1 (`checkExportsAreDocumented`) demands runnable examples
#       on >= 80 % of the pages that export an object; the support-site check is
#       the maintainer's operator action and is the one allowed ERROR
#    8. R CMD check -- only with `--full`: dev/test.R --full (parallel, ~7 min)
#       runs the complete suite, then the tarball is built and checked as CI does
#       (`R CMD build` applies .Rbuildignore and prebuilds + indexes the
#       vignettes; a source-directory check does neither and fails on .tmp/)
#
#  Modes:
#    --quick  routine loop: steps 1-3 only (roxygen, styler, lintr, criterion
#             fixtures, docs/artifacts); --spelling still adds step 4
#    --no-artifacts  skip step 3 (docs/artifacts).  Use in an isolated worktree:
#             the manifest hashes all of R/, so any edit makes 20 figures stale;
#             the coordinator regenerates it once, after the merge
#    default  the gate before a change lands: steps 1-3 + figures + install smoke
#             (spelling stays opt-in with --spelling)
#    --full   release gate: default + the whole suite via dev/test.R --full, then
#             R CMD build + R CMD check --as-cran on the tarball.  The suite is
#             not re-run inside R CMD check (that serial rerun cost ~30 min for
#             the same files); CI still runs it inside `R CMD check`.
#
#  roxygen2 may be absent (the documentation step then skips with a message).
#  styler and lintr are required: a gate that cannot lint must fail, because
#  "all checks passed" without a lint run proves nothing.
#  Run:  Rscript dev/check.R [--quick] [--full] [--spelling] [--render] [--no-render]
#                            [--no-artifacts]
# =============================================================================

script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
setwd(root)

full <- "--full" %in% commandArgs(trailingOnly = TRUE)
quick <- "--quick" %in% commandArgs(trailingOnly = TRUE)
spelling <- "--spelling" %in% commandArgs(trailingOnly = TRUE)
render <- "--render" %in% commandArgs(trailingOnly = TRUE)
no_render <- "--no-render" %in% commandArgs(trailingOnly = TRUE)
no_artifacts <- "--no-artifacts" %in% commandArgs(trailingOnly = TRUE)
if (quick && (full || render)) {
  stop("--quick is the routine loop; use --full/--render for the release gate", call. = FALSE)
}
failed <- character()

message("mode: ", if (quick) {
  "quick (routine loop)"
} else if (full) {
  "full (release gate)"
} else {
  "gate (install smoke)"
})

source(file.path(root, "dev", "check-reporter.R"))

step <- function(name, code) {
  message("\n== ", name, " ==")
  if (!is.null(step_result <- tryCatch(
    {
      code()
      NULL
    },
    error = function(e) e
  ))) {
    message("  FAIL ", conditionMessage(step_result))
    failed <<- c(failed, name)
  }
}

# 1. roxygen ----------------------------------------------------------------
step("documentation in sync", function() {
  if (!requireNamespace("roxygen2", quietly = TRUE)) {
    return(message("  skip (roxygen2 not installed)"))
  }
  # compare before/after roxygenise (not against git HEAD, which a dirty tree
  # would flag); a new or changed man/ file means the sources drifted
  snapshot <- function() {
    files <- c("NAMESPACE", list.files("man", pattern = "\\.Rd$", full.names = TRUE))
    vapply(files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1))
  }
  before <- snapshot()
  suppressMessages(roxygen2::roxygenise())
  if (!identical(before, snapshot())) stop("stale NAMESPACE/man - run roxygen2::roxygenise() and commit")
  # a quoted export means a non-syntactic name got in - almost always a roxygen
  # tag whose value swallowed prose (the bug that once broke R CMD INSTALL)
  if (any(grepl('export("', readLines("NAMESPACE", warn = FALSE), fixed = TRUE))) {
    stop("NAMESPACE has quoted exports - a roxygen tag likely swallowed text")
  }
  ok("NAMESPACE and man/ match the roxygen comments")
})

# 2. style + lint -----------------------------------------------------------
step("test surface", function() {
  # the strict CI policy (docs/decisions/0002): a gate with no tests to run is
  # not a green gate, and a missing testthat is a failure, not a skip
  if (!requireNamespace("testthat", quietly = TRUE)) {
    stop("testthat is required for the merge gate; install.packages(\"testthat\")")
  }
  tests <- list.files("tests/testthat", pattern = "^test-.*[.]R$")
  if (!length(tests)) stop("no tests/testthat/test-*.R files - the gate has nothing to run")
  ok(length(tests), " test file(s) present")
})

step("file size (ZT T7)", function() {
  # a file past 1200 lines is a seam the reviewer cannot see; the god-files were
  # split so this stays a real ceiling, not a snapshot of today's sizes
  files <- list.files("R", pattern = "[.]R$", full.names = TRUE)
  lines <- vapply(files, function(f) length(readLines(f, warn = FALSE)), integer(1))
  over <- files[lines > 1200L]
  if (length(over)) {
    stop(
      "R/ file(s) over 1200 lines: ",
      paste0(basename(over), " (", lines[lines > 1200L], ")", collapse = ", ")
    )
  }
  ok("no R/ file over 1200 lines")
})

step("style (styler)", function() {
  if (!requireNamespace("styler", quietly = TRUE)) stop("styler is required for the merge gate; install.packages(\"styler\")")
  styler::style_dir("R", dry = "fail")
  styler::style_dir("tests", dry = "fail")
  ok("R/ and tests/ are styler-clean")
})

step("lintr", function() {
  if (!requireNamespace("lintr", quietly = TRUE)) stop("lintr is required for the merge gate; install.packages(\"lintr\")")
  # object_usage_linter resolves package-internal symbols from a *loaded* build,
  # and this step runs before the install smoke; without loading the source a
  # stale/absent install floods every internal call with "no visible binding"
  if (requireNamespace("pkgload", quietly = TRUE)) {
    suppressMessages(pkgload::load_all(quiet = TRUE))
  }
  l <- lintr::lint_package()
  if (length(l)) {
    print(l)
    stop(length(l), " lint(s)")
  }
  ok("no lints")
})

# 2a. prose tics -------------------------------------------------------------
step("prose tics", function() {
  # filler phrases and comment antipatterns must stay empty; the contrastive
  # "X, not Y" teaching style is printed on demand and never gated
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("dev/prose-tics.R", "--check")
  )
  if (!identical(as.integer(status), 0L)) {
    stop("dev/prose-tics.R failed (status ", status, ")")
  }
  ok("no filler phrases or comment antipatterns")
})

# 2b. hand-roll registry + docs/artifacts graph ------------------------------
step("hand-roll registry", function() {
  # a function that reimplements a sequence primitive Biostrings/TmCalculator
  # already provides must be registered with a reason (see dev/check-handrolled.R)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-handrolled.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-handrolled.R failed (status ", status, ")")
  }
  ok("every hand-rolled sequence primitive is registered or replaced")
})

# 2b2. writer roster ---------------------------------------------------------
step("writer roster", function() {
  # every function that creates a file declares its names first (ADR 0029,
  # and its amendments 0030-0034); dev/writers.yml holds the justified helpers
  # 2b2a. a working script is an example: header, no unregistered seam, no
  # copied oligo, no engine subprocess, outputs under dev/out (dev/scripts.yml)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-dev-scripts.R")
  if (status != 0L) {
    stop("dev/check-dev-scripts.R failed (status ", status, ")")
  }

  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-writers.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-writers.R failed (status ", status, ")")
  }
  ok("every writer declares its names, or is registered with a reason")
})

# 2b2b. example code contract -------------------------------------------------
step("example code contract", function() {
  # a man/ example or a vignette chunk is a promise to a reader: the public
  # entry, no oligo copied out of a log, no engine subprocess, no write outside
  # tempdir (dev/examples.yml); a runnable example carries a header and a Run:
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-examples-clean.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-examples-clean.R failed (status ", status, ")")
  }
  ok("man/ examples and vignettes follow the clean-script contract")
})

# 2b2c. terminal chain -------------------------------------------------------
step("terminal chain", function() {
  # every terminal that renders or exports a design names the chain it carries;
  # an entry it cannot represent is registered in dev/terminals.yml with a
  # reason, and a stale row fails
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-terminals.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-terminals.R failed (status ", status, ")")
  }
  ok("every terminal names the chain it carries, or registers the entry it cannot represent")
})

# 2b3. position-cast roster --------------------------------------------------
step("position casts", function() {
  # every `as.integer()` on a position-like expression is guarded or justified
  # (ADR 0068 and its siblings); dev/casts.yml holds the internal casts
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-casts.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-casts.R failed (status ", status, ")")
  }
  ok("every position cast is guarded, or registered with a reason")
})

# 2b3b. formals ledger -------------------------------------------------------
step("formals ledger", function() {
  # an argument no body reads is not API (ADR 0106); dev/formals.yml justifies
  # the interface/protocol formals that must stay (ADR 0107); an exported `...`
  # must be forwarded or read (ZV146)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-formals.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-formals.R failed (status ", status, ")")
  }
  ok("every formal is read, or registered with a reason")
})

# 2b3c. RNG roster -----------------------------------------------------------
step("rng ledger", function() {
  # a draw is declared: seeded, or with the caller's stream preserved (ADR 0108);
  # dev/rng.yml justifies a draw that must stay outside a wrapper
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-rng.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-rng.R failed (status ", status, ")")
  }
  ok("every random draw is seeded or preserves the caller's stream")
})

# 2b3d. missing-value roster --------------------------------------------------
step("missing-value ledger", function() {
  # a reduction that drops a missing value is declared: keep the NA, or justify
  # the drop in dev/missing.yml (ADR 0130-0133; an unknown set is not a value)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-missing.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-missing.R failed (status ", status, ")")
  }
  ok("every dropped missing value is justified")
})

# 2b3e. empty-schema roster --------------------------------------------------
step("empty-schema ledger", function() {
  # an answer with no rows still keeps its documented columns: a bare 0x0
  # tibble is registered in dev/empty-schema.yml with a reason (ADR 0153)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-empty-schema.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-empty-schema.R failed (status ", status, ")")
  }
  ok("every bare 0x0 answer is justified")
})

# 2b3f. case roster ----------------------------------------------------------
step("case ledger", function() {
  # a base predicate written against the literal `ACGT` folds case in the same
  # body, or is registered in dev/case.yml with a reason (ADR 0160, ZV216)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-case.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-case.R failed (status ", status, ")")
  }
  ok("every base predicate folds case, or is registered with a reason")
})

# 2b3g. evidence conversion ---------------------------------------------------
step("evidence conversion", function() {
  # every ledger `test` row is classified in dev/evidence-buckets.csv, and a
  # `done` row carries the artefact its bucket demands (ADR 0231; the evidence
  # conversion plan).  A deletion must be named in the claims audit.
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-evidence.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-evidence.R failed (status ", status, ")")
  }
  ok("every evidence row is classified and its done rows carry an artefact")
})

# 2b3g. measured R idioms ----------------------------------------------------
step("R idiom ledger", function() {
  # a base-R claim in AGENTS.md is re-measured on every run, and the doc may
  # not drop a claim the gate quotes (ZV223)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-idioms.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-idioms.R failed (status ", status, ")")
  }
  ok("every measured R idiom in AGENTS.md still answers what the doc says")
})

# 2b3h. dead-helper roster ---------------------------------------------------
step("dead-helper ledger", function() {
  # a top-level helper no body names is removed, or registered in dev/dead.yml
  # with the reason it must stay (ADR 0165, ZV224)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-dead.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-dead.R failed (status ", status, ")")
  }
  ok("every uncalled helper is removed or registered with a reason")
})

# 2b3i. identical-body roster ------------------------------------------------
step("identical-body ledger", function() {
  # two top-level functions with byte-identical bodies are one rule written
  # twice unless they are a dispatch or registry pair; each pair is declared in
  # dev/deps-duplicates.yml, and the same run rejects an unused `Imports` entry
  # or an internal function nothing references (ADR 0173)
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("dev/audit-deps.R", "--strict")
  )
  if (!identical(as.integer(status), 0L)) {
    stop("dev/audit-deps.R --strict failed (status ", status, ")")
  }
  ok("no rule is written twice, and no import or internal is unused")
})

# 2b3j. every check script is run by this gate --------------------------------
step("gate script ledger", function() {
  # a file named `dev/check-*.R` promises a gate; one that no step runs is the
  # silent coverage hole ADR 0173 closed for the dependency audit, one script
  # down.  A mention inside a comment is not a call (ADR 0172), so the search
  # reads code only, and takes the quoted path a `system2()` or `source()` uses.
  gate_code <- function(lines) {
    code <- lines[!grepl("^\\s*#", lines)]
    paste(sub("\\s+#.*$", "", code), collapse = "\n")
  }
  run_by_gate <- function(script, code) {
    grepl(paste0("\"dev/", script, "\""), code, fixed = TRUE) ||
      grepl(paste0("\"", script, "\""), code, fixed = TRUE)
  }
  # self-test: a path in a comment is not a run, a quoted path is
  stopifnot(
    !run_by_gate("check-x.R", gate_code(c("# Rscript dev/check-x.R", "step()"))),
    run_by_gate("check-x.R", gate_code(c("source(\"dev/check-x.R\")")))
  )
  scripts <- setdiff(list.files("dev", "^check-.*\\.R$"), "check.R")
  lines <- readLines("dev/check.R")
  code <- gate_code(lines)
  unwired <- scripts[!vapply(scripts, run_by_gate, logical(1), code = code)]
  if (length(unwired)) {
    stop("dev/check.R runs no step for: ", paste(unwired, collapse = ", "))
  }

  # a gate that cannot read its subject fails; it does not skip (ADR 0217).
  # The tell is the skip message: an exit status of 0 from a gate that judged
  # nothing is a green light nobody earned.
  skips <- function(lines) any(grepl("message\\(\"skip", lines))
  stopifnot(
    skips('  message("skip (yaml not installed)")'),
    !skips('  stop("yaml is not installed: the ledger gate would judge nothing")')
  )
  skipped <- Filter(
    function(script) skips(readLines(file.path("dev", script), warn = FALSE)),
    scripts
  )
  if (length(skipped)) {
    stop("a gate skips instead of failing: ", paste(skipped, collapse = ", "))
  }

  # the same file carries two maps of its own steps: the list a reader sees
  # first, and the banner above each step.  They drift apart one line at a time
  # (this shift found `2e` twice and three banners no line named), so the two
  # label sets must be equal and the head must not repeat one.
  map_problems <- function(header_labels, banner_labels) {
    problems <- character()
    twice <- unique(header_labels[duplicated(header_labels)])
    if (length(twice)) {
      problems <- c(problems, paste0("listed twice in the head: ", paste(twice, collapse = ", ")))
    }
    only_head <- setdiff(header_labels, banner_labels)
    if (length(only_head)) {
      problems <- c(problems, paste0("no banner: ", paste(only_head, collapse = ", ")))
    }
    only_banner <- setdiff(banner_labels, header_labels)
    if (length(only_banner)) {
      problems <- c(problems, paste0("no line in the head: ", paste(only_banner, collapse = ", ")))
    }
    problems
  }
  # self-test: a repeated label, a head-only label and a banner-only label fail
  stopifnot(
    length(map_problems(c("1", "2"), c("2", "1"))) == 0L,
    length(map_problems(c("1", "2", "2"), c("1", "2"))) > 0L,
    length(map_problems(c("1", "9"), c("1"))) > 0L,
    length(map_problems(c("1"), c("1", "9"))) > 0L
  )
  labels_in <- function(lines, pattern) {
    sub(pattern, "\\1", grep(pattern, lines, value = TRUE))
  }
  first_code <- which(!grepl("^\\s*(#|$)", lines))[1L]
  head_lines <- lines[seq_len(first_code - 1L)]
  head_labels <- labels_in(head_lines, "^#\\s+([0-9][a-z0-9]*)\\..*$")
  banner_labels <- labels_in(lines[-seq_len(first_code - 1L)], "^# ([0-9][a-z0-9]*)\\..*$")
  drift <- map_problems(head_labels, banner_labels)
  if (length(drift)) {
    stop("dev/check.R step map: ", paste(drift, collapse = "; "))
  }
  ok(
    length(scripts), " check script(s) are run by this gate; ",
    length(head_labels), " step(s) are named once in the head and once in a banner"
  )
})

# 2b3k. unused-assignment roster ---------------------------------------------
step("unused-assignment ledger", function() {
  # an assignment no code reads is removed, or registered in dev/unused.yml with
  # the reason it stays; a read inside a template counts as a read (ADR 0190)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-unused.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-unused.R failed (status ", status, ")")
  }
  ok("every unread assignment is removed or registered with a reason")
})

# 2b3l. a shift leaves a repair row ------------------------------------------
step("shift repair row", function() {
  # a shift that commits a fix leaves a row in docs/plans/self-repair-log.md,
  # or the day's blockers/hour and MTTR are short by one (ADR 0182, ZV242)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-repair-row.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-repair-row.R failed (status ", status, ")")
  }
  ok("the newest shift commit has a self-repair log row")
})

# 2b3m. panel yield contract -------------------------------------------------
step("panel yield contract", function() {
  # a panel-level number needs 53 locus rows; a pilot must say so and name the
  # command that produces the rest (PANEL-53-YIELD-CONTRACT)
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-panel-yield.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-panel-yield.R failed (status ", status, ")")
  }
  ok("panel yield claims are 53 loci or a scoped pilot")
})

# 2b3n. the wheat system's matrix invariants --------------------------------
step("wheat system invariants", function() {
  # the design path's own regression: run the real wheat system and assert the
  # KASP allele x arm matrix (REF arm products, ALT arms are allele-specific,
  # no uncovered allele, one shared COM, one BLAST call).  Without
  # TIDYMARKERS_WHEAT_GENOME the script names the skip; no genome is invented.
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-wheat.R")
  if (identical(as.integer(status), 78L)) {
    return(message("  skip (TIDYMARKERS_WHEAT_GENOME is not set)"))
  }
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-wheat.R failed (status ", status, ")")
  }
  ok("the wheat REF arm products and each ALT arm is allele-specific")
})

# 2b3o. no deleted symbol survives ------------------------------------------
step("no ghost of a deleted symbol", function() {
  # ADR 0233 deletes a symbol instead of wrapping it; the list is
  # dev/deleted.yml, and an occurrence anywhere in the live tree is a shim
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-no-ghost.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-no-ghost.R failed (status ", status, ")")
  }
  ok("no occurrence of a deleted symbol in the live tree")
})

# 2b3p. a speed wave cites its profile ---------------------------------------
step("speed wave profile", function() {
  # phase F: a wave labelled **Speed.** must have its dated stage table,
  # counters and Rprof under docs/metrics/profile/<date>-<label>/
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-profile.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-profile.R failed (status ", status, ")")
  }
  ok("every speed-labelled wave has a dated profile artifact")
})

# 2b4. run metrics -----------------------------------------------------------
step("run metrics", function() {
  # a row of today's run metrics is data the report trusts; `--check` defaults
  # to today, and an earlier day is repaired by its own commit (ADR 0080)
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("dev/metrics.R", "--check")
  )
  if (!identical(as.integer(status), 0L)) {
    stop("dev/metrics.R --check failed (status ", status, ")")
  }
  ok("today's run metrics satisfy the row contract")
})

# 2c. licence invariant ------------------------------------------------------
step("licences", function() {
  # FOSS-only: a declared dependency whose licence is not permissive must fail
  # the gate here, not at the first install attempt on a fresh machine.
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-licenses.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-licenses.R failed (status ", status, ")")
  }
  ok("every installed dependency has a permissive licence")
})

# 2d. MCP contract ----------------------------------------------------------
step("mcp parity", function() {
  # the registry, the published schema, the handler arguments, the annotations,
  # the user-facing inventory and the J1-J7 tool paths are one contract
  # (ADR 0011 section 3); the gate is static and cheap enough for --quick
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("dev/check-mcp-parity.R")
  )
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-mcp-parity.R failed (status ", status, ")")
  }
  ok("MCP contract is consistent")
})

# 2e. exported surface -------------------------------------------------------
step("user api", function() {
  # ADR 0011 section 2: the release gate includes the exported-surface check,
  # so an export without a row, an unchained edge or a stale DOT fails here
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("dev/check-user-api.R")
  )
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-user-api.R failed (status ", status, ")")
  }
  # ADR 0225: the public entry stays readable - at most eight formals.
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("dev/check-api-size.R")
  )
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-api-size.R failed (status ", status, ")")
  }
  ok("exported surface is consistent, and every public entry has <= 8 arguments")
})

# 3. criterion fixtures + docs/artifacts graph ------------------------------
step("criterion fixtures", function() {
  # ZW1: a criterion without a fail fixture (or an exemption with a reason) must
  # block the pull request, not just fail a test later.  The ledger lives in
  # tests/testthat/helper-criterion-fixtures.R, which the script sources.
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-criteria.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-criteria.R failed (status ", status, ")")
  }
  ok("every registered criterion has a fail fixture or a reasoned exemption")
})

# 3b. graph edges ------------------------------------------------------------
step("hand-roll graph edges", function() {
  # injects `package::function` nodes + `supersedes` edges so the graph answers
  # "what replaced this hand-roll". Mutates the gitignored graphify-out/graph.json
  # (a developer tool, as GWASILIY does) and self-skips when the graph is absent.
  if (!file.exists("graphify-out/graph.json")) {
    return(message("  skip (no graphify-out/graph.json - CI has no graph)"))
  }
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/graphify-handrolled.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/graphify-handrolled.R failed (status ", status, ")")
  }
  ok("hand-roll replacements are in the graph as `supersedes` edges")
})

step("cross-file call edges", function() {
  # the AST pass resolves `calls` only inside one file (0 of 747 crossed a file),
  # so every community was a file island. This deterministic post-pass re-reads
  # R/ with srcref attribution and adds the missing edges. Same artifact as the
  # step above: it mutates the gitignored graph and self-skips without it.
  if (!file.exists("graphify-out/graph.json")) {
    return(message("  skip (no graphify-out/graph.json - CI has no graph)"))
  }
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/graphify-calls.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/graphify-calls.R failed (status ", status, ")")
  }
  ok("cross-file `calls` edges are in the graph")
})

step("docs/artifacts", function() {
  # the code graph's limits are part of the docs contract; this self-skips when
  # graphify-out/ is absent (CI has no graph, and it is a developer tool)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("dev/graphify-health.R", "--check"))
  if (!identical(as.integer(status), 0L)) {
    stop("dev/graphify-health.R failed (status ", status, ")")
  }
  # attention list, not a proof: word-based, so an honest scope note trips it too
  status <- system2(file.path(R.home("bin"), "Rscript"), c("dev/audit-remainders.R", "--check"))
  if (!identical(as.integer(status), 0L)) {
    stop("dev/audit-remainders.R failed (status ", status, ")")
  }
  if (no_artifacts) {
    return(message("  skip (--no-artifacts; regenerate after the merge)"))
  }
  for (script in c("dev/check-docs.R", "dev/check-artifacts.R")) {
    status <- system2(file.path(R.home("bin"), "Rscript"), script)
    if (!identical(as.integer(status), 0L)) {
      stop(script, " failed (status ", status, ")")
    }
  }
  ok("docs index, artifact manifest and roadmap remainders are consistent")
})

# 3c. examples without the engine ----------------------------------------
step("examples (no engine)", function() {
  if (quick) {
    return(message("  skip (--quick)"))
  }
  if (!requireNamespace("pkgload", quietly = TRUE)) {
    return(message("  skip (pkgload not installed)"))
  }
  # the macOS CI leg has no OligoArrayAux, so an example that reaches
  # pcr_efficiency() aborts there and R CMD check stops on that Rd file. This
  # host has the engine, so the only way to see the gap is to emulate the leg.
  status <- system2(file.path(R.home("bin"), "Rscript"), "dev/check-examples-noengine.R")
  if (!identical(as.integer(status), 0L)) {
    stop("dev/check-examples-noengine.R failed (status ", status, ")")
  }
})

# 3d. formal model (selftest) -----------------------------------------------
step("formal model (selftest)", function() {
  python <- Sys.which("python3")
  if (!nzchar(python)) {
    return(message("  skip (python3 not installed)"))
  }
  # The CrossHair checks (dev/formal/README.md) need a venv and ~5 min; the
  # selftest needs nothing and catches an algebra regression in the model.
  out <- suppressWarnings(system2(
    python, file.path("dev", "formal", "lexicographic_order.py"),
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    message(paste(out, collapse = "\n"))
    stop("dev/formal/lexicographic_order.py selftest failed")
  }
  if (!any(grepl("selftest ok", out, fixed = TRUE))) {
    stop("dev/formal/lexicographic_order.py printed no 'selftest ok'")
  }
  ok("the lexicographic-ordering model passes its selftest")
})

# 4. spelling ---------------------------------------------------------------
step("spelling", function() {
  if (quick && !spelling) {
    return(message("  skip (--quick)"))
  }
  if (!spelling) {
    return(message("  skip (pass --spelling)"))
  }
  if (!requireNamespace("spelling", quietly = TRUE)) {
    return(message("  skip (spelling not installed)"))
  }
  # English prose only: `NEWS.md` and `ROADMAP.md` are Russian and
  # `spell_check_package()` has no per-file exclusion. `inst/WORDLIST` holds the
  # technical terms (chemistries, package names, gene/locus IDs).
  ignore <- readLines("inst/WORDLIST", warn = FALSE)
  files <- c(
    "README.md",
    list.files("man", pattern = "[.]Rd$", full.names = TRUE),
    list.files("vignettes", pattern = "[.]Rmd$", full.names = TRUE)
  )
  words <- spelling::spell_check_files(files, ignore = ignore, lang = "en_US")
  if (nrow(words)) {
    print(words)
    stop(nrow(words), " unknown word(s)")
  }
  ok("no unknown words in the English prose")
})

# 5. figures ----------------------------------------------------------------
step("figures (auto-render)", function() {
  if (quick) {
    return(message("  skip (--quick)"))
  }
  if (no_render) {
    return(message("  skip (--no-render)"))
  }
  # the layout engine is vendored under .tools/elk (ELK + libavoid), so graphviz
  # `dot` is no longer involved.  Its JS dependencies are installed per
  # checkout and git-ignored, so a missing engine is a hard failure with the
  # command that installs it: the figures could not be regenerated
  solver <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("-e", shQuote("pkgload::load_all(quiet = TRUE); quit(status = as.integer(!decision_solver_available()))"))
  )
  if (!identical(as.integer(solver), 0L)) {
    stop(
      "the layout engine is not runnable: install it with `cd .tools/elk && ",
      "npm ci --no-audit --no-fund` (see .tools/elk/README.md)",
      call. = FALSE
    )
  }
  # the figures are code: regenerate every one from the engine, then fail only if a
  # *committed* figure changed - so the update is deliberate and committed, never
  # a silent drift.  Both homes are covered: the README pair in man/figures and
  # the per-chemistry decision SVGs the vignettes embed.
  figs <- c(
    list.files("man/figures", pattern = "[.](png|svg)$", full.names = TRUE),
    Sys.glob("vignettes/figures/decision-*.svg")
  )
  md5 <- function() vapply(figs, function(f) unname(tools::md5sum(f)), character(1))
  before <- md5()
  # `targets` is the freshness holder when it is installed: it reruns only the
  # targets the change invalidated (see dev/targets/_targets.R).  Without it,
  # render everything exactly as before.  The md5 compare below is the check in
  # both paths, so a new engine that skips a figure still fails the gate.
  rscript <- file.path(R.home("bin"), "Rscript")
  # the heavy panels are deliberately outside the pipeline, so `--render` keeps
  # the direct runner; the fast default uses targets when it is installed
  if (!render && requireNamespace("targets", quietly = TRUE)) {
    system2(rscript, c("dev/targets.R", "--make"))
  } else {
    args <- if (render) character() else c("--skip-heavy", "--skip-example")
    system2(rscript, c("dev/render-all.R", args))
  }
  after <- md5()
  changed <- figs[is.na(before) | before != after]
  if (length(changed)) {
    stop("generated figures changed - review and commit ", paste(basename(changed), collapse = ", "))
  }
  ok("generated figures are in sync with the engine")
})

# 6. install smoke ----------------------------------------------------------
step("install (smoke)", function() {
  if (quick) {
    return(message("  skip (--quick; the install smoke is in the default/release gate)"))
  }
  lib <- tempfile("kasp-check-lib-")
  dir.create(lib)
  on.exit(unlink(lib, recursive = TRUE), add = TRUE)
  # --no-byte-compile keeps the smoke fast; `--full` still byte-compiles via
  # R CMD check, so compile problems are not lost
  out <- suppressWarnings(system2("R",
    c("CMD", "INSTALL", "--no-docs", "--no-help", "--no-byte-compile", "-l", shQuote(lib), "."),
    stdout = TRUE, stderr = TRUE
  ))
  if (!identical(attr(out, "status"), NULL) && !identical(as.integer(attr(out, "status")), 0L)) {
    cat(out, sep = "\n")
    stop("R CMD INSTALL failed - the package does not build/load")
  }
  ok("the package installs cleanly")
})

# 7. BiocCheck --------------------------------------------------------------
step("BiocCheck", function() {
  if (!full) {
    return(message("  skip (pass --full to run the Bioconductor gate)"))
  }
  if (!requireNamespace("BiocCheck", quietly = TRUE)) {
    return(message("  skip (install it with BiocManager::install(\"BiocCheck\"))"))
  }
  work <- tempfile("tm-bioc-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  # Judge the tarball, not the dirty tree: a source-directory run also scores
  # .git/, .tmp/ and its own output folder (see ZY9 in ROADMAP.md).
  expr <- paste0(
    "setwd(", shQuote(work), "); ",
    "system2(\"R\", c(\"CMD\", \"build\", \"--no-manual\", ",
    "\"--no-build-vignettes\", ", shQuote(root), ")); ",
    "f <- Sys.glob(\"tidymarkers_*.tar.gz\"); ",
    "if (!length(f)) stop(\"R CMD build failed\"); ",
    # The support-site check calls
    # https://support.bioconductor.org/api/email/<maintainer>. That is an
    # operator action (register the address once), not a package gate, and the
    # endpoint answers HTTP 429 under load, which made a local --full run wait
    # on the network. The real registration is checked when the package is
    # submitted; the local gate skips only that one request.
    "assignInNamespace(\"checkSupportReg\", function(email) TRUE, \"BiocCheck\"); ",
    "BiocCheck::BiocCheck(f[[1L]], checkDir = tempfile(), verbose = FALSE)"
  )
  out <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"), c("-e", shQuote(expr)),
    stdout = TRUE, stderr = TRUE
  ))
  if (!any(grepl("BiocCheck v[0-9]", out))) {
    cat(out, sep = "\n")
    stop("BiocCheck did not run to completion")
  }
  errs <- grep("ERROR:", out, value = TRUE)
  warns <- grep("WARNING:", out, value = TRUE)
  # The support-site check needs the maintainer's address registered at
  # support.bioconductor.org -- an operator action (it answers HTTP 429 under
  # load), so it is the one allowed ERROR.  `.Deprecated()` is how this package
  # retires an argument, so BiocCheck's "no .Deprecated usage" warning is a
  # false positive; both exceptions are named, nothing else is.
  errs_bad <- errs[!grepl("Support Site", errs, fixed = TRUE)]
  warns_bad <- warns[!grepl(".Deprecated", warns, fixed = TRUE)]
  if (length(errs_bad) || length(warns_bad)) {
    cat(out, sep = "\n")
    stop(
      "BiocCheck regressed: ", length(errs_bad), " unexpected ERROR(s), ",
      length(warns_bad), " unexpected WARNING(s)"
    )
  }
  ok("BiocCheck clean apart from the operator-run support-site check")
})

# 8. R CMD check ------------------------------------------------------------
step("R CMD check", function() {
  if (!full) {
    return(message("  skip (pass --full to build and check)"))
  }
  # Run the suite through the parallel runner once (the SOCK files are sequenced
  # there); R CMD check's own serial rerun costs ~30 min for the same files.
  if (!identical(as.integer(system2("Rscript", c("dev/test.R", "--full"))), 0L)) {
    stop("dev/test.R --full failed")
  }
  ok("the full test suite passes (parallel)")

  work <- tempfile("tm-check-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  old <- setwd(work)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  # Build first, as CI does: a check of the source directory ignores
  # .Rbuildignore (it descends into .tmp/, graphify-out/ and stale *.Rcheck
  # trees and fails on non-portable paths), and the build is what prebuilds the
  # vignettes into inst/doc -- the index R CMD check requires.
  build <- suppressWarnings(system2("R", c("CMD", "build", "--no-manual", root),
    stdout = TRUE, stderr = TRUE
  ))
  tarball <- Sys.glob("tidymarkers_*.tar.gz")
  if (!length(tarball)) {
    cat(build, sep = "\n")
    stop("R CMD build failed")
  }
  # `_R_CHECK_FORCE_SUGGESTS_=false` matches CI's *installed* suggests: the
  # heavy annotation/BLAST/Rsubread packages are optional here (see AGENTS.md).
  status <- system2("R", c(
    "CMD", "check", "--no-manual", "--as-cran", "--no-tests",
    shQuote(tarball[[1L]])
  ), env = "_R_CHECK_FORCE_SUGGESTS_=false")
  if (!identical(as.integer(status), 0L)) {
    log <- file.path(getwd(), "tidymarkers.Rcheck", "00check.log")
    if (file.exists(log)) {
      bad <- grep("ERROR|WARNING", readLines(log, warn = FALSE), value = TRUE)
      cat(bad, sep = "\n")
    }
    stop("R CMD check failed (status ", status, ")")
  }
  ok("R CMD check clean")
})

# summary -------------------------------------------------------------------
message()
if (length(failed)) {
  message("FAILED: ", paste(failed, collapse = ", "))
  quit(status = 1L)
}
message("all checks passed")
