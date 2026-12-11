#!/usr/bin/env Rscript
# =============================================================================
#  dev/check-rng.R  --  a random draw is declared, and leaves the stream alone
# =============================================================================
#  ADR 0108 named the rule: the reproducibility contract compares two runs byte
#  for byte, so a package function that advances the caller's `.Random.seed`
#  changes a later draw without changing any input.  `marker_export_outcomes()`
#  did exactly that: its salt was a bare `sample()`, and a seeded script that
#  exported outcomes produced different numbers afterwards.
#
#  A top-level function in R/ that calls an RNG primitive must draw under a
#  wrapper that names the seed (`withr::with_seed()`) or restores the caller's
#  stream (`withr::with_preserve_seed()`), or be registered in `dev/rng.yml`
#  with a reason.  `set.seed()` and `RNGkind()` alone are not wrappers: they
#  reset the caller's stream just as surely as a bare draw advances it.
#
#  A default argument is a draw site: `function(n = sample.int(10L, 1L))` draws
#  on every call, in the caller's stream, exactly like a draw in the body.  The
#  scan therefore reads the whole definition, not only `[[3L]]` (ZV257).
#
#  The roster names every random-variate function `stats` exports (the `r*`
#  families), base's `sample`/`sample.int` and the stream setters `set.seed()`,
#  `RNGkind()` and `RNGversion()`, plus `r2dtable()`, `rWishart()` and the
#  undocumented `rfree1way()`.  It is a declared list, not a grep of the
#  namespace: stats exports `relevel()` and `residuals()`, so `^r` is not a
#  test for randomness.  A primitive R core adds later needs a roster row here
#  (ADR 0109).
#
#  Fails when:
#    - an undeclared draw has no ledger entry          (new bare draw)
#    - a ledger entry no longer covers a draw          (stale justification)
#    - an entry has no reason
#  Passes a built-in self-test on every run, so a scanner that stopped matching
#  is caught.
#
#  Run:  Rscript dev/check-rng.R
# =============================================================================

root <- local({
  script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script)) dirname(dirname(normalizePath(sub("^--file=", "", script[[1L]])))) else getwd()
})
setwd(root)

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ledger gate would judge nothing")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

rng_primitive <- c(
  "sample", "sample.int", "set.seed", "RNGkind", "RNGversion",
  paste0("r", c(
    "beta", "binom", "cauchy", "chisq", "exp", "f", "gamma", "geom",
    "hyper", "lnorm", "logis", "multinom", "nbinom", "norm", "pois",
    "signrank", "smirnov", "t", "unif", "weibull", "wilcox"
  )),
  "r2dtable", "rWishart",
  # `rfree1way()` is undocumented and absent from some R builds; scan it only
  # where the function exists so the self-test cannot fail on the build.
  if (exists("rfree1way", envir = baseenv(), mode = "function") ||
    exists("rfree1way", envir = asNamespace("stats"), mode = "function")) {
    "rfree1way"
  }
)
rng_wrapper <- c("with_seed", "with_preserve_seed")

# The bare name of a call head: `sample`, `base::sample` and `withr::with_seed`
# all resolve to their last component.
head_name <- function(call) {
  if (!is.call(call)) {
    return(NA_character_)
  }
  head <- tryCatch(call[[1L]], error = function(e) NULL)
  if (is.name(head)) {
    return(as.character(head))
  }
  if (is.call(head) && as.character(head[[1L]]) %in% c("::", ":::")) {
    return(as.character(head[[3L]]))
  }
  NA_character_
}

# Every RNG primitive a body calls outside a seed wrapper, as `primitive` keys.
bare_draws <- function(body) {
  out <- character()
  walk <- function(x, wrapped) {
    if (is.call(x)) {
      name <- head_name(x)
      inner <- wrapped || (!is.na(name) && name %in% rng_wrapper)
      if (!wrapped && !is.na(name) && name %in% rng_primitive) {
        out <<- c(out, name)
      }
      for (i in seq_along(x)) {
        if (!is.null(x[[i]]) && !is.name(x[[i]])) {
          walk(x[[i]], inner)
        }
      }
    } else if (is.pairlist(x) || is.list(x)) {
      for (i in seq_along(x)) {
        # a formal without a default is the empty symbol; forcing it errors
        if (identical(x[[i]], quote(expr = ))) next
        walk(x[[i]], wrapped)
      }
    }
    invisible(NULL)
  }
  walk(body, FALSE)
  unique(out)
}

units_in <- function(paths) {
  units <- list()
  for (path in paths) {
    for (expr in parse(path, keep.source = FALSE)) {
      if (!is.call(expr) || !as.character(expr[[1L]]) %in% c("<-", "=")) next
      rhs <- expr[[3L]]
      if (!is.call(rhs) || !identical(rhs[[1L]], as.name("function"))) next
      units[[as.character(expr[[2L]])]] <- rhs
    }
  }
  units
}

scan_keys <- function(units) {
  keys <- character()
  for (unit in names(units)) {
    # the whole definition: a default argument draws as surely as the body
    draws <- bare_draws(units[[unit]])
    if (length(draws)) {
      keys <- c(keys, paste0(unit, "|", draws))
    }
  }
  sort(unique(keys))
}

registry <- function() {
  path <- "dev/rng.yml"
  if (!file.exists(path)) {
    return(list())
  }
  yaml::read_yaml(path)$entries
}

covered <- function(entry, keys) {
  units <- sub("\\|.*$", "", keys)
  hit <- if (!is.null(entry$pattern)) grepl(entry$pattern, units) else units == entry$symbol
  keys[hit]
}

check_rng <- function(entries, keys) {
  problems <- character()
  if (!length(keys)) {
    if (length(entries)) {
      problems <- c(problems, "dev/rng.yml is stale: no draw is covered")
    }
    return(problems)
  }
  if (!length(entries)) {
    return(paste0("undeclared RNG draw (wrap it, or register it in dev/rng.yml): ", keys))
  }
  reasons <- vapply(entries, function(e) e$reason %||% "", character(1))
  if (any(!nzchar(reasons))) {
    problems <- c(problems, "dev/rng.yml entry without a reason")
  }
  justified <- character()
  for (entry in entries) {
    hit <- covered(entry, keys)
    if (!length(hit)) {
      label <- entry$pattern %||% entry$symbol %||% "<unnamed>"
      problems <- c(
        problems,
        paste0("dev/rng.yml is stale: ", label, " no longer covers a draw")
      )
    }
    justified <- c(justified, hit)
  }
  unregistered <- setdiff(keys, justified)
  if (length(unregistered)) {
    problems <- c(
      problems,
      paste0("undeclared RNG draw (wrap it, or register it in dev/rng.yml): ", unregistered)
    )
  }
  problems
}

self_test <- function() {
  texts <- c(
    bare = "function() sample(1:10, 1L)",
    namespaced_bare = "function() base::runif(1L)",
    namespaced_gamma = "function() stats::rgamma(1L, 1)",
    bare_set_seed = "function() set.seed(1L)",
    seeded = "function() withr::with_seed(1L, sample(1:10, 1L))",
    preserved = "function() withr::with_preserve_seed({set.seed(NULL); runif(1L)})",
    wrapped_seed = "function() withr::with_preserve_seed(set.seed(1L))",
    reset = "function() {set.seed(1L); rnorm(1L)}",
    default_draw = "function(n = runif(1L)) n",
    default_seeded = "function(n = withr::with_seed(1L, runif(1L))) n"
  )
  units <- list()
  for (name in names(texts)) {
    units[[name]] <- parse(text = texts[[name]])[[1L]]
  }
  keys <- scan_keys(units)
  expected <- sort(c(
    "bare|sample", "namespaced_bare|runif", "namespaced_gamma|rgamma",
    "bare_set_seed|set.seed", "reset|rnorm", "reset|set.seed",
    "default_draw|runif"
  ))
  if (!identical(keys, expected)) {
    stop("self-test: the scanner did not report the bare draws")
  }
  # Every roster name must exist and be scanned: a row that names no function,
  # or one the walker cannot see, fails here instead of shrinking the gate.
  for (primitive in rng_primitive) {
    found <- exists(primitive, envir = baseenv(), mode = "function") ||
      exists(primitive, envir = asNamespace("stats"), mode = "function")
    if (!found) {
      stop("self-test: roster name is not a function: ", primitive)
    }
    probe <- parse(text = paste0("function() ", primitive, "()"))[[1L]]
    seen <- scan_keys(list(probe = probe))
    if (!identical(seen, paste0("probe|", primitive))) {
      stop("self-test: roster primitive not scanned: ", primitive)
    }
  }
  empty <- check_rng(list(), keys)
  if (length(empty) != length(keys)) {
    stop("self-test: an empty ledger did not fail every draw")
  }
  ok <- check_rng(
    lapply(expected, function(key) {
      list(symbol = sub("\\|.*$", "", key), reason = "self-test")
    }),
    keys
  )
  if (length(ok)) {
    stop("self-test: a fully registered ledger was flagged")
  }
  stale <- check_rng(
    c(
      lapply(expected, function(key) {
        list(symbol = sub("\\|.*$", "", key), reason = "self-test")
      }),
      list(list(symbol = "seeded", reason = "self-test"))
    ),
    keys
  )
  if (!any(grepl("stale", stale))) {
    stop("self-test: a stale entry was accepted")
  }
  invisible(TRUE)
}

self_test()
units <- units_in(list.files("R", pattern = "[.]R$", full.names = TRUE))
keys <- scan_keys(units)
entries <- registry()
problems <- check_rng(entries, keys)

if (length(problems)) {
  cat("RNG gate failed:\n")
  cat(paste0("  - ", problems, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "  ok   ", length(keys), " declared RNG draw(s), ", length(entries),
  " ledger entr", if (length(entries) == 1L) "y" else "ies",
  "; self-test passed\n",
  sep = ""
)
