# =============================================================================
#  marker_tools.R  --  locating and installing the external command-line tools
# =============================================================================
#  Two optional, non-R dependencies back parts of the pipeline:
#
#    * OligoArrayAux (`hybrid-min`/`hybrid-ss-min`) - the dG engine DECIPHER
#      drives; needs its data tables in `UNAFOLDDAT`.
#    * NCBI BLAST+ (`blastn`/`makeblastdb`) - the indexed genome scan (rBLAST).
#
#  They are found the same way everywhere: an explicit option/path first, then a
#  project-scoped `.tools/` (dev checkouts), then the user cache
#  (`marker_cache_dir()/tools`, where `marker_install_tools()` builds them), then the
#  system `PATH`.  Callers that hand the tool name to another library (DECIPHER,
#  rBLAST) wrap the call in `with_oligoarrayaux()`/`with_blast()` so the resolved
#  `PATH`/`UNAFOLDDAT` apply only for the duration of that call.
# =============================================================================

#' Find an executable in a tool directory (as `<dir>/bin/<exe>` or `<dir>/<exe>`)
#' @keywords internal
#' @noRd
find_exe <- function(dir, names) {
  for (sub in c("bin", "")) {
    for (nm in names) {
      p <- fs::path(dir, sub, nm)
      if (fs::file_exists(p)) {
        return(fs::path(p))
      }
    }
  }
  NULL
}

#' Project-scoped `.tools/` directories, from the working directory upward
#' @keywords internal
#' @noRd
project_tools_dirs <- function() {
  out <- character()
  d <- getwd()
  repeat {
    out <- c(out, fs::path(d, ".tools"))
    up <- fs::path_dir(d)
    if (identical(up, d)) break
    d <- up
  }
  out
}

#' User cache `tools/` directory (created by `marker_install_tools()`)
#' @keywords internal
#' @noRd
cache_tools_dir <- function() fs::path(tools::R_user_dir("tidymarkers", "cache"), "tools")

#' Candidate tool directories, in resolution order (option first, `PATH` last)
#' @keywords internal
#' @noRd
tool_dirs <- function(opt) {
  o <- getOption(opt)
  c(if (!is.null(o)) fs::path(o), project_tools_dirs(), cache_tools_dir())
}

#' Resolve OligoArrayAux (executable + data tables)
#'
#' Memoised for the session: `oligo_dg()` asks on every oligo, and the answer
#' only changes when a tool is installed (`marker_install_tools()` clears the
#' memo).  The key carries the option and the working directory, which also
#' decide the answer.
#'
#' @return `NULL` when not found, else `list(exe, bin, dat, ss)` (`dat` is `NA`
#'   when the `UNAFOLDDAT` tables were not found next to the executable; `ss` is
#'   whether `hybrid-ss-min`, the folding entry point, sits beside `exe`).
#' @keywords internal
#' @noRd
oligoarrayaux_paths <- function() {
  key <- paste("oligoarrayaux", getwd(),
    getOption("tidymarkers.oligoarrayaux", ""), Sys.getenv("PATH"),
    sep = "|"
  )
  session_memo(key, {
    exe <- NULL
    for (d in tool_dirs("tidymarkers.oligoarrayaux")) {
      exe <- find_exe(d, c("hybrid-min", "hybrid-min.exe"))
      if (!is.null(exe)) break
    }
    if (is.null(exe)) {
      p <- Sys.which("hybrid-min")
      if (nzchar(p)) exe <- fs::path(p)
    }
    if (is.null(exe)) {
      NULL
    } else {
      prefix <- fs::path_dir(exe)
      if (identical(fs::path_file(prefix), "bin")) prefix <- fs::path_dir(prefix)
      dat <- fs::path(prefix, "share", "oligoarrayaux")
      # `hybrid-ss-min` is probed here rather than by every `marker_engines()`
      # call: `fs::file_exists()` was 69 us of that call's 106 us
      ss <- c("hybrid-ss-min", "hybrid-ss-min.exe")
      bin_dir <- fs::path_dir(exe)
      list(
        exe = exe, bin = bin_dir,
        dat = if (fs::dir_exists(dat)) dat else NA_character_,
        ss = any(fs::file_exists(fs::path(bin_dir, ss)))
      )
    }
  })
}

#' Run `code` with OligoArrayAux on `PATH` and `UNAFOLDDAT` set (when found)
#'
#' DECIPHER calls `hybrid-min` by name, so a resolved build must be exposed both
#' ways - only for the duration of the wrapped call.
#' @keywords internal
#' @noRd
with_oligoarrayaux <- function(code) {
  p <- oligoarrayaux_paths()
  if (is.null(p)) {
    return(force(code))
  }
  env <- c(PATH = paste(p$bin, Sys.getenv("PATH"), sep = .Platform$path.sep))
  if (!is.na(p$dat)) env <- c(env, UNAFOLDDAT = p$dat)
  withr::with_envvar(env, code)
}

#' Resolve the NCBI BLAST+ `bin` directory
#'
#' Memoised for the session, keyed on the option and working directory.
#' @return `NULL` when both `blastn` and `makeblastdb` are not found together.
#' @keywords internal
#' @noRd
blast_bin <- function() {
  key <- paste("blast", getwd(), getOption("tidymarkers.blast", ""),
    Sys.getenv("PATH"),
    sep = "|"
  )
  session_memo(key, {
    out <- NULL
    for (d in tool_dirs("tidymarkers.blast")) {
      b <- find_exe(d, c("blastn", "blastn.exe"))
      m <- find_exe(d, c("makeblastdb", "makeblastdb.exe"))
      if (!is.null(b) && !is.null(m)) {
        out <- fs::path_dir(b)
        break
      }
    }
    # the `PATH` fallback lives here, not in `has_blast()`, so the two `Sys.which()`
    # calls are paid once per session (14 us each on a call in a tight loop)
    if (is.null(out) && nzchar(Sys.which("blastn")) && nzchar(Sys.which("makeblastdb"))) {
      out <- fs::path_dir(fs::path(Sys.which("blastn")))
    }
    out
  })
}

#' Run `code` with a resolved BLAST+ `bin` directory on `PATH` (when found)
#' @keywords internal
#' @noRd
with_blast <- function(code) {
  d <- blast_bin()
  if (is.null(d)) {
    return(force(code))
  }
  withr::with_path(d, code)
}

#' sha256 of a file via the first available system tool (`NA` when none)
#' @keywords internal
#' @noRd
sha256_of <- function(path) {
  probes <- list(
    c("sha256sum", path),
    c("shasum", "-a", "256", path),
    c("openssl", "dgst", "-sha256", path)
  )
  for (probe in probes) {
    if (!nzchar(Sys.which(probe[[1L]]))) next
    out <- suppressWarnings(tryCatch(
      system2(probe[[1L]], probe[-1L], stdout = TRUE, stderr = FALSE),
      error = function(e) character()
    ))
    tok <- purrr::list_c(stringr::str_extract_all(out, "[0-9a-f]{64}"))
    if (length(tok)) {
      return(tok[[1L]])
    }
  }
  NA_character_
}

#' The environment entry that points UNAFold at its data tables
#'
#' `system2(env = ...)` cannot carry this on Windows: it appends a literal
#' `NAME=value` argument after the program name (R's `system2.Rd`), and the C
#' program reads the data path as an input sequence.  Callers pass the result to
#' `withr::with_envvar()` instead.
#' @return a named character vector, empty when `dat` is unknown.
#' @keywords internal
#' @noRd
oligoarrayaux_env <- function(dat) {
  if (length(dat) != 1L || is.na(dat) || !nzchar(dat)) {
    character(0)
  } else {
    c(UNAFOLDDAT = as.character(dat))
  }
}

#' Smoke-test an OligoArrayAux `bin`/`dat` pair (one duplex, one number)
#' @keywords internal
#' @noRd
oligoarrayaux_works <- function(bin, dat) {
  exe <- fs::path(bin, if (.Platform$OS.type == "windows") "hybrid-min.exe" else "hybrid-min")
  if (!fs::file_exists(exe)) {
    return(FALSE)
  }
  out <- suppressWarnings(withr::with_envvar(
    oligoarrayaux_env(dat),
    system2(
      exe,
      c(
        "-n", "DNA", "-t", "37", "-T", "37", "-N", "0.05", "-E", "-q",
        "ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT"
      ),
      stdout = TRUE, stderr = FALSE
    )
  ))
  dg <- suppressWarnings(as.numeric(out))
  # a perfect 20-mer homoduplex is stabilising: a positive number here means the
  # data tables never reached the program (the Windows `env=` bug read +1.75)
  length(out) == 1L && is.finite(dg) && dg < 0
}

#' @keywords internal
#' @noRd
run_step <- function(command, args = character(), dir = NULL) {
  status <- if (is.null(dir)) system2(command, args) else withr::with_dir(dir, system2(command, args))
  if (!identical(as.integer(status), 0L)) {
    abort_msg("'{command}' failed (status {status}).")
  }
  invisible()
}

#' Install the vendored decision-graph layout engine
#'
#' `npm ci` in the engine's source directory, from the tracked
#' `package-lock.json`, reusing the npm cache (`--prefer-offline`); nothing is
#' downloaded when the cache already holds the pinned tarballs.  The install is
#' idempotent and its success is proved by *running* the engine on a two-box
#' graph ([decision_solver_probe()]), never by finding a directory.
#'
#' When no engine sources are visible (the installed package does not ship
#' `.tools/elk`), the function says so and returns `NULL`: the caller's render
#' then raises `marker_layout_missing` with the same instruction.
#'
#' @param dir the engine directory; defaults to the resolved vendored path.
#' @param force run `npm ci` even when the engine already runs.
#' @return `dir`, invisibly, or `NULL` when there are no sources to install.
#' @keywords internal
#' @noRd
marker_install_layout_engine <- function(dir = decision_solver_dir(), force = FALSE) {
  if (is.na(dir) || !file.exists(file.path(dir, "package.json"))) {
    cli::cli_alert_info(gettext(
      "No vendored decision layout engine sources were found; nothing to install."
    ))
    return(invisible(NULL))
  }
  probe <- decision_solver_probe(dir)
  if (!force && isTRUE(probe$ok)) {
    session_memo_clear()
    cli::cli_alert_success(gettextf(
      "The decision layout engine is already installed in '%s' (%s).",
      dir, decision_engine_label(dir)
    ))
    return(invisible(dir))
  }
  npm <- Sys.which("npm")
  if (!nzchar(npm)) {
    abort_msg(
      "'npm' was not found on the PATH.",
      i = "Install Node.js (npm ships with it) and retry."
    )
  }
  # node_modules is this function's own output: a link at the name would send
  # the install outside the engine directory (ADR 0033)
  refuse_links(dir, "node_modules")
  cli::cli_alert_info(gettext(
    "Installing the decision layout engine (npm ci) in {.path {dir}} ..."
  ))
  out <- withr::with_dir(
    dir,
    suppressWarnings(system2(
      npm, c("ci", "--no-audit", "--no-fund", "--prefer-offline"),
      stdout = TRUE, stderr = TRUE
    ))
  )
  status <- attr(out, "status") %||% 0L
  if (!identical(as.integer(status), 0L)) {
    abort_msg(
      "'npm ci' failed in {.path {dir}}.",
      x = paste(utils::tail(out, 5L), collapse = "\n")
    )
  }
  probe <- decision_solver_probe(dir)
  if (!isTRUE(probe$ok)) {
    abort_msg(
      "'npm ci' finished but the layout engine did not run.",
      x = probe$message
    )
  }
  session_memo_clear()
  cli::cli_alert_success(gettextf(
    "Decision layout engine installed in '%s' (%s).",
    dir, decision_engine_label(dir)
  ))
  invisible(dir)
}

#' The installed engine as one line: `ELK 0.11.0, libavoid 0.5.0, Node 20.19.2`
#' @keywords internal
#' @noRd
decision_engine_label <- function(dir = decision_solver_dir()) {
  v <- decision_engine_versions(dir)
  or_unknown <- function(x) if (is.na(x)) "unknown" else x
  glue::glue(
    "ELK {or_unknown(v$elk)}, libavoid {or_unknown(v$libavoid)}, ",
    "Node {or_unknown(v$node)}"
  )
}

#' Build OligoArrayAux into the user cache
#'
#' Downloads the OligoArrayAux source release, verifies its checksum, builds it
#' and installs it under `dest` (`marker_cache_dir()/tools` by default) - the
#' directory `oligoarrayaux_paths()` then searches, so the thermodynamics and QC
#' functions start working without any `PATH`/`UNAFOLDDAT` fiddling.
#'
#' Nothing is downloaded or written unless you call this function; a working
#' build is detected and left alone.  On Windows the build runs through `bash`
#' (Rtools/MSYS2), which must be on the `PATH`.
#'
#' @param dest directory to install into (default: the user cache).
#' @param version OligoArrayAux release to build.
#' @param ask ask for consent before downloading when `interactive()`.
#' @param force rebuild even when a working build already exists.
#' @return `dest`, invisibly.
#' @examples
#' \dontrun{
#' marker_install_tools()
#' has_oligoarrayaux()
#' }
#' @family utilities
#' @export
marker_install_tools <- function(dest = fs::path(marker_cache_dir(), "tools"),
                                 version = "3.8.1", ask = interactive(), force = FALSE) {
  # the decision-graph layout engine is vendored with its lockfile and is a
  # no-op once it runs; installing it here is what makes a fresh checkout able
  # to draw a decision graph without a hidden `npm ci`
  marker_install_layout_engine()
  dest <- fs::path(dest)
  bin <- fs::path(dest, "bin")
  dat <- fs::path(dest, "share", "oligoarrayaux")
  if (!force && oligoarrayaux_works(bin, dat)) {
    # a probe cached before the build would hide it: the install is the one
    # event that can change the answer
    session_memo_clear()
    cli::cli_alert_success(gettext("OligoArrayAux is already installed in {.path {dest}}."))
    return(invisible(dest))
  }
  if (ask && !isTRUE(utils::askYesNo(gettext("Download and build OligoArrayAux into the user cache?")))) {
    cli::cli_alert_info(gettext("Cancelled; nothing was downloaded."))
    return(invisible(dest))
  }
  # the archive, the unpacked tree and the two install trees are ours: a link
  # at any of them would send the download or the install outside (ADR 0033)
  refuse_links(
    dest,
    c(
      glue::glue("oligoarrayaux-{version}.tar.gz"),
      glue::glue("oligoarrayaux-{version}"),
      "bin", "share"
    )
  )
  make <- if (.Platform$OS.type == "windows") Sys.which("make") else Sys.which("make")
  if (!nzchar(make)) {
    abort_msg(
      "'make' was not found on the PATH.",
      i = "On Windows install Rtools; on Unix install your build tools."
    )
  }
  if (!any(nzchar(Sys.which(c("cc", "gcc", "clang"))))) {
    abort_msg(
      "No C compiler (cc/gcc/clang) was found on the PATH.",
      i = "On Windows install Rtools; on Unix install a compiler."
    )
  }

  url <- glue::glue("https://www.unafold.org/download/oligoarrayaux-{version}.tar.gz")
  sha256 <- "b635bcf8c3e8bc154f3b2db8c0147e0ef22bb17bcc4ed8c2c23cc3c6d2d1a5f2"
  fs::dir_create(dest)
  tar <- fs::path(dest, glue::glue("oligoarrayaux-{version}.tar.gz"))
  if (!fs::file_exists(tar)) {
    cli::cli_alert_info(gettext("Downloading OligoArrayAux {version} ..."))
    utils::download.file(url, tar, mode = "wb", quiet = TRUE)
  }
  got <- sha256_of(tar)
  if (is.na(got)) {
    cli::cli_alert_warning(gettext("No sha256 tool found; skipping the checksum."))
  } else if (!identical(tolower(got), sha256)) {
    abort_msg("Checksum mismatch for {tar} (expected {sha256}, got {got}).")
  }

  src <- fs::path(dest, glue::glue("oligoarrayaux-{version}"))
  if (!fs::dir_exists(src)) utils::untar(tar, exdir = dest)

  cli::cli_alert_info(gettext("Configuring and building OligoArrayAux (this takes a minute) ..."))
  if (.Platform$OS.type == "windows") {
    bash <- Sys.which("bash")
    if (!nzchar(bash)) {
      abort_msg(
        "Building on Windows needs 'bash' (Rtools/MSYS2) on the PATH.",
        i = "Install Rtools, or build OligoArrayAux by hand."
      )
    }
    cmd <- sprintf(
      "cd %s && ./configure --prefix=%s && make && make install",
      shQuote(src), shQuote(dest)
    )
    run_step(bash, c("-lc", shQuote(cmd)))
  } else {
    run_step("./configure", sprintf("--prefix=%s", shQuote(dest)), dir = src)
    run_step("make", dir = src)
    run_step("make", "install", dir = src)
  }

  if (!oligoarrayaux_works(bin, dat)) {
    abort_msg("The build finished but hybrid-min did not return a dG.")
  }
  session_memo_clear()
  cli::cli_alert_success(gettext("OligoArrayAux installed in {.path {dest}}."))
  invisible(dest)
}
