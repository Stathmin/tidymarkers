# =============================================================================
#  marker_genome_fetch.R  --  a registry and a verified, resumable download
# =============================================================================
#  A crop genome is a large, versioned artefact with a licence and a checksum.
#  The registry names it; the fetch caches it once under the per-user cache,
#  resumes a broken transfer and refuses a file whose sha256 does not match.
#  `marker_genome_index()` is the one-liner from "crop + build" to a genome
#  index, so a caller does not repeat the fetch/build dance.
# =============================================================================

# crop, build -> where the FASTA comes from.  sha256 is of the compressed file
# as served.  Ensembl Plants does not host Wm82.a4.v1; SoyBase does (see ADR).
GENOME_SOURCES <- tibble::tribble(
  ~crop, ~build, ~assembly, ~url, ~sha256, ~size, ~licence, ~provider,
  "soybean", "Wm82.a2.v1", "Gmax_275_v2.0",
  paste0(
    "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-63/fasta/",
    "glycine_max/dna/Glycine_max.Glycine_max_v2.1.dna.toplevel.fa.gz"
  ),
  "2bd3a0f7eb1a4be1593bba1f5a1cb8f01e12f5417d45ec5dbec7b1eb37ac8c54", 287383451, "Ensembl Plants terms",
  "Ensembl Plants release 63",
  "soybean", "Wm82.a4.v1", "Gmax_508_v4.0",
  "https://data.soybase.org/Glycine/max/genomes/Wm82.gnm4.4PTR/glyma.Wm82.gnm4.4PTR.genome_main.fna.gz",
  "c271571ddb792a896357485e5bd22f4c995d8326cf9595e2ae2ab3de440ef980",
  286256354, "Open (SoyBase/LIS)",
  "SoyBase / Legume Information System",
  "arabidopsis", "TAIR10", "TAIR10",
  paste0(
    "https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-63/fasta/",
    "arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz"
  ),
  "80a13166003333ba4982b57abdb3d2b62037bc831f4da29ea378c1b776fff8e2", 36462703, "Ensembl Plants terms",
  "Ensembl Plants release 63"
)

#' Genome sources known to the package
#'
#' A crop genome is named by a crop and a build, not by a URL buried in a
#' script.  The registry records the provider, the assembly name, the licence
#' and the sha256 of the compressed file, so a fetched genome can be verified
#' and its provenance written next to it.
#'
#' @param crop optional crop name (`"soybean"`, `"arabidopsis"`); `NULL` lists
#'   every source.
#' @param build optional build id (`"Wm82.a2.v1"`, `"Wm82.a4.v1"`, `"TAIR10"`).
#' @return a tibble with `crop`, `build`, `assembly`, `url`, `sha256`, `size`,
#'   `licence` and `provider`.
#' @examples
#' marker_genome_source("soybean")
#' @family input
#' @export
marker_genome_source <- function(crop = NULL, build = NULL) {
  out <- GENOME_SOURCES
  if (!is.null(crop)) {
    out <- out[out$crop == crop, , drop = FALSE]
  }
  if (!is.null(build)) {
    out <- out[out$build == build, , drop = FALSE]
  }
  tibble::as_tibble(out)
}

#' Per-user cache for downloaded genomes
#'
#' @return `~/.cache/tidymarkers/genomes`, created if needed.
#' @family input
#' @export
marker_genome_cache_dir <- function() {
  d <- fs::path(path.expand("~/.cache"), "tidymarkers", "genomes")
  fs::dir_create(d)
  d
}

#' Download and verify one registered crop genome
#'
#' The compressed FASTA is cached at
#' `~/.cache/tidymarkers/genomes/<crop>/<build>/`.  A transfer goes to a
#' `.part` file, resumes with an HTTP range request if interrupted, and is
#' moved into place only after its sha256 matches the registry.  A complete
#' cached file is reused offline; a corrupt one is refetched once.
#'
#' @param crop crop name in [marker_genome_source()].
#' @param build build id in [marker_genome_source()].
#' @param cache_dir cache root; defaults to [marker_genome_cache_dir()].
#' @param verify verify the cached file against the registry sha256.
#' @return the path to the verified compressed FASTA.
#' @examples
#' \dontrun{
#' fa <- marker_genome_fetch("soybean", "Wm82.a2.v1")
#' }
#' @family input
#' @export
marker_genome_fetch <- function(crop, build, cache_dir = NULL, verify = TRUE) {
  src <- marker_genome_source(crop, build)
  if (nrow(src) != 1L) {
    abort_msg(gettextf(
      "No single genome source for crop %s, build %s.", crop, build
    ))
  }
  root <- cache_dir %||% marker_genome_cache_dir()
  dest_dir <- fs::path(root, crop, build)
  fs::dir_create(dest_dir)
  dest <- fs::path(dest_dir, fs::path_file(src$url))
  manifest <- fs::path(dest_dir, "manifest.json")
  # the cache file and its `.part` are this package's own names: a link at
  # either is refused before the download or the move can write through it.
  declared_path(dest)
  declared_path(paste0(dest, ".part"))

  if (fs::file_exists(dest)) {
    if (!verify || identical(hash_file(dest), src$sha256)) {
      genome_manifest_write(manifest, src, dest)
      return(dest)
    }
    fs::file_delete(dest)
  }

  part <- paste0(dest, ".part")
  cli::cli_alert_info(gettextf(
    "Fetching %s %s (%s) from %s ...", crop, build,
    format(structure(src$size, class = "object_size"), units = "auto"),
    src$provider
  ))
  genome_download(src$url, part)
  got <- hash_file(part)
  if (verify && !identical(got, src$sha256)) {
    fs::file_delete(part)
    abort_msg(gettextf(
      "Checksum mismatch for %s %s: expected %s, got %s.",
      crop, build, src$sha256, got
    ))
  }
  fs::file_move(part, dest)
  genome_manifest_write(manifest, src, dest)
  dest
}

#' Fetch a genome and declare its index strategy
#'
#' A thin wrapper over [marker_genome_fetch()], [marker_genome()] and
#' [genome_index()]: the index lives next to the cached FASTA, so a second call
#' reuses it.
#'
#' @param crop,build,cache_dir as in [marker_genome_fetch()].
#' @param strategy index strategy; see [genome_index()].
#' @param chrom_map optional `defline -> name` map for [marker_genome()].
#' @param chroms optional chromosome names for a per-chromosome build.
#' @param dir index directory; defaults to `<genome dir>/index`.
#' @param threads threads for the index build.
#' @param verify verify the cached FASTA.
#' @return a `genome_index`.
#' @examples
#' \dontrun{
#' index <- marker_genome_index("soybean", "Wm82.a2.v1", "bowtie")
#' }
#' @family input
#' @export
marker_genome_index <- function(crop, build, strategy = "bowtie",
                                cache_dir = NULL, chrom_map = NULL,
                                chroms = NULL, dir = NULL, threads = 1L,
                                verify = TRUE) {
  fa <- marker_genome_fetch(crop, build, cache_dir = cache_dir, verify = verify)
  genome <- marker_genome(fa, chrom_map = chrom_map, build = build)
  genome_index(
    genome,
    strategy = strategy,
    chroms = chroms,
    dir = dir %||% fs::path(dirname(fa), "index"),
    threads = threads,
    build = build
  )
}

# Download `url` into `part`, resuming from its current size.  The response
# lands in a sibling temp file first, so an interrupted transfer never corrupts
# the bytes that are already there.
genome_download <- function(url, part) {
  offset <- if (fs::file_exists(part)) fs::file_size(part) else 0
  tmp <- tempfile("download-", tmpdir = dirname(part))
  on.exit(unlink(tmp), add = TRUE)
  req <- httr2::request(url) |>
    httr2::req_retry(max_tries = 3) |>
    httr2::req_user_agent("tidymarkers genome fetch") |>
    httr2::req_error(is_error = function(resp) FALSE)
  if (offset > 0) {
    req <- httr2::req_headers(req, Range = paste0("bytes=", offset, "-"))
  }
  resp <- httr2::req_perform(req, path = tmp)
  status <- httr2::resp_status(resp)
  if (offset > 0 && status == 206L) {
    file.append(part, tmp)
  } else if (offset > 0 && status == 416L) {
    # the part is already the whole file; let the checksum decide
  } else if (status == 200L) {
    genome_move(tmp, part)
  } else {
    abort_msg(gettextf("Download failed with HTTP status %d: %s", status, url))
  }
  invisible(part)
}

genome_manifest_write <- function(path, src, file) {
  manifest <- list(
    schema = "tidymarkers/genome@1",
    crop = src$crop,
    build = src$build,
    assembly = src$assembly,
    provider = src$provider,
    licence = src$licence,
    url = src$url,
    sha256 = src$sha256,
    size = as.integer(fs::file_size(file)),
    path = fs::path_file(file),
    verified = identical(hash_file(file), src$sha256),
    fetched_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  tmp <- declared_path(paste0(path, ".tmp"))
  writeLines(
    jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, null = "null"),
    tmp
  )
  genome_move(tmp, path)
  invisible(path)
}

# fs::file_move() refuses an existing destination, and the manifest and the
# `.part` file are both rewritten on a retry.
genome_move <- function(from, to) {
  declared_path(to)
  if (fs::file_exists(to)) {
    fs::file_delete(to)
  }
  fs::file_move(from, to)
}
