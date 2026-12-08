#!/usr/bin/env Rscript
# T-POLYPLOID-TRAPS: screen the 51 Omsk KASP loci against wheat homeologs.
#
# Homolog discovery is a two-stage prefilter:
#   1. bowtie1 shards (one index per chromosome) answer 35-mer seeds from the
#      301 bp target window at <= 2 mismatches, both strands;
#   2. seed hits vote for a 301 bp window, and `competitive_homologs()`
#      (k-mer engine) confirms identity and deduplicates on the shortlist.
# Primer binding is then scored by the package's own `homolog_trap_hits()`.
#
# Usage: Rscript dev/polyploid-traps-omsk.R [genome.fa] [tsv.dir] [out.dir]
#   defaults target the Omsk sprint inputs in /tmp/opencode/omsk.

suppressPackageStartupMessages({
  library(Biostrings)
  library(GenomicRanges)
  library(Rsamtools)
})
pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
fa <- if (length(args) >= 1L) args[[1L]] else "/root/development/.tmp-epic/omsk/ASM4025681v2.fa"
tsv_dir <- if (length(args) >= 2L) args[[2L]] else "/tmp/opencode/omsk"
out_dir <- if (length(args) >= 3L) args[[3L]] else "/tmp/opencode/omsk/traps"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

SEED_LEN <- 31L
SEED_STEP <- 30L
SEED_MM <- 3L
TARGET_LEN <- 301L
MAX_HOMOLOGS <- 10L
MIN_IDENTITY <- 0.95
TRAP_MM <- 2L
HIT_CAP <- 1000L

fai <- read.delim(paste0(fa, ".fai"), header = FALSE)
chroms <- fai$V1
# A/B/D identity is in the FASTA header ("chromosome 4D"), not in the .fai
.hdr <- Biostrings::fasta.index(fa, seqtype = "DNA")
.chrom <- rep(NA_character_, nrow(.hdr))
.has <- grepl("chromosome [0-9]+[ABD]", .hdr$desc)
.chrom[.has] <- sub(".*chromosome ([0-9]+[ABD]).*", "\\1", .hdr$desc[.has])
chrom_info <- data.frame(
  accession = sub("[[:space:]].*$", "", .hdr$desc),
  wheat_chrom = .chrom,
  subgenome = ifelse(is.na(.chrom), NA_character_, substr(.chrom, nchar(.chrom), nchar(.chrom))),
  stringsAsFactors = FALSE
)
names(chroms) <- chroms
idx <- stats::setNames(file.path(dirname(fa), "bowtie", paste0("asm_", chroms)), chroms)
class(idx) <- c("marker_bowtie_index_set", "character")
attr(idx, "chroms") <- chroms
genome <- marker_genome(fa, build = "ASM4025681v2", bowtie_index = idx)

read_cohort <- function() {
  a <- read.delim(file.path(tsv_dir, "spring.tsv"), check.names = FALSE)
  b <- read.delim(file.path(tsv_dir, "winter.tsv"), check.names = FALSE)
  x <- rbind(a, b)
  final <- read.csv(file.path(tsv_dir, "final51.csv"), stringsAsFactors = FALSE)
  final$note <- NULL
  final$elapsed_s <- NULL
  x <- merge(final, x[, c(
    "snp_id", "chrom", "pos", "ref", "alt", "as_ref", "as_alt", "com"
  )], by = "snp_id", sort = FALSE)
  x[order(match(x$snp_id, final$snp_id)), ]
}

window_seq <- function(chrom, start, len = TARGET_LEN) {
  gr <- GRanges(chrom, IRanges(start, start + len - 1L))
  as.character(scanFa(fa, gr)[[1L]])
}

seed_table <- function(target) {
  offsets <- seq(1L, nchar(target) - SEED_LEN + 1L, by = SEED_STEP)
  s <- substring(target, offsets, offsets + SEED_LEN - 1L)
  rc <- as.character(reverseComplement(DNAStringSet(s)))
  data.frame(
    pattern = c(paste0("f", seq_along(s)), paste0("r", seq_along(s))),
    seed = c(s, rc),
    offset = c(offsets, offsets) - 1L,
    stringsAsFactors = FALSE
  )
}

bowtie_seed_hits <- function(seeds) {
  td <- tempfile("traps")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  fa_seed <- file.path(td, "seeds.fa")
  writeLines(c(rbind(paste0(">p", seq_along(seeds)), seeds)), fa_seed)
  out <- list()
  for (chr in chroms) {
    sam <- file.path(td, paste0(chr, ".sam"))
    invisible(utils::capture.output(
      Rbowtie::bowtie(fa_seed, idx[[chr]],
        f = TRUE, v = SEED_MM, k = HIT_CAP,
        y = TRUE, S = TRUE, p = 2L, type = "single", norc = TRUE,
        outfile = sam, force = TRUE
      )
    ))
    lines <- readLines(sam, warn = FALSE)
    lines <- lines[!startsWith(lines, "@")]
    if (!length(lines)) next
    f <- strsplit(lines, "\t", fixed = TRUE)
    ok <- lengths(f) >= 4L
    f <- f[ok]
    flag <- as.integer(vapply(f, `[`, character(1), 2L))
    pos <- as.integer(vapply(f, `[`, character(1), 4L))
    qn <- as.integer(sub("^p", "", vapply(f, `[`, character(1), 1L)))
    keep <- !is.na(flag) & bitwAnd(flag, 4L) == 0L & !is.na(pos) & !is.na(qn)
    if (!any(keep)) next
    out[[length(out) + 1L]] <- data.frame(
      chrom = chr, pos = pos[keep], pattern = qn[keep], stringsAsFactors = FALSE
    )
  }
  if (!length(out)) NULL else do.call(rbind, out)
}

discover_homologs <- function(locus) {
  target <- window_seq(locus$chrom, locus$pos - 150L)
  st <- seed_table(target)
  hits <- bowtie_seed_hits(st$seed)
  message(sprintf(
    "  seeds %d, seed hits %s", nrow(st),
    if (is.null(hits)) "0" else nrow(hits)
  ))
  cand <- NULL
  if (!is.null(hits)) {
    # a seed with hundreds of hits is a repeat; it votes for nothing
    keep <- hits$pattern %in% names(which(table(hits$pattern) <= 50L))
    hits <- hits[keep, , drop = FALSE]
    hits$offset <- st$offset[hits$pattern]
    hits$start <- hits$pos - hits$offset
    hits$max_start <- fai$V2[match(hits$chrom, fai$V1)] - TARGET_LEN + 1L
    hits <- hits[hits$start >= 1L & hits$start <= hits$max_start, , drop = FALSE]
    if (nrow(hits)) {
      hits$key <- paste(hits$chrom, round(hits$start / 12))
      votes <- stats::aggregate(hits$pattern, by = list(key = hits$key), FUN = function(z) length(unique(z)))
      pos <- stats::aggregate(hits$start, by = list(key = hits$key), FUN = stats::median)
      chr <- hits$chrom[match(votes$key, hits$key)]
      cand <- data.frame(chr = chr, start = round(pos$x), votes = votes$x, stringsAsFactors = FALSE)
    }
  }
  if (is.null(cand) || !nrow(cand)) {
    return(list(target = target, traps = NULL, table = NULL))
  }
  short <- cand[cand$votes >= 2L, , drop = FALSE]
  # drop the target's own locus (same chromosome, window overlap)
  short <- short[!(short$chr == locus$chrom & abs(short$start - (locus$pos - 150L)) < TARGET_LEN), , drop = FALSE]
  short <- short[order(-short$votes, short$chr, short$start), , drop = FALSE]
  short <- head(short, MAX_HOMOLOGS * 2L)
  if (!nrow(short)) {
    return(list(target = target, traps = NULL, table = NULL))
  }
  seqs <- vapply(seq_len(nrow(short)), function(i) window_seq(short$chr[[i]], short$start[[i]]), character(1))
  mini <- DNAStringSet(stats::setNames(c(target, seqs), c("TARGET", paste0("C", seq_len(nrow(short))))))
  mini_fa <- tempfile(fileext = ".fa")
  on.exit(unlink(mini_fa), add = TRUE)
  Biostrings::writeXStringSet(mini, mini_fa)
  mg <- marker_genome(mini_fa, build = "ASM4025681v2")
  hs <- competitive_homologs(
    data.frame(chrom = "TARGET", start = 1L, end = TARGET_LEN), mg,
    max_homologs = MAX_HOMOLOGS, min_identity = MIN_IDENTITY, method = "kmer"
  )
  hs <- as.data.frame(hs)
  if (!nrow(hs)) {
    return(list(target = target, traps = NULL, table = NULL))
  }
  ci <- as.integer(sub("^C", "", hs$chrom))
  trap_chr <- short$chr[ci]
  info <- chrom_info[match(trap_chr, chrom_info$accession), , drop = FALSE]
  traps <- data.frame(
    homolog_id = hs$homolog_id,
    chrom = trap_chr,
    wheat_chrom = info$wheat_chrom,
    subgenome = info$subgenome,
    start = short$start[ci],
    end = short$start[ci] + TARGET_LEN - 1L,
    strand = hs$strand,
    identity = hs$identity,
    sequence = hs$sequence,
    stringsAsFactors = FALSE
  )
  list(target = target, traps = traps, table = hs)
}

cq_proxy <- function(mismatches) round(2^mismatches - 1, 2)

screen_locus <- function(locus) {
  t0 <- Sys.time()
  d <- discover_homologs(locus)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  traps <- d$traps
  has_primers <- !is.na(locus$as_ref) && nzchar(locus$as_ref)
  hits <- NULL
  if (has_primers && !is.null(traps) && nrow(traps)) {
    assay <- list(assay = list(
      as_ref = locus$as_ref, as_alt = locus$as_alt, com = locus$com
    ))
    hits <- as.data.frame(homolog_trap_hits(assay, traps, max_mismatch = TRAP_MM))
    if (nrow(hits)) hits$cq_proxy <- cq_proxy(hits$mismatches)
  }
  as_primers <- c("AS_ref", "AS_alt")
  as_hit <- if (!is.null(hits)) unique(hits$primer[hits$primer %in% as_primers]) else character()
  com_hit <- if (!is.null(hits)) any(hits$primer == "COM") else FALSE
  trap_verdict <- if (!has_primers) {
    "not_screened"
  } else if (all(as_primers %in% as_hit)) {
    "fail"
  } else if (length(as_hit) == 1L || com_hit) {
    "warn"
  } else {
    "pass"
  }
  reason <- if (!has_primers) {
    "no archived primer sequence; not screened"
  } else if (trap_verdict == "fail") {
    paste0("both AS primers bind a homeolog trap (", paste(as_hit, collapse = ", "), ")")
  } else if (length(as_hit) == 1L) {
    paste0(as_hit, " binds a homeolog trap")
  } else if (com_hit) {
    "COM binds a homeolog trap"
  } else if (!is.null(hits) && nrow(hits)) {
    "primer binding below mismatch threshold"
  } else {
    "no primer binds a homeolog trap"
  }
  rank <- c(fail = 3L, warn = 2L, unknown = 1L, pass = 0L)
  base <- if (locus$verdict %in% names(rank)) locus$verdict else "unknown"
  final <- if (trap_verdict == "not_screened") {
    base
  } else {
    c(base, trap_verdict)[which.max(rank[c(base, trap_verdict)])]
  }
  list(
    row = data.frame(
      snp_id = locus$snp_id, chrom = locus$chrom, pos = locus$pos,
      n_homologs = if (is.null(traps)) 0L else nrow(traps),
      n_trap_hits = if (is.null(hits)) 0L else nrow(hits),
      verdict_before = locus$verdict, trap_verdict = trap_verdict,
      verdict_after = final, reason = reason,
      homolog_runtime_s = round(secs, 2), screened = has_primers,
      stringsAsFactors = FALSE
    ),
    traps = if (is.null(traps)) NULL else cbind(snp_id = locus$snp_id, traps),
    hits = if (is.null(hits) || !nrow(hits)) NULL else cbind(snp_id = locus$snp_id, hits)
  )
}

cohort <- read_cohort()
if (nrow(cohort) != 51L) stop("expected 51 loci, got ", nrow(cohort))
lim <- Sys.getenv("TRAPS_LIMIT", "")
if (nzchar(lim)) cohort <- head(cohort, as.integer(lim))
ids <- Sys.getenv("TRAPS_IDS", "")
if (nzchar(ids)) cohort <- cohort[cohort$snp_id %in% strsplit(ids, ",")[[1L]], , drop = FALSE]

t0 <- Sys.time()
cores <- as.integer(Sys.getenv("TRAPS_CORES", "1"))
work <- function(i) {
  message(sprintf("[%d/%d] %s", i, nrow(cohort), cohort$snp_id[[i]]))
  screen_locus(cohort[i, , drop = FALSE])
}
res <- if (cores > 1L) {
  parallel::mclapply(seq_len(nrow(cohort)), work, mc.cores = cores)
} else {
  lapply(seq_len(nrow(cohort)), work)
}
total <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

loci <- do.call(rbind, lapply(res, `[[`, "row"))
traps <- do.call(rbind, lapply(res, `[[`, "traps"))
hits <- do.call(rbind, lapply(res, `[[`, "hits"))
rownames(loci) <- NULL
rownames(traps) <- NULL
rownames(hits) <- NULL

write.csv(loci, file.path(out_dir, "loci.csv"), row.names = FALSE)
write.csv(traps, file.path(out_dir, "traps.csv"), row.names = FALSE)
write.csv(hits, file.path(out_dir, "hits.csv"), row.names = FALSE)
writeLines(sprintf("%.1f", total), file.path(out_dir, "runtime_s.txt"))

cat(
  "loci:", nrow(loci), " traps:", nrow(traps), " hits:", nrow(hits),
  " runtime:", round(total, 1), "s\n"
)
print(table(loci$trap_verdict))
silent <- loci$verdict_after == "pass" & loci$n_trap_hits > 0L
if (any(silent)) {
  stop("silent pass with binding: ", paste(loci$snp_id[silent], collapse = ", "))
}
cat("silent pass with binding:", sum(silent), "\n")
# a locus with a copy found but no archived primer was never screened against
# that copy, so it cannot keep a pass
untested <- !loci$screened & loci$n_homologs > 0L & loci$verdict_after == "pass"
if (any(untested)) {
  stop("pass without screening a found homolog: ", paste(loci$snp_id[untested], collapse = ", "))
}
cat("pass with an unscreened homolog:", sum(untested), "\n")
