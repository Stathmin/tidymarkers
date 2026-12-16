# =============================================================================
#  marker_handoff_context.R  --  per-locus context variants and signatures
# =============================================================================
#  Split out of marker_handoff.R so each file stays within the package limit.
#  Builds the real per-locus context variant table and compresses haplotypes by
#  context signature with summed frequencies and sample membership.

handoff_row_tibble <- function(row) {
  r <- tibble::as_tibble(row)
  tibble::tibble(
    chrom = as.character(r$chrom[[1L]]),
    pos = as.integer(r$pos[[1L]]),
    ref = toupper(as.character(r$ref[[1L]])),
    alt = toupper(as.character(r$alt[[1L]]))
  )
}

handoff_context_variants <- function(tables, rep, row, window_bp) {
  row <- handoff_row_tibble(row)
  chrom <- row$chrom[[1L]]
  pos <- row$pos[[1L]]
  ctx <- tables$context[as.character(tables$context$chrom) == chrom, , drop = FALSE]
  v <- tibble::tibble(
    chrom = as.character(ctx$chrom),
    pos = as.integer(ctx$pos),
    ref = toupper(as.character(ctx$ref)),
    alt = toupper(as.character(ctx$alt)),
    pop_freq = as.numeric(ctx$pop_freq)
  )
  v$maf <- NA_real_
  v$ld_r2 <- NA_real_
  v$is_target <- v$pos == pos & v$ref == row$ref & v$alt == row$alt
  v$is_candidate <- FALSE
  lead <- tables$lead_frequencies[tables$lead_frequencies$locus == rep, , drop = FALSE]
  if (nrow(lead)) {
    li <- match(
      paste(chrom, pos, row$ref, row$alt, sep = "\r"),
      paste(v$chrom, v$pos, v$ref, v$alt, sep = "\r")
    )
    if (!is.na(li)) {
      v$maf[[li]] <- as.numeric(lead$maf[[1L]])
      v$ld_r2[[li]] <- 1
    }
  }
  cf <- tables$candidate_frequencies[
    tables$candidate_frequencies$locus == rep, ,
    drop = FALSE
  ]
  if (nrow(cf)) {
    ck <- paste(
      as.character(cf$chrom), as.integer(cf$pos),
      toupper(as.character(cf$ref)), toupper(as.character(cf$alt)),
      sep = "\r"
    )
    vk <- paste(v$chrom, v$pos, v$ref, v$alt, sep = "\r")
    mi <- match(ck, vk)
    for (j in which(!is.na(mi))) {
      at <- mi[[j]]
      v$maf[[at]] <- as.numeric(cf$maf[[j]])
      v$ld_r2[[at]] <- as.numeric(cf$ld_r2[[j]])
      v$is_candidate[[at]] <- TRUE
    }
  }
  v$linked <- v$is_candidate & !v$is_target
  v$consequence <- ifelse(
    v$is_target, "target",
    ifelse(v$linked, "linked_candidate", ifelse(v$is_candidate, "candidate", "context"))
  )
  v$in_window <- v$pos >= pos - window_bp & v$pos <= pos + window_bp
  v$distance_bp <- v$pos - pos
  v[order(v$pos, v$ref, v$alt), , drop = FALSE]
}

handoff_context_compress_for <- function(tables, rep, row, window_bp) {
  snp <- handoff_row_tibble(row)
  chrom <- snp$chrom[[1L]]
  raw_haps <- tables$haplotypes[
    as.character(tables$haplotypes$chrom) == chrom, ,
    drop = FALSE
  ]
  map <- tables$sample_haplotypes[
    as.character(tables$sample_haplotypes$chrom) == chrom, ,
    drop = FALSE
  ]
  win <- c(max(1L, snp$pos[[1L]] - window_bp), snp$pos[[1L]] + window_bp)
  comp <- haplotype_context_compress(
    raw_haps, snp,
    window = win, sample_map = map, hits = NULL,
    max_groups = 8L
  )
  long <- haplotype_context_long(comp, raw_haps, snp)
  list(
    comp = comp, long = long, raw_haps = raw_haps, map = map,
    snp = snp, window = comp$window,
    variants = handoff_context_variants(tables, rep, snp, window_bp)
  )
}

handoff_context_summary <- function(ctx) {
  if (is.null(ctx)) {
    return(list())
  }
  comp <- ctx$comp %||% NULL
  groups <- ctx$groups %||% if (!is.null(comp)) comp$groups else NULL
  display <- ctx$display %||% if (!is.null(comp)) comp$display else groups
  list(
    window = ctx$window,
    variants = ctx$variants,
    groups = groups,
    display = display,
    frequency_sum = if (!is.null(ctx$comp)) comp$frequency_sum else ctx$frequency_sum,
    measured = if (!is.null(ctx$comp)) comp$measured else ctx$measured,
    sample_map = ctx$sample_map %||% NULL,
    n_input_haplotypes = if (!is.null(ctx$comp)) length(comp$input_haplotypes) else NA_integer_,
    n_input_sample_haplotypes = if (!is.null(ctx$comp)) comp$input_sample_haplotypes else NA_integer_
  )
}
