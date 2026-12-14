#!/usr/bin/env Rscript
# =============================================================================
#  dev/rht-diff.R  --  compare two wheat system RDS files field by field
# =============================================================================
#  Usage: Rscript dev/rht-diff.R <new.rds> [golden.rds]
#  Default golden: /root/development/golden/rht-system-287d3927.rds
#  Exits non-zero when any decision-bearing field differs. Provenance stamps
#  (package/R/engine versions, UTC time, host) are excluded explicitly: they
#  are the only fields a new build is allowed to change.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: Rscript dev/rht-diff.R <new.rds> [golden.rds]")
new_path <- args[[1L]]
old_path <- if (length(args) >= 2L) args[[2L]] else {
  "/root/development/golden/rht-system-287d3927.rds"
}
if (!file.exists(new_path)) stop("missing new rds: ", new_path)
if (!file.exists(old_path)) stop("missing golden rds: ", old_path)

suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
a <- readRDS(old_path)
b <- readRDS(new_path)

diffs <- character()
note <- function(...) diffs <<- c(diffs, paste0(...))
cmp <- function(label, x, y) {
  if (!isTRUE(all.equal(x, y, check.attributes = FALSE))) {
    note(label, ": differs")
    print(list(golden = x, new = y))
  }
}

# 1 system table
sys_cols <- c("allele", "scheme", "ok", "verdict")
cmp("system", as.data.frame(a$system)[, intersect(sys_cols, names(a$system)), drop = FALSE],
  as.data.frame(b$system)[, intersect(sys_cols, names(b$system)), drop = FALSE])

# 2 per-marker evaluation, classes, hits, products
marker_names <- sort(union(names(a$markers), names(b$markers)))
for (nm in marker_names) {
  ma <- a$markers[[nm]]
  mb <- b$markers[[nm]]
  if (is.null(ma) != is.null(mb)) {
    note("marker presence ", nm, ": golden=", !is.null(ma), " new=", !is.null(mb))
    next
  }
  if (is.null(ma)) next
  ev_cols <- function(m) {
    ev <- m$evaluation
    if (is.null(ev)) return(NULL)
    d <- as.data.frame(ev)
    d <- d[, intersect(c("criterion", "observed", "limit", "status", "severity"), names(d)), drop = FALSE]
    d[order(as.character(d$criterion)), , drop = FALSE]
  }
  cmp(paste0(nm, " evaluation"), ev_cols(ma), ev_cols(mb))
  cmp(paste0(nm, " off_target_classes"), ma$off_target_classes, mb$off_target_classes)
  cmp(paste0(nm, " off_target_counts"), ma$off_target_counts, mb$off_target_counts)
  sp <- function(m) {
    if (is.null(m$specificity)) return(NULL)
    as.data.frame(m$specificity)[order(m$specificity$primer),
      intersect(c("primer", "seed", "hits"), names(m$specificity)), drop = FALSE]
  }
  cmp(paste0(nm, " specificity"), sp(ma), sp(mb))
  prod <- function(m) {
    lapply(m$products, function(d) {
      if (is.null(d) || !nrow(d)) return(d)
      d <- as.data.frame(d)
      d <- d[, intersect(c("chrom", "start", "end", "width", "n_mismatch", "product_class"), names(d)), drop = FALSE]
      d[do.call(order, d), , drop = FALSE]
    })
  }
  cmp(paste0(nm, " products"), prod(ma), prod(mb))
}
# evaluations on designed but screened-out markers too
design_names <- sort(union(names(a$designs), names(b$designs)))
for (nm in setdiff(design_names, marker_names)) {
  da <- a$designs[[nm]]
  db <- b$designs[[nm]]
  if (is.null(da) != is.null(db)) {
    note("design presence ", nm, ": golden=", !is.null(da), " new=", !is.null(db))
    next
  }
  if (is.null(da)) next
  ev_cols <- function(m) {
    ev <- m$evaluation
    if (is.null(ev)) return(NULL)
    d <- as.data.frame(ev)
    d <- d[, intersect(c("criterion", "observed", "limit", "status", "severity"), names(d)), drop = FALSE]
    d[order(as.character(d$criterion)), , drop = FALSE]
  }
  cmp(paste0(nm, " evaluation"), ev_cols(da), ev_cols(db))
}

# 3 blocks / allele matrix
blocks <- function(s) {
  x <- s$marker_blocks %||% s$allele_matrix
  lapply(x, function(sc) lapply(sc, function(bl) {
    if (is.matrix(bl)) return(bl[order(rownames(bl)), , drop = FALSE])
    if (is.data.frame(bl)) return(bl[order(rownames(bl)), , drop = FALSE])
    bl
  }))
}
cmp("marker_blocks", blocks(a), blocks(b))

# 4 suite, separation, screen counters
suite_tbl <- function(s) {
  t <- s$suite$table
  if (is.null(t)) return(NULL)
  d <- as.data.frame(t)
  d <- d[, intersect(c("allele", "scheme", "candidate", "rank", "com", "reason"), names(d)), drop = FALSE]
  d[order(as.character(d$allele)), , drop = FALSE]
}
cmp("suite", suite_tbl(a), suite_tbl(b))
cmp("separation", as.data.frame(a$separation), as.data.frame(b$separation))
cmp("screen counters", a$screen, b$screen)

# 5 provenance (stamps excluded: package/R/engine versions, time, host)
prov <- function(s) {
  p <- s$provenance
  if (is.null(p)) return(NULL)
  p$stamps <- NULL
  p
}
cmp("provenance (without stamps)", prov(a), prov(b))

if (length(diffs)) {
  cat("DIFFERENCES:\n", paste0(" - ", diffs, collapse = "\n"), "\n", sep = "")
  quit(save = "no", status = 1L)
}
cat("ok: rds identical to golden on every decision field (", length(marker_names),
  " markers, ", length(design_names), " designs)\n", sep = "")
