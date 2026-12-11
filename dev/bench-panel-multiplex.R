#!/usr/bin/env Rscript
# R2-T: can the T3 validation panel be multiplexed?
#
# The panel report designed 86 assays one locus at a time; none was checked
# against another assay in the same tube.  This script takes the unique primer
# sets from that committed panel and packs them into the fewest reactions the
# panel's own declared rules allow:
#
#   (a) every primer pair passes primer_set_compatibility() - a cross-dimer of
#       6 bp or more and a self-complementarity above 5 bp fail (the rule
#       R/marker_duplex.R cites from Wang 2025, rule 2);
#   (b) the Tm span of a group is at most 3 C (one_pot_matrix() local policy);
#   (c) amplicons in a group differ by at least 10 bp (one_pot_matrix() local
#       policy for assays that share a detection channel);
#   (d) a group holds at most 4 markers (marker_one_pot() default cap).
#
# No gate moves.  The baseline is one reaction per unique assay; the result is
# the reaction count under each of three policies: strict (a+b+c+d), cross-only
# (a's cross rows + b+c+d) and structural (b+c+d only), so the cost of the
# primer screen is separated from the cost of the packer.
#
#   Rscript dev/bench-panel-multiplex.R [loci.csv] [out-prefix] [redesign.csv]
#
# The optional redesign.csv (docs/metrics/panel-redesign-2026-12-05/) swaps in
# a new primer set for every locus whose row has adopt == TRUE, then packs the
# same way.  Input and output are committed; no genome, network or cache is
# needed.

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "docs/metrics/validation-panel-2026-12-01/loci.csv"
}
out_prefix <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "docs/metrics/panel-multiplex-2026-12-04"
}
redesign <- if (length(args) >= 3L) args[[3L]] else NULL

panel <- utils::read.csv(input, stringsAsFactors = FALSE)
if (!is.null(redesign)) {
  new <- utils::read.csv(redesign, stringsAsFactors = FALSE)
  new <- new[new$adopt %in% TRUE, , drop = FALSE]
  # The multiplex unit is the primer set, not the locus: two loci that shared a
  # set before the redesign are one assay, so the new set replaces the assay.
  old_key <- paste(panel$AS_ref, panel$AS_alt, panel$COM, sep = "|")
  for (i in seq_len(nrow(new))) {
    hit <- which(panel$locus == new$locus[[i]])
    if (!length(hit)) {
      stop("redesign locus not in the panel: ", new$locus[[i]],
        call. = FALSE
      )
    }
    group <- which(old_key == old_key[[hit[[1L]]]])
    for (col in c("AS_ref", "AS_alt", "COM", "com_tm", "amplicon_ref_bp")) {
      panel[[col]][group] <- new[[col]][[i]]
    }
  }
}
designed <- panel[!is.na(panel$AS_ref), , drop = FALSE]
key <- paste(designed$AS_ref, designed$AS_alt, designed$COM, sep = "|")
assays <- designed[!duplicated(key), , drop = FALSE]
n <- nrow(assays)
if (!n) stop("no designed assays in ", input, call. = FALSE)

primers_of <- function(i, tag = sprintf("A%02d", i)) {
  stats::setNames(
    c(assays$AS_ref[[i]], assays$AS_alt[[i]], assays$COM[[i]]),
    paste0(tag, c("_ASr", "_ASa", "_COM"))
  )
}

# The package's own screen, called once per assay and once per pair.
self_pass <- vapply(seq_len(n), function(i) {
  all(primer_set_compatibility(primers_of(i))$pass)
}, logical(1))

cross_ok <- matrix(TRUE, n, n)
for (i in seq_len(n - 1L)) {
  for (j in (i + 1L):n) {
    both <- c(primers_of(i, sprintf("A%02d", i)), primers_of(j, sprintf("B%02d", j)))
    rows <- primer_set_compatibility(both)
    between <- substr(rows$a, 1L, 1L) != substr(rows$b, 1L, 1L)
    ok <- !any(!rows$pass[between])
    cross_ok[i, j] <- cross_ok[j, i] <- ok
  }
}

tm <- assays$com_tm
amplicon <- assays$amplicon_ref_bp
TM_SPAN <- 3
AMP_GAP <- 10
MAX_MARKERS <- 4L

group_fits <- function(members, i, use_cross) {
  if (length(members) >= MAX_MARKERS) {
    return(FALSE)
  }
  if (use_cross && !all(cross_ok[i, members])) {
    return(FALSE)
  }
  current <- c(members, i)
  if (max(tm[current]) - min(tm[current]) > TM_SPAN) {
    return(FALSE)
  }
  gaps <- abs(outer(amplicon[current], amplicon[current], "-"))
  min(gaps[upper.tri(gaps)]) >= AMP_GAP
}

pack <- function(use_self, use_cross) {
  groups <- list()
  for (i in seq_len(n)) {
    if (use_self && !self_pass[[i]]) next
    placed <- FALSE
    for (g in seq_along(groups)) {
      if (group_fits(groups[[g]], i, use_cross)) {
        groups[[g]] <- c(groups[[g]], i)
        placed <- TRUE
        break
      }
    }
    if (!placed) groups[[length(groups) + 1L]] <- i
  }
  groups
}

# Exact packing: the greedy first-fit above is an upper bound, not the
# minimum.  A branch-and-bound over the same gates (a)-(d) proves the
# minimum or improves the best found within `time_limit` seconds.  Items
# are placed hardest-first (most incompatible neighbours), each into an
# existing group or one new group; a group is pruned as soon as
# `used + ceiling(remaining / MAX_MARKERS)` cannot beat the best so far.
exact_pack <- function(eligible, use_cross, greedy, time_limit = 300) {
  idx <- which(eligible)
  m <- length(idx)
  if (!m) {
    return(list())
  }
  conflict <- if (use_cross) {
    !cross_ok[idx, idx, drop = FALSE]
  } else {
    matrix(FALSE, m, m)
  }
  ord <- order(-rowSums(conflict))
  orig <- idx[ord]
  conflict <- conflict[ord, ord, drop = FALSE]
  # Groups hold local positions 1..m; `orig` maps them back to assay rows.
  can_add <- function(members, pos) {
    if (length(members) >= MAX_MARKERS) {
      return(FALSE)
    }
    if (length(members)) {
      if (any(conflict[pos, members])) {
        return(FALSE)
      }
      current <- orig[c(members, pos)]
      if (max(tm[current]) - min(tm[current]) > TM_SPAN) {
        return(FALSE)
      }
      gaps <- abs(outer(amplicon[current], amplicon[current], "-"))
      if (min(gaps[upper.tri(gaps)]) < AMP_GAP) {
        return(FALSE)
      }
    }
    TRUE
  }
  best_local <- NULL
  best_n <- length(greedy)
  start <- proc.time()[["elapsed"]]
  timed_out <- FALSE
  rec <- function(pos, bins) {
    if (pos > m) {
      if (length(bins) < best_n) {
        best_n <<- length(bins)
        best_local <<- bins
      }
      return(invisible())
    }
    if (length(bins) + ceiling((m - pos + 1L) / MAX_MARKERS) >= best_n) {
      return(invisible())
    }
    if (proc.time()[["elapsed"]] - start > time_limit) {
      timed_out <<- TRUE
      return(invisible())
    }
    for (g in seq_along(bins)) {
      if (can_add(bins[[g]], pos)) {
        bins[[g]] <- c(bins[[g]], pos)
        rec(pos + 1L, bins)
        bins[[g]] <- bins[[g]][-length(bins[[g]])]
        if (timed_out) {
          return(invisible())
        }
      }
    }
    if (length(bins) + 1L < best_n) {
      rec(pos + 1L, c(bins, list(pos)))
    }
    invisible()
  }
  rec(1L, list())
  best_bins <- if (is.null(best_local)) {
    greedy
  } else {
    lapply(best_local, function(g) orig[g])
  }
  attr(best_bins, "proven") <- !timed_out
  best_bins
}

policies <- list(
  strict = pack(TRUE, TRUE),
  cross_only = pack(FALSE, TRUE),
  structural = pack(FALSE, FALSE)
)

# The exact packer starts from the greedy count as its best-so-far bound.
exact <- list(
  strict = exact_pack(self_pass, TRUE, policies$strict),
  cross_only = exact_pack(rep(TRUE, n), TRUE, policies$cross_only),
  structural = exact_pack(rep(TRUE, n), FALSE, policies$structural)
)

# A self-failing assay cannot share a tube, so it is a reaction of its own.
reactions <- c(
  strict = length(policies$strict) + sum(!self_pass),
  cross_only = length(policies$cross_only),
  structural = length(policies$structural)
)
exact_reactions <- c(
  strict = length(exact$strict) + sum(!self_pass),
  cross_only = length(exact$cross_only),
  structural = length(exact$structural)
)
proven <- vapply(exact, function(g) isTRUE(attr(g, "proven")), logical(1))

# Every group must pass the gates its policy claims, re-checked from scratch.
for (name in c(names(policies), paste0("exact_", names(exact)))) {
  is_exact <- grepl("^exact_", name)
  members_of <- if (is_exact) {
    exact[[sub("^exact_", "", name)]]
  } else {
    policies[[name]]
  }
  use_cross <- !grepl("structural", name)
  for (members in members_of) {
    stopifnot(
      length(members) <= MAX_MARKERS,
      max(tm[members]) - min(tm[members]) <= TM_SPAN
    )
    gaps <- abs(outer(amplicon[members], amplicon[members], "-"))
    if (length(members) > 1L) stopifnot(min(gaps[upper.tri(gaps)]) >= AMP_GAP)
    if (use_cross && length(members) > 1L) {
      stopifnot(all(cross_ok[members, members]))
    }
  }
}
placed_strict <- unlist(policies$strict, use.names = FALSE)
stopifnot(setequal(placed_strict, which(self_pass)))
placed_exact <- unlist(exact$strict, use.names = FALSE)
stopifnot(setequal(placed_exact, which(self_pass)))

group_of <- function(groups) {
  out <- rep(NA_integer_, n)
  for (g in seq_along(groups)) out[groups[[g]]] <- g
  out
}
strict_group <- group_of(policies$strict)
reasons <- ifelse(
  self_pass, NA_character_,
  "self-complementarity above 5 bp or cross-dimer of 6 bp in the assay's own primers"
)

rows <- tibble::tibble(
  locus = assays$locus,
  trait = assays$trait,
  AS_ref = assays$AS_ref,
  AS_alt = assays$AS_alt,
  COM = assays$COM,
  amplicon_bp = amplicon,
  com_tm = tm,
  self_pass = self_pass,
  group_strict = strict_group,
  group_cross_only = group_of(policies$cross_only),
  group_structural = group_of(policies$structural),
  unassigned_reason = reasons
)
utils::write.csv(rows, paste0(out_prefix, ".csv"), row.names = FALSE)

summary <- tibble::tibble(
  packer = rep(c("greedy", "exact"), each = 3L),
  policy = c(names(reactions), names(exact_reactions)),
  baseline_reactions = n,
  after_reactions = as.integer(c(reactions, exact_reactions)),
  delta_saved = n - after_reactions,
  groups = c(lengths(policies), lengths(exact)),
  max_group = c(
    vapply(policies, function(g) max(lengths(g)), integer(1)),
    vapply(exact, function(g) max(lengths(g)), integer(1))
  ),
  unassigned = c(sum(!self_pass), 0L, 0L, sum(!self_pass), 0L, 0L),
  proven = c(NA, NA, NA, proven)
)
print(summary, n = 10)
utils::write.csv(summary, paste0(out_prefix, "-summary.csv"), row.names = FALSE)

stopifnot(
  reactions[["strict"]] >= ceiling(n / MAX_MARKERS),
  reactions[["strict"]] <= n,
  reactions[["strict"]] >= reactions[["cross_only"]],
  reactions[["cross_only"]] >= reactions[["structural"]],
  exact_reactions[["strict"]] >= ceiling(n / MAX_MARKERS),
  exact_reactions <= reactions
)
message(
  "unique assays: ", n,
  "; strict reactions: ", reactions[["strict"]],
  " (", length(policies$strict), " shared groups + ", sum(!self_pass),
  " self-failing assays alone)",
  "; exact: ", exact_reactions[["strict"]],
  " (", length(exact$strict), " shared groups",
  if (!proven[["strict"]]) {
    ", best found within the time limit"
  } else {
    ", proven minimum"
  }, ")"
)
