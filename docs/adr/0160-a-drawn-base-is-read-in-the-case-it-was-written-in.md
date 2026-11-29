# 0160 — A drawn base is read in the case it was written in

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0122 (a lower-case sequence is the same sequence),
  ADR 0142 (a lower-case oligo is the same oligo to the run screen),
  ADR 0157 (a 3' run is counted in the case the template spells),
  ADR 0159 (a homopolymer run is counted in any case)

## Context

The plot layer is the last reader of an oligo that interpreted a base without
folding case. Three sites read a base, and each answers a *picture*, so the
wrong answer is silent:

- `plot_self_complementarity()` (`R/marker_plots_map.R`) complements the raw
  string: `outer(b, chartr("ACGT", "TGCA", b), "==")`. `chartr()` leaves a
  lower-case letter unchanged, so in `"gaaggt..."` every base is its own
  complement and the dot-plot pairs each base with itself. Measured on
  `"GAAGGTGACCAAGTTCATGCT"`: 108 pair positions upper-case, 113 lower-case —
  the 21 diagonal dots are not Watson-Crick pairs at all.
- `oligo_letters()` (`R/marker_plots.R`) gates the SSR/hairpin highlight with
  `grepl("^[ACGT]+$", s)`, no fold, so a lower-case primer is drawn without its
  repeat and stem marks (the same filter ZV212 fixed in the criterion table).
- `primer_features()` (`R/marker_plots.R`) reads the 3' clamp base with
  `substr(d$seq, last, last) %in% c("G", "C")`, so a lower-case primer ending in
  `g`/`c` is labelled `broken` and drawn without its clamp.

A soft-masked reference, a primer pasted from a paper and an imported marker all
reach these functions with lower-case oligos; `read_genome_fasta()` upper-cases,
so no end-to-end test on a package-built assay ever saw the difference.

## Decision

Fold case where a base is *read*; keep the caller's spelling where it is
*drawn*.

```r
# marker_plots_map.R
b <- strsplit(toupper(seq), "")[[1L]]
good <- outer(b, chartr("ACGT", "TGCA", b), "==")
unnamed <- !b %in% c("A", "C", "G", "T")
good[unnamed, ] <- FALSE
good[, unnamed] <- FALSE

# marker_plots.R — highlight predicate and 3' clamp base
if (grepl("^[ACGT]+$", toupper(s))) { ... }
d$clamp <- dplyr::if_else(
  substr(toupper(d$seq), last, last) %in% c("G", "C"), "ok", "broken"
)
```

`seq_disp` is untouched: the letters on the track keep the case the caller
typed, and the mark over them no longer depends on it.

A character that names no base (`X`, the RPA THF mark, `N`) pairs with nothing.
Before, it was its own complement and drew a dot against itself, which read as a
pairing the sequence cannot make — the picture-level form of "an unknown base is
not a match" (ADR 0135).

## Consequences

- A lower-case oligo draws the same pairing map, the same SSR/hairpin marks and
  the same clamp as its upper-case twin. `test-plots.R` asserts the three
  equalities; the negative control (previous bodies) is 99 pass / 4 fail.
- `plot_self_complementarity()` no longer plots the diagonal for non-DNA
  characters; a PAM or a THF mark is a gap in the map, not a self-pair.
- Nothing in a verdict or a table moves: this layer only draws.

## What this does not decide

- The case family still has no roster gate. `dev/check-casts.R`,
  `dev/check-missing.R`, `dev/check-empty-schema.R` and `dev/check-writers.R`
  each catch their own family; a bare `grepl("^[ACGT]")`, `%in% c("A","C","G",
  "T")` or `chartr("ACGT", ...)` is still found by review only. The 2026-11-29
  sweep found ~30 such predicates in `R/`; `in_silico_pcr()`,
  `specificity_of()` and `exact_hit_table()` were measured case-insensitive on
  an upper-case genome and need no fix. The remaining sites are unregistered, so
  the gate is a separate item (ROADMAP ZV216), not part of this ADR.
- IUPAC codes are still not paired: `R` is not a base with a complement in this
  map, and the dot-plot does not draw its possible pairings.
