# 0157 — A 3' run is counted in the case the template spells, and an anchor that names no base is not a run of zero

- Status: accepted
- Date: 2026-11-29
- Supersedes: none
- Builds on: [ADR 0122](0122-a-lower-case-sequence-is-the-same-sequence.md)
  (a lower-case sequence is the same sequence), [ADR 0132](0132-an-unknown-frequency-is-answered-not-crashed.md)
  (an unknown is answered, not crashed)

## Context

`terminal_run()` (`R/marker_sanger.R`) reports the length of a primer's
3'-terminal run of one base.  `m_primer <- 2L - pmax(run_f, run_r)` turns that
count into the margin `gate_sanger_primer` reads, a gate whose floor is the
3-run a designer may tolerate (`KASP_SANGER_FLOOR$primer`), so a 4+ run is
already refused earlier by `has_run()` and the count decides *ranking* at
3 and below.

The counter matched `([ACGT])\\1*$` without a case flag, while every other
reader of the same primer folds case: `primer_tm()` upper-cases at its
boundary, `has_run()` builds its regex with `(?i)`, and `gc_frac()` accepts
`acgt`.  A primer taken from a soft-masked reference — the usual spelling for a
plant or vertebrate genome, and a legal input for `read_genome_fasta()` — was
therefore counted as a run of zero.  With `run = 0` the margin was 2 instead of
-1, so the ladder *preferred* a pair whose 3' end carries a 3-base homopolymer
over a clean pair.  The verdict did not move (both pass the floor), the ranking
did, and ADR 0122's rule — the same sequence, whichever case — was broken by
the one function that had not been given it.

The same expression answers `0L` when `str_match()` finds no match, which covers
two different situations: a 3' base that breaks the run (`G`, a measured run of
0) and a 3' base that is not a base at all (`N`, an inosine, `NA_character_`).
The second was reported as a measurement of zero, which the ladder reads as the
cleanest possible anchor.

## Decision

Fold the case, and separate "no run" from "no base":

```r
terminal_run <- function(primer) {
  run <- stringr::str_match(primer, "(?i)([ACGT])\\1*$")[, 1L]
  known <- !is.na(match(stringr::str_to_upper(stringr::str_sub(primer, -1L)), c("A", "C", "G", "T")))
  out <- ifelse(is.na(run), 0L, nchar(run))
  out[!known] <- NA_integer_
  out
}
```

A 3' base outside `ACGT` answers `NA`, the ladder's "unknown margin is not
evidence", so a degenerate anchor fails the gate it cannot satisfy rather than
passing with a 0 that reads as clean.  `NA_character_` stays `NA`.

## Consequences

- A soft-masked template ranks a 3-run primer below a clean one, as the
  upper-case template always did; the design's ranking is now independent of the
  template's spelling.
- A primer whose 3' end names no base reports an unknown margin instead of 0,
  and `gate_sanger_primer` refuses it.  The shared grid cannot produce such a
  primer any more (ADR 0156 keeps only `ACGT` windows), so this branch is
  reachable only through a caller-supplied oligo.
- `tests/testthat/test-sanger.R`, "the 3' run is counted in any case, and an
  unknown anchor is not a run of zero": nine assertions over both cases, a
  mixed-case primer, a batch, `N`, `I`, `NA` and the margin ordering.
  `Rscript dev/test.R '^sanger$'` — 128 pass / 0 fail.  Negative control: with
  the previous body the same file reports 122 pass / 6 fail.
- No verdict in the scheme suite moved: `terminal_run()` is Sanger-only and the
  count enters the ladder as a margin below the gate's floor.

## What this does not decide

- Whether a 3-run should be refused outright rather than tolerated at the floor.
  `KASP_SANGER_FLOOR$primer` is the published tolerance and this ADR does not
  revisit it.
- The rest of the primer rules that read the 3' end (`KASP_TIES_SANGER`, the
  seed margin of `seed_margin()`) are unchanged; only the counter changed.
- Lower-case primers are still returned in the case the owner wrote them.  The
  ADR fixes the count, not the spelling of a delivered primer.
