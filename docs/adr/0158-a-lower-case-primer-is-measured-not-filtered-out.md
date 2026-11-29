# 0158 — A lower-case primer is the same primer in the criterion table too

- Status: accepted
- Date: 2026-11-29
- Supersedes: none
- Builds on: [ADR 0122](0122-a-lower-case-sequence-is-the-same-sequence.md)
  (a lower-case sequence is the same sequence)

## Context

`marker_generic_checks()` (`R/marker_checks_generic.R`) is the criterion
evaluator behind `marker_design_checks()` for every non-KASP family.  It takes
the marker's primer strings once and keeps the DNA ones:

```r
dna <- primers[grepl("^[ACGT]+$", primers)]
```

Everything the table reports about a primer reads `dna`: the thermo screen
(`primer_thermo()`), the dimer screen (`dimer_thermo()`), the specificity scan
(`primer_hits()`), and the sequence checks `longest_run()`, `has_repeat()` and
`has_palindrome()`.  The filter is case-sensitive, so a primer set spelled in
lower case leaves `dna` empty and every one of those rows is answered `NA`
("unknown"), which the ladder reads as a failure it cannot vouch for
(ADR 0132).

The design path does upper-case its own primers, so a marker the package builds
is unaffected — but `marker_design_checks()` is public and accepts any
`marker_assay`, including one read from a table of lower-case primers or built
by hand.  Measured on a two-primer object at fixed sequence:

| criterion | upper | lower |
|---|---|---|
| longest homopolymer (bp) | 2 | `NA` |
| worst hairpin dG37 | -5.887 | `NA` |
| worst homodimer dG37 | -19.927 | `NA` |

Nothing about the oligo changed between the two columns; only its spelling did.
ADR 0122 already decided that the same sequence in another case is the same
sequence, so the checklist was the reader that had not been given the rule.

## Decision

Fold the case before the filter, and hand the folded strings to every reader:

```r
dna <- toupper(primers[grepl("^[ACGT]+$", toupper(primers))])
```

The reported table gains no column: `observed`, `status` and `pass` are
identical to the upper-case object for the same oligos, which the new test in
`tests/testthat/test-criteria.R` asserts row for row.

The fold is not only a filter.  Two LAMP rows — `FIP 3' ALT` and `variant at
FIP 3' end` — compare a primer's 3' base with the ALT allele, and that
comparison is a *verdict*, not a measurement the table is allowed to leave
unknown.  A raw `substr(fip, nchar(fip), nchar(fip)) == alt` answered
`observed = 0`, `pass = FALSE` for a lower-case FIP that ends in the ALT base,
so the same oligo was judged as not carrying the variant.  Both rows read the
folded base now, through one local `fip_alt()`, and an `NA` ALT answers `NA`
rather than a measured miss (ADR 0132).

## Consequences

- A lower-case primer set is measured, not filtered out: the homopolymer,
  hairpin, dimer, specificity and Tm rows carry numbers again.
- A degenerate or non-DNA primer (an inosine, an IUPAC code, a gap) is still
  excluded from `dna`, so those rows stay `NA` — the fold does not widen what
  counts as DNA.
- Upper-case input is unchanged; the table has no new rows and no new columns.
- A lower-case LAMP FIP that ends in the ALT base passes the two 3'-allele rows;
  one that ends in another base still fails them, as it should.

## What this does not decide

- The plot filters in `R/marker_plot_methods.R` and the strict-PDict test in
  `R/marker_specificity_hits.R` are still case-sensitive.  The first only
  decides what a figure draws, and the second sends a lower-case primer to the
  per-pattern scan, which returns the same hits more slowly; neither changes a
  verdict, and neither is fixed here.
- Whether a designer should deliver lower-case primers at all.  It does not
  today (it upper-cases), and this ADR keeps that: it only stops the evaluator
  from mistaking a spelling for an absence.
