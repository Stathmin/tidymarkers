# 0156. A template the Tm boundary cannot read is not a candidate primer

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV209
- Builds on: ADR 0128 (a character outside the Tm alphabet is refused), ADR
  0122 (a lower-case sequence is the same sequence), ADR 0056 (the shared
  primer grid names whole lengths).

## Context

ADR 0128 put a refusal at the Tm boundary: `primer_tm()` refuses any character
outside `A/C/G/T/I` by name instead of letting the dependency score a shorter
molecule.  Its comment states the assumption that made the refusal safe:

```r
#  The design and plot paths already keep an IUPAC letter away
#  from this boundary; the boundary now says so instead of scoring another
#  molecule.
```

That is true of the allele a designer writes into a template.  It is not true
of the template the designer scans: `primer_candidates()` builds every
`(start, length)` window on the caller's sequence, keeps the ones free of a
homopolymer / SSR, and hands the rest to `primer_tm()`.  A reference gap is an
`N` in a FASTA and is accepted by every reader ("outside the DNA/IUPAC
alphabet" is the refusal, ADR 0022), so a gap inside the scan window is a
candidate the boundary cannot read.

## What the code did

`design_sanger_marker()` on a 1200 bp template with one `N` at base 300 and
`flank = 500L` stopped before any design existed:

```
Error in `primer_tm(d$primer, conditions = conditions)`:
! Oligo 1424 has `N`; the Tm alphabet is A, C, G, T, I.
```

`Oligo 1424` is a row index in the candidate grid, not a template coordinate,
so the message names neither the argument nor the base.  The grid held 344
unreadable windows — every window of every scanned length (18–25) that covers
that one base, on both strands — and the other ~7 300 windows were discarded
with it, because the whole vector is scored in one call.

The two isothermal arms had the mirror symptom: `safe_candidates()` wraps the
same call in `tryCatch(..., error = function(e) NULL)` and answers an empty
grid, so a template gap read as "no LAMP / RPA candidate passed the filters",
naming no argument at all.

## Decision

Screen by row.  A window whose characters the shared Tm boundary cannot read is
not a candidate primer, so `primer_candidates()` drops it and keeps scanning:

```r
d <- dplyr::filter(d, grepl("^[ACGTacgt]+$", .data$primer))
```

The predicate is the alphabet every boundary the grid crosses can read,
case-folded for the reason ADR 0122 gives, and applied before the strand's
reverse complement.  `I` is in the Tm engine's table but not in the rest of the
chain: `gc_frac()` refuses it ("`seq` must be DNA") and `Biostrings`'
complement table has no entry for it, so keeping `I` in the predicate moved the
abort two lines down (`reverseComplement()`, then `gc_frac()`) instead of
removing it.  The grid refuses what the boundaries refuse; nothing that used to
be scored changes, and no design gains a primer it did not have.

The same rule holds one letter case down: `gc_frac()` treats a lower-case window
as DNA and `primer_tm()` folds case itself, so `acgt` stays in the predicate and
the grid's `primer` column keeps the template's spelling.

## Consequences

- One gap in a flank no longer kills the design: `design_sanger_marker()` on the
  same template now returns a `marker_sanger` with a 469 bp product, and the
  344 unreadable windows are simply absent from the grid.
- Every designer that screens through the shared grid inherits the rule —
  Sanger, CAPS/dCAPS (both `design_site_pair()` / `design_flanking_pair()`
  callers), ARMS, SSR, InDel, HRM and the snapshot screener — and the two
  isothermal arms no longer report a template gap as an empty candidate set.
- `Rscript dev/test.R '^sanger$'` — 119 pass / 0 fail, including the new
  "a template gap in the scan window is skipped, not fatal";
  `'^(arms|caps|hrm|ssr|indel|snapshot|design-common-primers|taqman|rpa|lamp)$'`
  — 917 pass / 0 fail.
- Negative control: with the filter removed, the new test errors with
  `Oligo 1424 has \`N\``, so the test bites.
- The property guard in `tests/testthat/test-design-common-primers.R` walks
  every IUPAC code (including `I` and the lower-case spellings) at three
  positions and both strands, and asserts the grid hands on nothing outside
  `ACGT`: 96 pass / 0 fail.  With the predicate widened back to `ACGTI` it
  fails on `gc_frac(d$primer)` — the boundary that actually refuses `I`.

## What this does not decide

- A window that is entirely unreadable yields an empty grid, and the caller's
  existing "no candidate" message names the window, not the gap.  Reporting the
  count of dropped windows is a design-report question, not this rule's.
- Lower-case and mixed-case windows were already readable through
  `primer_tm()`'s upper-case boundary (ADR 0124); the predicate only accepts
  them, it does not normalise the grid's `primer` column.
- `I` in a **template** window gets no primer, because the package's DNA
  vocabulary stops at `ACGT` plus the IUPAC ambiguity codes (`gc_frac()` is the
  boundary that enforces it) and `Biostrings` cannot complement it.  `primer_tm()`
  still reads `I` when a caller passes such an oligo directly; a designer that
  wants an inosine in a primer writes it, it does not read it from the genome.
  The IUPAC ambiguity codes other than `N` (`R`, `Y`, …) are refused by the same
  predicate and by the boundary, and a design over a degenerate consensus gets
  no primer there — as before, except that it now survives.
