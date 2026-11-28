# ADR 0118 — An allele roster is compared without case

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0117 (a site class judges the reference allele)

## Context

`marker_snp_alts()` decides which ALT alleles reach the primer engine: a
ref-only ALT is dropped, an all-SNP roster with more than one ALT is
*degenerate* (one IUPAC 3' base covers them), anything else keeps the
single-allele path. `assemble_kasp_assay()` takes `alts_in`, `degenerate`,
`alt_pass` and the rewritten `snp` from it, and the assay contract asks
`marker_site_class(ref, marker_snp_alts(row)$alts_in)` whether the site is
designable.

The roster was compared exactly, while every other allele comparison in the
package is case-insensitive (`toupper()`; ADR 0117 states the rule for the site
class). Measured on the committed helper:

- `ref = "a", alt = "G", alt2 = "A"` was read as a 2-ALT degenerate site:
  `alt_pass = c("G", "A")`. The degenerate 3' code then covers `A` as well, so
  the "ALT" primer also extends the reference template — the failure the
  function's own comment says it drops a REF ALT to prevent.
- `ref = "A", alt = "g", alt2 = "C"` dropped `g` from the SNP roster: the site
  is two SNP ALTs, but `degenerate` was `FALSE` and `alt_pass` was the single
  lower-case `"g"`.
- `ref = "A", alt = "G", alt2 = "g"` counted one allele twice in `alts_in`.

## Decision

- `marker_snp_alts()` upper-cases the ALT roster and the REF before comparing
  them, and deduplicates after the case fold (`c("g", "G")` is one allele).
- `alts_in` and `snp$alt` are therefore upper-case, which is the form the
  design path already assumes; `setdiff(..., ref)` drops a REF ALT regardless of
  its spelling.

## Alternatives rejected

- **Upper-case only the comparison, not the returned roster.** `alt_pass` and
  the rewritten `snp$alt` would keep a lower-case allele in the design path,
  where nothing else normalises it.
- **Refuse a lower-case allele.** Its meaning is unambiguous, and every other
  allele reader accepts it; a refusal would be a new failure mode for data the
  package already reads.

## Consequences

- A REF ALT spelled in the other case no longer enters the degenerate 3' code:
  the ALT primer stops matching the reference template.
- A lower-case ALT roster designs the degenerate site it describes, and one
  allele spelled twice is one ALT.
- `alts_in`/`alt_pass`/`snp$alt` are upper-case; callers already treat alleles
  as upper-case letters.

## Verification

- `tests/testthat/test-alleles.R`, "marker_snp_alts resolves an ALT roster into
  the set the primer must cover" — added: `ref = "a", alt2 = "A"` is not
  degenerate and `alt_pass` is `"G"`; `alt = "g", alt2 = "C"` is degenerate over
  `G`/`C`; `alt2 = "g"` under `alt = "G"` is one ALT.
- `Rscript dev/test.R allele` — 38 pass / 0 fail.
