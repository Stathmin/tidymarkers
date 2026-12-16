# ADR 0238 — Worked examples and marker figures rest on real cached Arabidopsis data and honest tests

- Status: proposed
- Date: 2026-12-16
- Builds on: ADR 0225 (public API is the plan grammar), ADR 0229
  (`design_system()`), ADR 0234 (every chemistry reads the layers), ADR 0236
  (eleven layers, one direction), ADR 0237 (sequence features and constraints)
- Related: `dev/ath-examples.R`, `dev/render-gallery.R`, `dev/check-gallery.R`,
  `marker_context()`, `marker_traps()`, `marker_trap_policy()`,
  `marker_plan()`, `marker_solve()`, `check_short()`, `CHECK_SHORT_MAP`

## Context

The worked examples and the vignette marker figures drifted into synthetic
demonstrations: a 600-800 bp single-chromosome toy genome with only the target
SNP, a generic `target` feature bar, no gene model, no haplotypes and no trap
loci.  The generic map also drew the amplicon above the primer rows and only
the KASP path drew the trap panel.  Pictures that look like markers but omit
genomic context invite readers to trust geometry that was never designed
against the reference genome.

The real cached data on the server already holds TAIR10 chromosomes and 20
Arabidopsis gene records plus their cached 1001 Genomes variant windows.  The
package's public grammar can carry gene models, surrounding variants,
constructed real-allele haplotypes and real TAIR10 homolog traps into the
figure.

## Decision

### 1. Real cached Arabidopsis data, never invented context

Worked examples (`dev/ath-examples.R`) and every vignette marker figure
(`dev/render-gallery.R`) use real cached Arabidopsis thaliana data:

- real TAIR10 genome sequence and the seven sequences Chr1..Chr5, ChrM, ChrC;
- real Ensembl gene models/exons/transcripts and gene symbols read from the
  cached gene JSON (not a generic `target` bar and not only the target SNP);
- real 1001 Genomes cached variant alleles in their cached windows;
- real TAIR10 homolog/trap loci found by the C2 exact-seed/vmatch method.

If layered population data (phasing, frequencies, depth) is not in the cache,
the example must not invent it: record it as unavailable, or fetch real data
into `marker_cache_dir()` through the existing cache pattern.  Synthesised
selection tables are not real data and must not masquerade as such.  Proper
mini-fixtures may arrive later, but only when clearly labelled as fixtures.

### 2. The figure contract

Every vignette marker figure (all ~20 gallery schemes) is a real selected
Arabidopsis marker from the 20 cached genes and shows:

- real genomic context: gene model/exon structure from cached Ensembl JSON,
  gene symbol, surrounding real variants;
- haplotype panel when haplotypes are carried: at least four haplotypes built
  from real cached alleles (or more for multiallelic/haplotype examples),
  constructed phasing clearly labelled, `freq = NA` where unmeasured, with
  base/haplotype labels;
- trap panel from real TAIR10 homolog/trap loci via `marker_traps()` and
  `marker_trap_policy()`;
- full seven-sequence TAIR10 chromosome ideogram with target, hits and
  products visible, at a sensible height with no giant single-chromosome
  whitespace;
- one shared row order for all chemistries, no per-scheme branches:
  primer/oligo rows above the amplicon; amplicon sequence letters below
  primers; site/readout blocks (for CAPS, the enzyme site) below the amplicon;
  variants/gene feature at the bottom;
- short right-column tumbler labels via `CHECK_SHORT_MAP` for every scheme;

Selected-marker slots, including `lax.svg` and `duplex.svg`, are real
successful selected markers with context, never doomed or synthetic
placeholders.  Sequence letters and labels must be readable.  The KASP
`plot_primers()` layout and the wheat `dev/out/rht-b1p-kasp.png` invariant stay
unchanged; gallery SVG regeneration is intentional.

### 3. Tests assert semantics, not implementation convenience

Tests assert the semantic layers and ordering: real feature/exon rows,
haplotype count and labels, real trap rows/hits, seven chromosome sequences,
primer/oligo y above amplicon and site below amplicon, short tumbler labels,
and no doomed/synthetic content.  Byte-hash guards alone are not approval.
Existing test expectations must not be rewritten or relaxed just to bless an
implementation change; any changed expectation or shared layer logic needs its
own justification, regression test and red-team scrutiny.  A hash or gate pass
does not excuse a wrong picture.

### 4. Review and invariants

The red team opens/renders every figure and checks every requirement above,
not only md5s and a green gate.  A missing panel, wrong row order, synthetic
context or prose mismatch is REQUEST CHANGES.  `Rscript dev/check.R`,
`dev/rht-diff.R` rc=0 and the wheat KASP PNG md5
`6fcb3505bee4df53d8477700ad66e06d` remain invariants.

## Consequences

- The gallery needs the warm Arabidopsis cache; on a host without it,
  `dev/check-gallery.R` skips clearly with the missing-cache message instead
  of shipping toy figures.
- The gallery figures change deliberately and their artifact manifest hashes
  are regenerated with the real examples.
- Worked-example scenarios record missing depth/frequency as unavailable rather
  than fabricating a selection table.

## Alternatives considered

- **Keep toy genomes as lightweight gallery fixtures.**  Rejected: they made
  the vignette figures present a marker map with no real gene, haplotype or
  trap context, which is exactly the user-visible defect.
- **Draw the extra panels in the gallery script.**  Rejected: users calling
  `plot(marker)` must get the same trap/haplotype/ordering contract; the fix
  belongs in the generic plot layer.
- **Weaken existing plot-order tests to the new order.**  Rejected unless the
  shared ordering rule itself is changed with a separate justification,
  regression test and review; the rule is now explicit in ADR 0237 and in the
  generic map helper.
