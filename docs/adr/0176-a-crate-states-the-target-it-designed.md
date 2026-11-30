# 0176 — A crate states the target it designed, and converts a window before it designs

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (twelfth), soybean locus crate
- Builds on: ADR 0110/0112 (a dossier position and chromosome are judged before
  they are compared), ADR 0105 (an artefact names the scenario its caller
  states), `KASP_LIMITS` and `discrimination_band()` (one policy, one grade)

## Context

`marker_locus_crate()` reads a Merovingen `gwas-locus-dossier-v1`, designs a
panel on the dossier's loci, grades the pairs through a `genome_index` and packs
an RO-Crate. Three things it did not do, each measured on the committed soybean
fixture (`inst/extdata/locus-crate/soybean/`, windows of GCF_000004515.6):

1. **The window offset was recorded, wrong, and never applied.** The fixture
   generator wrote the FASTA header as `pos - flank + 1 .. pos + flank` and
   `provenance.window.assembly_start = start + 1L`, though the first base it
   scanned is `start`. Measured against the panel's own primers
   (`soybean_worked_panel_primers.csv`, assembly coordinates): chr6 base 1 is
   13 278 311 (header said 13 278 312), and base 25 001 is 13 303 311, the
   locus; chr19 base 1 is 44 407 455 (header said 44 407 456). The crate read
   `bp` and used it as a window coordinate, so a dossier written in assembly
   coordinates — the real case, where the genome handed in is a window around
   the locus — designed one offset away from the allele and the pair scan
   returned no product at all (the `unknown` verdict "assay primers do not
   match the genome").

2. **Discrimination was not stated.** The panel keeps a per-candidate
   discrimination margin, and `KASP_LIMITS` grades it: `low` at or above 0.5,
   `medium` within the 0.1 near-miss margin, `high` below both. The crate
   graded specificity only, so a design that cannot separate the alleles read
   the same as one with room to spare.

3. **A failed lead stayed a failed lead.** The worked soybean panel already
   replaces one: its branch-number lead is a one-base indel that no
   allele-specific assay can read, and the panel designs the proxy SNP 19.8 kb
   away at r2 = 0.989. A dossier may offer such candidates; the crate ignored
   them.

## Decision

- A dossier position is read in both frames. `locus_window()` judges the
  window block before it is used, `locus_window_pos()` converts an assembly
  address inside the window to the window coordinate (and refuses a position
  outside it), and the row keeps `pos` (the frame the genome is designed in)
  and `pos_assembly`. The generator and the committed fixture now record
  `start`, not `start + 1`.
- Every designed target is reported with its discrimination **and** the policy's
  band, `discrimination_band(disc)`. The crate does not invent a second
  threshold.
- A lead is failed when its design failed or its band is `high`. A failed lead
  with a dossier candidate at `r2 >= LOCUS_LINKAGE_FLOOR` (0.8, the published
  tag-SNP substitution bar) is re-designed on that candidate; the panel is run
  once more only in that case, so the artefact never mixes two runs. A weak
  link (below the floor) or an unstated one is not a substitute.
- The crate writes `claims.tsv`, one row per locus: requested target, designed
  target, `target_source` (`lead` / `linked`), `linked_to`, `linkage_r2`,
  `linkage_source`, discrimination and band, specificity verdict and tier,
  `pos_assembly` and `status`. `locus_claims_validate()` refuses a table that
  contradicts itself (a link without an r2, a lead with a link, a band that is
  not the policy's grade, two claims for one locus) before the file is written,
  and the file is a hashed member of the crate.

## Consequences

- A crate can be asked, in one file, "is the marker I got the locus I asked
  for, and on what linkage does the substitution rest?" — the question the
  worked panel's own gates answer in prose.
- The soybean fixture still designs both leads, so `claims.tsv` there is two
  `lead` rows with no linkage; the substitution path is covered by
  `locus_claim_plan()`'s tests (a 0.989 candidate is taken, a 0.5 one is not).
- A design that fails both the lead and its candidate is reported as
  `not designed` rather than silently dropped, as long as some locus designed.
