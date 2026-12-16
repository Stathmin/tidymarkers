# Debug log

## 2026-11-29 — claims and the linked-target crate

Four defects made a soybean crate look finished while its claims were empty or
wrong. Each one is now covered by a regression test; none is fixed by relaxing a
threshold.

1. **One-base coordinate shift.** `crate_shift()` mapped a real position to a
   locus slice as `pos - offset`, but `offset` is the real coordinate of local
   base 1, so the correct map is `pos - offset + 1`. Every design landed one
   base 5' of the variant, the allele-specific primer could not match, and
   in-silico PCR returned REF 0 / ALT 0 for all four loci. Fixed in
   `R/marker_crate.R`; `test-crate-real.R` now asserts REF 1 / ALT 0.

2. **Stale `solved.rds`.** `marker_artefact()` writes `solved.rds` only when the
   file is absent, so the linked-retry design was discarded and the artefact
   kept the first (lead) design. The crate now deletes the stale file before
   writing the final panel; the test compares `plan$targets` positions with the
   retried selection.

3. **Linked substitution without provenance.** A linked candidate could be
   selected, but the panel was never retried after a lead failure, and the
   patent table had no `target_source`. `allow_linked_targets = TRUE` now
   retries the next-ranked candidate when the lead is not usable, records the
   failure reason, and keeps `target_source`, `linked_from`, `linkage_r2`,
   `distance_bp`, `search_ring_bp` and `linked_reason` on the marker.

4. **Claims lost the linked fact.** `marker_patent_markers()` now emits one row
   per designed marker with the linkage columns and an explicit claim
   (`assay targets linked marker … in place of lead … because …`), and
   `marker_patent_validate()` checks lead rows carry no linkage and linked rows
   carry complete linkage. Lead rows keep the linkage fields empty.

A crate can still be honestly incomplete: on the J8 slice the q.PH.19-2 linked
target has no assay that passes the amplicon and discrimination checks. The
record then says `verdict = "incomplete"` and names the target and reason; it is
not reported as a pass.

## 2026-11-29 — whole-genome build is honestly incomplete

The slice crate designs 4/4. The whole-genome run designs 2/4. The two failures
are not the slice bugs above: with the real genome attached, the lead assays for
q.TSW.19-1 (Gm19:37069082 A>G) and q.VER2.06-1 (Gm06:18429048 C>T) carry 6 and 2
exact off-target primer hits. The crate retries their only LD tags, and those
tags cannot be designed (homopolymer/SSR and no surviving AS pair). The verdict
is `incomplete` with both targets named. A slice-only pass is not promoted to a
genome-wide pass.

The archived `dev/soybean-whole-genome.R` also assumed the legacy locus crate returned the
record; it returns the crate directory. The wrapper now reads
`marker-crate.json` from that directory before reporting.

