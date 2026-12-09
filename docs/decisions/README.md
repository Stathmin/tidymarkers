# Operator decisions

Dated decisions that close a blocker with a measurement or a policy, rather
than with code alone. They are not ADRs: an ADR records a module or dependency
choice, while these records say what the operator decided when the queue asked
for a machine or a gate that this host does not have.

| Record | Decision | Status |
| --- | --- | --- |
| [0001](0001-16gb-fixpur.md) | A 16 Gb fixpur is a disk job on per-chromosome shards, not a 21.5 GB RAM job; the actual run stays an operator action | accepted (measured proxy) |
| [0002](0002-ci-strict-gate.md) | CI fails when `styler`, `lintr`, `testthat` or the test files are absent; the local gate runs on the release leg | accepted |
| [0003](0003-real-soybean-locus-crate.md) | The crate fixture uses four public Wm82.a2.v1 loci, GmHapMap LD/MAF and PMC13610494 genes; the private GWASILIY tables are excluded | accepted |
| [2026-11-30](2026-11-30-validation-panel.md) | The 101 digital loci are hypotheses: a KASP panel stratifies them, fixes 96 samples per group for the pilot and 288 for confirmation, and leaves the wet stage to the operator | accepted |
| [2026-12-01](2026-12-01-kasp-design-ceiling.md) | Random GmHapMap SNPs cap at 38.3% KASP design under six profiles; the 80–90% target moves to a designability-screened panel, and no specificity gate is lowered | accepted |
| [2026-12-10](2026-12-10-doomed-locus-in-panel-example.md) | The panel example keeps the doomed AGP10 indel as a negative example; the shipped KASP proxy at 19.8 kb, r2 = 0.989 is the rescue, and 213 stays unchanged | accepted |
