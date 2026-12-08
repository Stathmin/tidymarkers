# data-raw/proposed — the staging queue

A proposal is a row set that has not landed in a shared registry yet.
`../merge-proposals.R` reads every `*.csv` here, assigns it to a registry by
column signature, and refuses a conflict instead of overwriting a landed row.
Run it without `--apply` first.

Only files that a generator, `R/`, `tests/` or `man/` still reads live here.
The 2026-12-08 sweep removed everything else; the frozen set is
[`../proposed-2026.tar.gz`](../proposed-2026.tar.gz) with
[`../proposed-2026-MANIFEST.csv`](../proposed-2026-MANIFEST.csv).

## Active files

| File | Read by |
| --- | --- |
| `arms_mismatch_position.decision.md` | `R/marker_arms.R`, `test-arms-mismatch-position.R` |
| `arms_mismatch_position.proposal.md` | `data-raw/arms_mismatch_position.R` |
| `crispr_seed_rule.decision.md` | `R/marker_crispr.R`, `test-crispr-seed.R` |
| `crisprbase_registry.csv` | `data-raw/crisprbase_registry.R`, `test-crispr-crisprbase-registry.R` |
| `gen-criterion-provenance.R` | `proposed/zw4.6-sources.md` |
| `hrm_resolvability.decision.md` | `R/marker_hrm.R`, `test-hrm-curve.R` |
| `kasp_z8_scope.decision.md` | `data-raw/mismatch-discrimination.R`, `test-z8-outcomes.R` |
| `kasp_z8_scope.proposal.md` | `data-raw/wheat_platform2019.R` |
| `lamp_status.decision.md` | `R/marker_lamp.R`, `man/design_lamp_marker.Rd`, `test-lamp-status.R` |
| `lamp_status.proposal.md` | `data-raw/mismatch_rtlamp2019.R`, `data-raw/snp_lamp_lfd2025.R` |
| `rpa_anchor_rule.decision.md` | `R/marker_rpa.R`, `test-rpa-anchor.R` |
| `snapshot2026_failure_claims.rows.csv` | `data-raw/snapshot2026_sensitivity.R`, `test-typing-snapshot.R` |
| `snapshot2026_specificity_claims.rows.csv` | `data-raw/snapshot2026_specificity.R`, `test-typing-snapshot.R` |
| `taqman_status.decision.md` | `R/marker_taqman.R`, `test-taqman-status.R` |
| `tm_oracle_status.md` | `test-tm-mm2020.R` |
| `u-snapshot-absent.csv` | `data-raw/snapshot_multiplex_design.R` |
| `u-snapshot-priors.md` | `data-raw/snapshot_multiplex_design.R` |
| `v-readout-conditions.md` | `data-raw/readout_hrm.R` |
| `z5.2-family-magnitudes.md` | `data-raw/mismatch_family_crispr.R` |
| `zw4.6-sources.md` | `proposed/gen-criterion-provenance.R` |

Adding a file here means it is in the merge queue. Add it to this table in the
same commit; the next sweep removes anything neither listed nor read.
