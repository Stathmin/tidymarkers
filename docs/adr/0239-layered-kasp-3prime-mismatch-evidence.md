# ADR 0239 — A layered 3'-terminal mismatch evidence model beside Kwok's class

- Status: accepted
- Date: 2026-12-17
- Builds on: ADR 0202 (an unevaluated check is not a failure), ADR 0155 (a weak
  terminal flag that cannot name its class)
- Related: `R/marker_qc.R`, `R/marker_checks.R`, `R/marker_plots_map.R`,
  `R/marker_handoff_context.R`, `inst/extdata/scientific_sources.csv`,
  `inst/extdata/criterion_provenance.csv`

## Context

The existing `AS 3' mismatch base pair` row reported one qualitative class from
Kwok et al. 1990 (doi 10.1093/nar/18.4.999) when the plus-strand `REF:ALT` pair
was in Kwok's abstract table, and a bare `unknown`/`NA` otherwise.  Kwok 1990 is
a qualitative yield ranking whose published table is incomplete: four of the
twelve ordered mismatch pairs (`A:C`, `C:A`, `C:T`, `G:T`) have no class.  That
left common transversions such as `C:A` and `G:T` showing only "ungraded", and
it did not record which physical primer 3' base faced which template base on
the chosen assay strand.

Ayyadevara et al. 2000 (doi 10.1006/abio.2000.4635) is still a closed-access
full text with no OA location, no PMC record and no author manuscript located
on 2026-12-17.  Its PubMed abstract was read (PMID 10933850) and verifies only
aggregate ranges: 40-100 fold Taq discrimination for primers with 3'-terminal
T, C or G, not A, and about one-fifth as much (8-20 fold) at the penultimate
position.  No per-pair 12-ratio table is available, so that layer stays
pending honestly and no unverified per-pair number is copied.

Modern open full texts supply whole-assay context only, not per-mismatch
ratios: Ayalew et al. 2019 (doi 10.1371/journal.pone.0217222) — 49/50 wheat
KASP designs, 6.5% of 2,784 KASP assay × sample points unamplified, 13 invalid
KASP calls; Sandhu et al. 2024 (doi 10.1186/s12284-024-00711-1) — 54 rice
markers, call-error medians 5.5% NILs FPR / 5.2% NILs FNR / 4.2% RILs FNR,
maximum 12.86%.  Kalendar et al. 2022 (doi 10.3389/fmolb.2022.773956) reports
that FastPCR's AS-PCR default places the variable base at the penultimate
(second) 3' position and can shift it; KASP's terminal 3' mismatch row is a
different placement and is labelled as such.

## Decision

1. **Physical context is always recorded.**  For the REF primer over the ALT
   template, the plus strand carries `ref` over `complement(alt)` and the minus
   strand carries `complement(ref)` over `alt`.  The existing plus-strand
   `REF:ALT` pair remains the row's Kwok-convention `pair` for compatibility;
   `primer_3p`, `template_3p`, `physical_pair`, `strand` and `orientation` are
   computed and stored beside it.  `marker_mismatch_severity()` is unchanged.
2. **All 12 ordered mismatch pairs get a model layer.**  A 12-row DECIPHER
   Taq-aware efficiency table (`marker_mismatch_model_table()`, model version
   `decipher-taq-3p-mismatch@1`, `calibrated = FALSE`) scores a standard 19-nt
   primer (18-nt stem `CATGGACCTAGCATTGAC` + 3' base) against its 19-nt
   reverse-complement template with `PCR_EFF` (60 C, 4e-7 M, 0.2 M ions) using
   `tidymarkers::pcr_efficiency()` (`DECIPHER::CalculateEfficiencyPCR`,
   `taqEfficiency = TRUE`).  For each pair `match_eff` is the same primer on its
   Watson-Crick template, `mismatch_eff` is the off-template efficiency,
   `ratio = mismatch_eff / match_eff`, and
   `discrimination = match_eff - mismatch_eff` — the same on-minus-off scale as
   `KASP_LIMITS$discrimination`.  Thresholds reuse the existing KASP logic:
   `strong >= 0.5`, `moderate >= 0.4` (`discrimination - margin`), `weak < 0.4`;
   `model_risk` is `low` / `medium` / `high` by the shared discrimination bands.
   Missing/ambiguous bases remain honestly unscored; a canonical match is not a
   mismatch pair.
3. **Kwok class is kept where published; model-only evidence is advisory.**
   Known Kwok classes keep the existing pass/fail logic and short tumbler
   codes (`sev`/`mod`/`min`/`ctx`), preserving the golden KASP bitmap.  A pair
   with no Kwok class stays `status = "unknown"` (warning severity,
   non-blocking; `crate_usable()` already treats this one row as advisory) and
   reports the model class and score instead of only "ungraded".  Model output
   never silently promotes the row to `pass`, and selection/verdict semantics
   are unchanged.
4. **One row, exposed everywhere.**  No duplicate tumbler/evaluation row is
   added: the single `AS 3' mismatch base pair` row carries `primer_3p`,
   `template_3p`, `physical_pair`, `strand`, `orientation`, `kwok_class`,
   `model_score`, `model_ratio`, `model_class`, `model_risk`, `model_source`,
   `model_version`, `model_context`, `model_reason`, primer context metadata,
   and empirical/design/Ayyadevara context strings; `marker$mismatch_evidence`
   flattens the same row, and acceptance columns are prefixed
   `as_mismatch_*`.  The tumbler shows known short codes unchanged and model-only
   pairs as `C:A 0.68` (compact, textual/neutral; no overlap).
5. **Literature state is explicit.**  `scientific_sources.csv` records
   Ayyadevara 2000 as `abstract` with its verified aggregate ranges and pending
   per-pair table, Kwok 1990's incomplete qualitative matrix, and Kalendar 2022's
   FastPCR penultimate rule.  `criterion_provenance.csv` keeps `kwok1990` as the
   criterion source and states the uncalibrated model layer and pending
   Ayyadevara table.

## Consequences and limits

- The model is a prediction in a standard context, not a calibration.  The
  actual assay primer length, Tm, GC and 3' context are recorded on the row for
  interpretation; a per-pair Ayyadevara/measured model remains pending.
- The model disagrees with Kwok in places (e.g. `T:T` is Kwok minimal but this
  standard-context Taq model predicts strong discrimination); both layers are
  shown side by side and neither is silently overwritten.
- `rht-diff.R` normalizes the new evaluation columns/detail for the golden RDS;
  every other field is still compared exactly.  The golden KASP bitmap remains
  byte-identical.
