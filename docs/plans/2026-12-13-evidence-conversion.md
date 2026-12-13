# Handoff: convert the evidence ledger into executable checks

Status: ready for handoff. Owner: implementer agent. Source of truth for
progress: `dev/evidence-buckets.csv`.

## Goal

Of the 226 `test` rows in `inst/extdata/science_ledger.csv`, keep only checks
that call package code. Every row is classified into one bucket and ends either
`converted` (a test that exercises a function) or `deleted` (a paper fact that
tests nothing of ours), with the decision recorded.

## Buckets

1. **paper arithmetic / description** — e.g. `39 - 7 = 32`, `13 + 18 = 31`.
   Tests the article, not the package. Delete, record in
   `docs/metrics/claims-audit-<date>.md`.
2. **published oligos and conditions** — the extract carries sequences,
   enzymes or cycles. Convert to a golden assay: `assemble_primer_assay()` (or
   the scheme's assembler) on the published oligos; assert the published
   product size, fragment pattern or discrimination. Sensitive to our windows
   and gates: moving a GC/Tm window must break it.
3. **thresholds and rules** — mismatch position, dTm floor, penalty tables.
   Convert to parameter provenance: a row in `inst/extdata/parameter_sources.csv`
   and a test `expect_equal(CONST, value)` (or the derivation from the extract),
   plus a mutation check: the constant ± 1 must fail the test.
4. **outcome rates and funnels** — `39 -> 32 -> 18`, call rates, success rates.
   Convert to a case in the archive (ADR 0231): `published_ok` vs
   `in_silico_ok` vs `redesigned_ok`, run through `design_system()`.
5. **calibration numbers** — measured error, agreement with an external engine.
   Convert to a tolerance test on our own evaluation of the same data, not on
   the table's arithmetic.

## `dev/evidence-buckets.csv`

```
source_key,extract,test_file,bucket,action,target,status,evidence
```

- `bucket` 1-5; `action` `convert|delete`; `target` the artefact (test file,
  parameter name, case id); `status` `todo|done`; `evidence` the proof (test
  path, commit, or audit row). A row may not be `done` without `evidence`.

## `dev/check-evidence.R`

Fails when: a ledger `test` row is missing from the buckets file or appears
twice; a bucket/action/status value is outside the vocabulary; `convert`
without a target; `done` without evidence; `delete` without a matching row in
`docs/metrics/claims-audit-<date>.md`; `bucket = 3` without a row for that
parameter in `inst/extdata/parameter_sources.csv`; a `target` that is a file
does not exist. Wired into `dev/check.R`.

## Acceptance

`Rscript dev/check-evidence.R` green; the audit table lists every deletion;
for at least one converted row per bucket, changing the code (window, constant,
gate) makes the new test fail. Report every claim as
`VERIFIED <command> -> <output>`.
