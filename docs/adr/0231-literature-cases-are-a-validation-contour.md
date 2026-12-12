# ADR 0230 — A published marker is a case, and a case is a validation contour

- Status: proposed
- Date: 2026-12-13
- Builds on: ADR 0209 (a plan is a list of layers), ADR 0229 (a marker system is
  an entry over alleles, chemistries, context and traps)
- Related: `assemble_primer_assay()`, `design_system()`, `marker_design_checks()`,
  `inst/extdata/scientific_sources.csv`, `inst/extdata/science_ledger.csv`,
  `dev/specificity-oracle.R`

## Context

The evidence layer holds 134 registered sources, 160 extracted tables and 377
ledger rows. Most rows are `report` (a claim kept for comparison) or "can
support a citation but not a verdict": the corpus was read for sequences,
conditions, mismatch positions and outcome rates, not for calibration. Nothing
in it re-runs a published assay against the genome it was designed on.

A paper usually states a case in the shape this package already uses: a genome,
a region, a handful of alleles, one chemistry, primers, and an outcome ("these
four alleles are told apart"). That is exactly `design_system()`'s input plus a
published trio. A case can therefore be rebuilt as an object and re-checked
without inventing a second pipeline.

## Decision

### 1. A case is a row with a genome and an allele set

```
case_id            ledger key
genome             species + build (IWGSC v1.0, TAIR10, ...); no build, no case
region             chrom / start / end
alleles            allele, chrom, pos, ref, alt, role (2-5 rows)
chemistry          kasp, caps, hrm, arms, ...
published_primers  the trios the paper prints (may be empty)
published_outcome  the paper's claim, verbatim, before anything is run
access             fulltext | supplement | abstract | closed
status             complete | partial (a field is missing, say which)
```

`access = abstract` and `status = partial` cases are listed and counted, never
ran: the ledger already refuses to let an abstract calibrate a rule.

### 2. Two verdicts, independent, both falsifiable

`rht-case-build.R` assembles the published trio with
`assemble_primer_assay()` and designs the same allele set with
`design_system()`. The case records

```
published_ok   what the paper claims
in_silico_ok   the published arms product on exactly the claimed alleles
redesigned_ok  our system leaves `uncovered` empty
```

The claim is written before the run. A disagreement is a finding, not a test
failure: it means the extract, the build or the assay is wrong, and the case
says which field it suspects.

### 3. Style is part of the decision

Case code is written the way the agreed example script is written: the plan is
one expression, layers added with `+`, no flag soup, no hand-rolled engine
calls, one function per step, outputs to `dev/out`. A case builder that grows
`if (mode == ...)` branches instead of layers is rejected in review.

## Consequences

- The corpus gains a second use without a second schema: the same extracts feed
  a re-runnable case.
- `design_system()` gets its first external check that is not a synthetic
  fixture; an `uncovered` allele on a published case is a defect report against
  the designer.
- A case costs a genome read and a design run; cases are built on demand and
  their objects are `dev/out/case-<id>.rds`, not shipped in the package.
- Partial cases stay in the table with their missing field named; they are not
  silently dropped.
