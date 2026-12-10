# T-WET-VALIDATION — KASP validation on plants is waiting for wet-lab calls

**Date:** 2026-12-10  
**Task:** `T-WET-VALIDATION` (night batch, 2026-12-10)  
**Status:** deferred — no wet-lab call ledger exists for the designed assays  
**Panel:** `docs/metrics/validation-panel-2026-12-01/loci.csv`  
**Script:** `dev/t-wet-validation-2026-12-10.R` (this file is its output)

## Verdict

The package has **86 designed KASP assays** (46 Tier A at package defaults, 40 Tier B at `plant_m`).
**Called: 0. Concordant: 0. Validated: 0 of 86.** Plates with calls: 0.

A marker without a call rate is not validated, and a call rate without a
truth genotype is not concordance. A marker with one discordant call is
refused validation instead of hiding behind a percentage. No per-well KASP
call table is committed here, and a scan of the programme's data
directories found none. The row
is therefore `[—]`: the import and report path is built and tested, the
validation itself waits for laboratory data.

## What is built

`marker_calls_import()` reads one row per loaded sample well:

```
plate,sample,marker,call[,well]
P1,S1,M1,REF,A1
```

- `call` is ordinal: `REF`, `HET`, `ALT`, `UNCALLED`. Common spellings
  (`A/A`, `AA`, `0`; `A/B`, `AB`, `1`; `B/B`, `BB`, `2`; the KASP cluster
  forms `A:A`/`A:B`/`B:B` and `X:X`/`X:Y`/`Y:Y`; `NC`, `N/A`, empty)
  normalise to those four classes; any other word is refused with its row.
- control wells (NTC) are not samples and must not be exported into the
  table, or they lower the call-rate denominator.

`marker_validation_report(designed, calls, truth)` returns one row per
marker and plate with `designed`, `wells`, `called`, `call_rate`,
`concordant`, `comparable`, `concordance`, `validation`, `validated` and
`missing_input`. `validated` is `TRUE` only when a call rate, a truth
genotype and no discordant call exist; `validation` names the state
(`no_call_rate`, `no_calls`, `no_truth`, `discordant`, `validated`).
A designed marker with no call keeps a row (`wells = 0`, `call_rate = NA`);
a called marker that was not designed is kept with `designed = FALSE`.

## Designed panel: per marker and plate

Rows: 86 designed markers x 0 observed plates. No call row exists, so `plate` is `—` for every designed marker.

| marker | design tier | profile | plate | wells | called | call rate | concordant | comparable | concordance | validation | validated |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all:PC1@ilr1:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC1@ilr1:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC1@ilr2:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC1@slope:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC10@ilr1:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC10@ilr1:L03 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC10@intercept:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC10@intercept:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@ilr1:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L04 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L10 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC3@ilr2:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC4@intercept:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC4@slope:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC4@slope:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC5@ilr2:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC6@ilr1:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC6@ilr2:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC6@slope:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC6@slope:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC8@intercept:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC8@intercept:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC9@slope:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L03 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L04 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L05 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L06 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr2:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@slope:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@ilr1:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L03 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L05 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L06 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L08 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L09 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L10 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC3@ilr2:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC6@slope:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC6@slope:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC6@slope:L03 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC8@intercept:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC8@intercept:L02 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC9@slope:L01 | A | default | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC1@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC10@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC10@ilr2:L02 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC10@slope:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC11@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC12@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC13@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC13@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC14@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC16@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC17@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@intercept:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@intercept:L02 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L02 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L03 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L06 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L07 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC2@slope:L08 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC4@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC4@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC5@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC6@intercept:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC7@ilr1:L02 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| all:PC9@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L07 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr1:L10 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC1@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L04 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC10@intercept:L07 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC11@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC12@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC14@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC16@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC2@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC4@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC5@ilr2:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |
| shared:PC7@ilr1:L01 | B | plant_m | — | 0 | 0 | — | 0 | 0 | — | no_call_rate | no |

Every row above has `validation = "no_call_rate"` and
`missing_input = "calls: plate, sample, marker, call"`. The two-column
truth file is a second, independent gap; it cannot make a call rate appear.

## Imported external evidence (not this panel)

These files are real measurements already shipped and gated by tests. They
are printed because they prove the quantities exist in the literature; none
of them is a call for a tidymarkers-designed assay, and none is per plate.

| source | unit | what was imported | what it cannot certify |
| --- | --- | --- | --- |
| `inst/extdata/steele2025_rice_kasp_calls.csv` | 3366 rice markers | per-marker call rate: min 0.0000, q25 0.9888, median 0.9944, q75 1.0000, max 1.0000; 3275 of 3366 at >= 0.90; 1 marker all-no-call; 589338 calls of 599148 possible; 9810 missing | no plate, no sample, no call column, no truth genotype; rice, not soybean; not a design of this package |
| `inst/extdata/rice2024_kasp_error_rates.csv` | 54 rice markers | per-marker false-positive/false-negative rates against parent-derived alleles; max error rate 0.012–0.129; NILs 45–713 genotypes, RILs 22–256 | error rates are not call-pair concordance; no call rate, no plate |
| `inst/extdata/taqman_wheat2019_concordance.csv` | platform pair, 29 assays x 94 wheat genotypes | KASP vs TaqMan 82.17%, rhAmp vs KASP 86.10% | platform-level percentage, not per marker and not per plate |
| `inst/extdata/rice2018_kasp_validation.csv` | marker | 48 of 48 markers validated under the paper's own definition (used in at least one cross) | aggregate count only: no per-marker row, no call rate, no plate |

## Exact missing input

To validate even one designed marker, a laboratory must supply two files.

1. **`calls.csv`** — one row per loaded sample well, sample wells only:

   ```
   plate,well,sample,marker,call
   P1,A1,S1,all:PC10@ilr1:L02,REF
   ```

   `call` in {`REF`, `HET`, `ALT`, `UNCALLED`}; `well` optional but required
   to tell a re-run from a duplicate. Marker ids must match
   `docs/metrics/validation-panel-2026-12-01/loci.csv` (`locus`);
   `all:PC10@ilr1:L02` is one of the 86 designed ids.
2. **`truth.csv`** — one genotype per (sample, marker):

   ```
   sample,marker,genotype
   S1,all:PC10@ilr1:L02,REF
   ```

   The decision record (`docs/decisions/2026-11-30-validation-panel.md`,
   Decision 4) already requires two known-genotype lines per locus and 10%
   blind duplicates. The control-line genotypes are the truth; the blind
   duplicates are a second concordance estimate and use the same schema.

These are the only two files. A plate manifest is not a third file: every
call row carries `plate`, so the call rate is already per plate. If a
laboratory exports only `sample, marker, call`, it must add the `plate`
column before import, or the report will read one plate for all rows.

## What would close the row

Run:

```sh
Rscript dev/test.R calls
Rscript -e '
  pkgload::load_all(".", quiet = TRUE)
  loci <- utils::read.csv("docs/metrics/validation-panel-2026-12-01/loci.csv")
  designed <- data.frame(marker = loci$locus[loci$design_verdict == "designed"])
  print(marker_validation_report(designed, "calls.csv", "truth.csv"))
'
Rscript dev/t-wet-validation-2026-12-10.R
```

and the table above changes from `call_rate = —` to measured rates. The
task closes only when at least one designed marker reaches
`validation = "validated"`: a call rate, a truth genotype and no discordant
call. A marker with a call rate alone stays `no_truth`; one disagreeing call
stays `discordant`.

## Limits of this report

- No minimum number of called samples is invented. `wells`, `called` and
  `comparable` are printed, so the reader sees the denominator and can apply
  the study's own power requirement.
- `validated` means the observed comparable calls agree, not that the error
  rate is calibrated. One agreeing call is enough to reach the state, and a
  single discordant call is enough to refuse it; the counts show which.
- No pooling across plates or markers: one row per marker and plate.
- No confidence interval is attached to a rate. The panel's power table
  (`docs/metrics/validation-panel-2026-12-01/power.csv`) is the place where
  sample size is argued, not this report.
- External rice and wheat data are cited as method evidence, never as
  validation of a soybean design.

## Reproduction

```sh
export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH
export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library
Rscript dev/t-wet-validation-2026-12-10.R
```

The script reads only committed files:

- `docs/metrics/validation-panel-2026-12-01/loci.csv` (designed set),
- `inst/extdata/steele2025_rice_kasp_calls.csv`,
- `inst/extdata/rice2024_kasp_error_rates.csv`,
- `inst/extdata/taqman_wheat2019_concordance.csv`,
- `inst/extdata/rice2018_kasp_validation.csv`.
