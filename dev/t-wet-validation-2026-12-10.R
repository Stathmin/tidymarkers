#!/usr/bin/env Rscript
# =============================================================================
#  t-wet-validation-2026-12-10.R
#  Render docs/metrics/t-wet-validation-2026-12-10.md.
#
#  The report joins the designed KASP assays of the 2026-12-01 validation panel
#  to whatever wet-lab call ledger exists.  No call ledger exists for these
#  assays, so every designed marker is reported as unvalidated and the exact
#  missing input is named.  The external per-marker call rates in inst/extdata
#  are printed separately: they are real measurements, but on other plants and
#  other assays, so they cannot validate a tidymarkers design.
#
#  Usage: Rscript dev/t-wet-validation-2026-12-10.R [out.md]
# =============================================================================

pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "docs/metrics/t-wet-validation-2026-12-10.md"

loci <- utils::read.csv(
  "docs/metrics/validation-panel-2026-12-01/loci.csv",
  check.names = FALSE, stringsAsFactors = FALSE
)
designed <- loci[loci$design_verdict == "designed", , drop = FALSE]
designed <- designed[order(designed$design_tier, designed$locus), , drop = FALSE]
report <- marker_validation_report(data.frame(marker = designed$locus))

# ---- external evidence: real per-marker KASP calls and concordance ----------
steele <- utils::read.csv(
  "inst/extdata/steele2025_rice_kasp_calls.csv",
  check.names = FALSE, stringsAsFactors = FALSE
)
rice2024 <- utils::read.csv(
  "inst/extdata/rice2024_kasp_error_rates.csv",
  check.names = FALSE, stringsAsFactors = FALSE
)
wheat <- utils::read.csv(
  "inst/extdata/taqman_wheat2019_concordance.csv",
  check.names = FALSE, stringsAsFactors = FALSE
)
rice2018 <- utils::read.csv(
  "inst/extdata/rice2018_kasp_validation.csv",
  check.names = FALSE, stringsAsFactors = FALSE
)
rice2018_marker <- rice2018[rice2018$level == "MARKER--LEVEL", , drop = FALSE]

q <- stats::quantile(steele$call_rate, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)

fmt <- function(x, d = 3L) {
  ifelse(is.na(x), "—", formatC(x, digits = d, format = "f"))
}
cells <- function(x) {
  ifelse(is.na(x), "—", as.character(x))
}
md_table <- function(df, cols, heads = cols) {
  if (!nrow(df)) {
    return("_none_")
  }
  body <- vapply(seq_len(nrow(df)), function(i) {
    vals <- vapply(cols, function(cl) cells(df[[cl]][[i]]), character(1))
    paste0("| ", paste(vals, collapse = " | "), " |")
  }, character(1))
  paste(c(
    paste0("| ", paste(heads, collapse = " | "), " |"),
    paste0("|", paste(rep("---", length(cols)), collapse = "|"), "|"),
    body
  ), collapse = "\n")
}

panel <- data.frame(
  marker = report$marker,
  tier = designed$design_tier[match(report$marker, designed$locus)],
  profile = designed$profile[match(report$marker, designed$locus)],
  plate = report$plate,
  wells = report$wells,
  called = report$called,
  call_rate = fmt(report$call_rate),
  concordant = report$concordant,
  comparable = report$comparable,
  concordance = fmt(report$concordance),
  validation = report$validation,
  validated = ifelse(report$validated, "yes", "no"),
  stringsAsFactors = FALSE
)

n_designed <- sum(report$designed)
n_called <- sum(report$called)
n_concordant <- sum(report$concordant)
n_validated <- sum(report$validated)
n_tier_a <- sum(designed$design_tier == "A")
n_tier_b <- sum(designed$design_tier == "B")
n_plates <- length(unique(stats::na.omit(report$plate)))

steele_pass <- sum(steele$passes_90)
steele_zero <- sum(steele$n_called == 0L)
steele_called <- sum(steele$n_called)
steele_missing <- sum(steele$missing_calls)
rice_err <- range(rice2024$max_error_rate, na.rm = TRUE)
rice_nil <- range(rice2024$n_genotypes_nil, na.rm = TRUE)
rice_ril <- range(rice2024$n_genotypes_ril, na.rm = TRUE)
wheat_kasp_taqman <- wheat$concordance_pct[wheat$pair == "KASP vs TaqMan"]
wheat_kasp_rhamp <- wheat$concordance_pct[wheat$pair == "rhAmp vs KASP"]

md <- c(
  "# T-WET-VALIDATION — KASP validation on plants is waiting for wet-lab calls",
  "",
  "**Date:** 2026-12-10  ",
  "**Task:** `T-WET-VALIDATION` (night batch, 2026-12-10)  ",
  "**Status:** deferred — no wet-lab call ledger exists for the designed assays  ",
  "**Panel:** `docs/metrics/validation-panel-2026-12-01/loci.csv`  ",
  "**Script:** `dev/t-wet-validation-2026-12-10.R` (this file is its output)",
  "",
  "## Verdict",
  "",
  sprintf(
    "The package has **%d designed KASP assays** (%d Tier A at package defaults, %d Tier B at `plant_m`).",
    n_designed, n_tier_a, n_tier_b
  ),
  sprintf(
    "**Called: %d. Concordant: %d. Validated: %d of %d.** Plates with calls: %d.",
    n_called, n_concordant, n_validated, n_designed, n_plates
  ),
  "",
  "A marker without a call rate is not validated, and a call rate without a",
  "truth genotype is not concordance. A marker with one discordant call is",
  "refused validation instead of hiding behind a percentage. No per-well KASP",
  "call table is committed here, and a scan of the programme's data",
  "directories found none. The row",
  "is therefore `[—]`: the import and report path is built and tested, the",
  "validation itself waits for laboratory data.",
  "",
  "## What is built",
  "",
  "`marker_calls_import()` reads one row per loaded sample well:",
  "",
  "```",
  "plate,sample,marker,call[,well]",
  "P1,S1,M1,REF,A1",
  "```",
  "",
  "- `call` is ordinal: `REF`, `HET`, `ALT`, `UNCALLED`. Common spellings",
  "  (`A/A`, `AA`, `0`; `A/B`, `AB`, `1`; `B/B`, `BB`, `2`; the KASP cluster",
  "  forms `A:A`/`A:B`/`B:B` and `X:X`/`X:Y`/`Y:Y`; `NC`, `N/A`, empty)",
  "  normalise to those four classes; any other word is refused with its row.",
  "- control wells (NTC) are not samples and must not be exported into the",
  "  table, or they lower the call-rate denominator.",
  "",
  "`marker_validation_report(designed, calls, truth)` returns one row per",
  "marker and plate with `designed`, `wells`, `called`, `call_rate`,",
  "`concordant`, `comparable`, `concordance`, `validation`, `validated` and",
  "`missing_input`. `validated` is `TRUE` only when a call rate, a truth",
  "genotype and no discordant call exist; `validation` names the state",
  "(`no_call_rate`, `no_calls`, `no_truth`, `discordant`, `validated`).",
  "A designed marker with no call keeps a row (`wells = 0`, `call_rate = NA`);",
  "a called marker that was not designed is kept with `designed = FALSE`.",
  "",
  "## Designed panel: per marker and plate",
  "",
  sprintf(
    "Rows: %d designed markers x %d observed plates. No call row exists, so `plate` is `—` for every designed marker.",
    n_designed, n_plates
  ),
  "",
  md_table(
    panel[order(match(panel$tier, c("A", "B")), panel$marker), ,
      drop = FALSE
    ],
    c(
      "marker", "tier", "profile", "plate", "wells", "called", "call_rate",
      "concordant", "comparable", "concordance", "validation", "validated"
    ),
    c(
      "marker", "design tier", "profile", "plate", "wells", "called",
      "call rate", "concordant", "comparable", "concordance", "validation",
      "validated"
    )
  ),
  "",
  "Every row above has `validation = \"no_call_rate\"` and",
  "`missing_input = \"calls: plate, sample, marker, call\"`. The two-column",
  "truth file is a second, independent gap; it cannot make a call rate appear.",
  "",
  "## Imported external evidence (not this panel)",
  "",
  "These files are real measurements already shipped and gated by tests. They",
  "are printed because they prove the quantities exist in the literature; none",
  "of them is a call for a tidymarkers-designed assay, and none is per plate.",
  "",
  "| source | unit | what was imported | what it cannot certify |",
  "| --- | --- | --- | --- |",
  sprintf(
    "| `inst/extdata/steele2025_rice_kasp_calls.csv` | %d rice markers | per-marker call rate: min %.4f, q25 %.4f, median %.4f, q75 %.4f, max %.4f; %d of %d at >= 0.90; %d marker all-no-call; %d calls of %d possible; %d missing | no plate, no sample, no call column, no truth genotype; rice, not soybean; not a design of this package |",
    nrow(steele), q[[1L]], q[[2L]], q[[3L]], q[[4L]], q[[5L]],
    steele_pass, nrow(steele), steele_zero, steele_called,
    nrow(steele) * 178L, steele_missing
  ),
  sprintf(
    "| `inst/extdata/rice2024_kasp_error_rates.csv` | %d rice markers | per-marker false-positive/false-negative rates against parent-derived alleles; max error rate %.3f–%.3f; NILs %d–%d genotypes, RILs %d–%d | error rates are not call-pair concordance; no call rate, no plate |",
    nrow(rice2024), rice_err[[1L]], rice_err[[2L]],
    rice_nil[[1L]], rice_nil[[2L]], rice_ril[[1L]], rice_ril[[2L]]
  ),
  sprintf(
    "| `inst/extdata/taqman_wheat2019_concordance.csv` | platform pair, 29 assays x 94 wheat genotypes | KASP vs TaqMan %.2f%%, rhAmp vs KASP %.2f%% | platform-level percentage, not per marker and not per plate |",
    wheat_kasp_taqman, wheat_kasp_rhamp
  ),
  sprintf(
    "| `inst/extdata/rice2018_kasp_validation.csv` | %s | %d of %d markers validated under the paper's own definition (used in at least one cross) | aggregate count only: no per-marker row, no call rate, no plate |",
    rice2018_marker$validation_unit[[1L]],
    rice2018_marker$n_validated[[1L]],
    rice2018_marker$n_tested[[1L]]
  ),
  "",
  "## Exact missing input",
  "",
  "To validate even one designed marker, a laboratory must supply two files.",
  "",
  "1. **`calls.csv`** — one row per loaded sample well, sample wells only:",
  "",
  "   ```",
  "   plate,well,sample,marker,call",
  "   P1,A1,S1,all:PC10@ilr1:L02,REF",
  "   ```",
  "",
  "   `call` in {`REF`, `HET`, `ALT`, `UNCALLED`}; `well` optional but required",
  "   to tell a re-run from a duplicate. Marker ids must match",
  "   `docs/metrics/validation-panel-2026-12-01/loci.csv` (`locus`);",
  "   `all:PC10@ilr1:L02` is one of the 86 designed ids.",
  "2. **`truth.csv`** — one genotype per (sample, marker):",
  "",
  "   ```",
  "   sample,marker,genotype",
  "   S1,all:PC10@ilr1:L02,REF",
  "   ```",
  "",
  "   The decision record (`docs/decisions/2026-11-30-validation-panel.md`,",
  "   Decision 4) already requires two known-genotype lines per locus and 10%",
  "   blind duplicates. The control-line genotypes are the truth; the blind",
  "   duplicates are a second concordance estimate and use the same schema.",
  "",
  "These are the only two files. A plate manifest is not a third file: every",
  "call row carries `plate`, so the call rate is already per plate. If a",
  "laboratory exports only `sample, marker, call`, it must add the `plate`",
  "column before import, or the report will read one plate for all rows.",
  "",
  "## What would close the row",
  "",
  "Run:",
  "",
  "```sh",
  "Rscript dev/test.R calls",
  "Rscript -e '",
  "  pkgload::load_all(\".\", quiet = TRUE)",
  "  loci <- utils::read.csv(\"docs/metrics/validation-panel-2026-12-01/loci.csv\")",
  "  designed <- data.frame(marker = loci$locus[loci$design_verdict == \"designed\"])",
  "  print(marker_validation_report(designed, \"calls.csv\", \"truth.csv\"))",
  "'",
  "Rscript dev/t-wet-validation-2026-12-10.R",
  "```",
  "",
  "and the table above changes from `call_rate = —` to measured rates. The",
  "task closes only when at least one designed marker reaches",
  "`validation = \"validated\"`: a call rate, a truth genotype and no discordant",
  "call. A marker with a call rate alone stays `no_truth`; one disagreeing call",
  "stays `discordant`.",
  "",
  "## Limits of this report",
  "",
  "- No minimum number of called samples is invented. `wells`, `called` and",
  "  `comparable` are printed, so the reader sees the denominator and can apply",
  "  the study's own power requirement.",
  "- `validated` means the observed comparable calls agree, not that the error",
  "  rate is calibrated. One agreeing call is enough to reach the state, and a",
  "  single discordant call is enough to refuse it; the counts show which.",
  "- No pooling across plates or markers: one row per marker and plate.",
  "- No confidence interval is attached to a rate. The panel's power table",
  "  (`docs/metrics/validation-panel-2026-12-01/power.csv`) is the place where",
  "  sample size is argued, not this report.",
  "- External rice and wheat data are cited as method evidence, never as",
  "  validation of a soybean design.",
  "",
  "## Reproduction",
  "",
  "```sh",
  "export PATH=/opt/R-4.6.1/bin:/root/development/tidymarkers/.tools/bin:$PATH",
  "export R_LIBS_SITE=/opt/R-4.6.1/lib/R/library",
  "Rscript dev/t-wet-validation-2026-12-10.R",
  "```",
  "",
  "The script reads only committed files:",
  "",
  "- `docs/metrics/validation-panel-2026-12-01/loci.csv` (designed set),",
  "- `inst/extdata/steele2025_rice_kasp_calls.csv`,",
  "- `inst/extdata/rice2024_kasp_error_rates.csv`,",
  "- `inst/extdata/taqman_wheat2019_concordance.csv`,",
  "- `inst/extdata/rice2018_kasp_validation.csv`."
)

writeLines(md, out)
message(
  "wrote ", out, ": ", n_designed, " designed, ", n_called, " called, ",
  n_concordant, " concordant, ", n_validated, " validated"
)
