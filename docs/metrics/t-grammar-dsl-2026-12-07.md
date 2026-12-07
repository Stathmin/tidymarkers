# T-GRAMMAR-DSL — homolog traps as layers of the plan grammar

Date: 2026-12-07. Task: sprint 2026-11-30, `T-GRAMMAR-DSL`.
Branch: `main` (one writer). ADR: `docs/adr/0224-trap-layers-in-the-plan-grammar.md`.

## Goal

Move the existing `traps`, `trap_policy` and `trap_max_mismatch` policy out of
the argument list of `design_kasp_markers()` and into the grammar the package
already has: `marker_plan() + marker_traps() + marker_trap_policy()`, built on
the existing internal `marker_layer()` and `+.marker_plan`. No new design
primitive is introduced. `kasp_assay()`, `traps()` and `reject_on_trap()` do
not exist in this package and are not claimed here.

## API

Before (still supported, eight formals):

```r
design_kasp_markers(
  genome, loci, variants = loci, BPPARAM = NULL, ...,
  traps = NULL,
  trap_policy = c("reject", "penalise", "report"),
  trap_max_mismatch = 1L
)
```

After (the same policy as plan layers):

```r
marker_plan(genome) +
  marker_targets(loci) +
  marker_tech(schemes = "snp") +
  marker_traps(traps, max_mismatch = 1L) +
  marker_trap_policy("reject")
```

| function | formals | role |
|---|---|---|
| `marker_traps(traps = NULL, max_mismatch = 1L)` | 2 | set of homologs and the mismatch budget; `NULL` is off |
| `marker_trap_policy(policy = c("reject", "penalise", "report"))` | 1 | what a hit does to the verdict |
| `design_kasp_markers(...)` | 8 | compatibility wrapper over the two layers |

`marker_plan()` gains the resolved fields `traps`, `trap_policy` and
`trap_max_mismatch`; their defaults (`NULL`, `"reject"`, `1L`) keep a plan
without the layers byte-identical to the pre-ADR plan.

On the plan-native path `marker_solve()` screens each designed KASP assay with
the same internal `homolog_trap_hits()`. A hit adds `trap_hits`, `trap_note` and
`trap_policy` to the marker; `"reject"` moves its own verdict to `"fail"` so
`marker_ok()` tries the next chemistry, `"penalise"` moves a non-failing
verdict to `"warn"`, and `"report"` only records the hit. `attempt_cause()`
names the trap when a scheme is refused.

`design_kasp_markers()` keeps its signature and its result schema. Its three
trap arguments are documented as a wrapper over the layers (soft deprecation in
prose, no runtime warning: the batch captures caller warnings into `note`, so a
deprecation warning there could change a documented column).

## Differential check

Full genome design of the Omsk 51 and KASP 60 cohorts costs hours and was not
re-executed. The comparison uses the frozen per-locus verdicts from the
previous tasks and the same `apply_trap_verdict()` the package ships, so the
only variable is where the policy is read from:

- **old path** — `match.arg()` on the batch argument, then
  `apply_trap_verdict(verdict, n_fail, hits, "reject")`;
- **new path** — `marker_plan(genome) + marker_traps(traps) +
  marker_trap_policy("reject")`, then the same call with `plan$trap_policy`.

| cohort | rows | layer vs wrapper | empty-trap identity | source |
|---|---:|---:|---:|---|
| Omsk 51 | 51 | 51/51 | 51/51 | `/tmp/opencode/omsk/final51.csv`, `traps/loci_final.csv`, `traps/hits_final.csv`, `traps/traps.csv` |
| KASP 60 | 60 | n/a (no trap archive) | 60/60 | `/tmp/opencode/wave-kasp-60.csv` |

Omsk 51 has 13 primer hits on 3 loci. Under the new `reject` layer the before
distribution `3 fail / 8 pass / 6 unknown / 34 warn` becomes
`6 fail / 8 pass / 5 unknown / 32 warn`; the empty set is the identity
(51/51). The archived `verdict_after` column of `T-POLYPLOID-TRAPS` agrees on
46/51 rows by design: that task used its own rule ("both AS primers on a trap →
fail, COM only → warn"), while `apply_trap_verdict()` is the package's policy
(`reject` fails any hit, `penalise` downgrades a pass to warn). The difference
is the policy, not the layer.

KASP 60 has no archived primer sequences, so its trap differential cannot be
replayed from the frozen table; its 60/60 column checks that an empty trap
layer leaves every archived `pass`/`fail` unchanged. The layer-versus-wrapper
equivalence with a non-empty trap set is exercised live by
`tests/testthat/test-competitive-homologs.R` on the synthetic homolog fixture.

Reproduction (needs the frozen files above):

```r
pkgload::load_all(".")
design <- read.csv("/tmp/opencode/omsk/final51.csv")
hits <- read.csv("/tmp/opencode/omsk/traps/hits_final.csv")
genome <- Biostrings::DNAStringSet(c(Chr1 = "ACGTACGTACGTACGT"))
plan <- marker_plan(genome) + marker_traps(
  read.csv("/tmp/opencode/omsk/traps/traps.csv")
) + marker_trap_policy("reject")
```

## Checks

- `Rscript dev/test.R competitive` — 54 pass / 0 fail / 0 skip, wall 1m 54s,
  peak RSS 736.3 MB. New cases: layers write the plan and reject bad
  arguments; the plan-native solver and the batch wrapper agree on the same
  trap fixture (`reject` makes the scheme fail, `report` keeps it and records
  the hits); an empty trap layer leaves `ok` and `scheme` unchanged.
- `Rscript dev/check.R --quick` — green (documentation sync, styler, lintr,
  ledgers, user API, docs/artifacts).
- Public surface: `marker_traps()` has 2 formals, `marker_trap_policy()` 1,
  `design_kasp_markers()` keeps 8.

## Limits

- No full-genome re-design of Omsk 51 or KASP 60 was run; the differential
  reads the frozen verdicts and the archived hits. A later run with the genome
  mounted should be a straight wrapper-versus-layer comparison.
- The archived `T-POLYPLOID-TRAPS` rule is not `trap_policy`; the 46/51 row is
  explained by that rule difference, not by a layer regression.
- Plan-native trap screening is wired for `marker_assay` (KASP) designs;
  other chemistries return the marker untouched, which is the same scope the
  batch verb had.
- `marker_design_panel()` keeps its existing signature and behaviour; the
  layer seam is available below it, and the panel is the older high-level
  entry point.

## Files

- `R/marker_plan.R` — `marker_traps()`, `marker_trap_policy()`, plan fields,
  layer error message.
- `R/marker_object.R` — `design_kasp_markers()` builds the layer stack and
  reads the resolved config; the flags are documented as the wrapper.
- `R/marker_solve.R` — `marker_apply_traps()` and the trap-aware attempt cause.
- `R/marker_homologs.R` — unchanged judge (`homolog_trap_hits()`,
  `apply_trap_verdict()`, `homolog_trap_note()`).
- `tests/testthat/test-competitive-homologs.R` — new layer tests.
- `docs/adr/0224-trap-layers-in-the-plan-grammar.md`,
  `docs/adr/README.md`, `NEWS.md`, `ROADMAP.md`.
