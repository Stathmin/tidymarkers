# 0105 — An artefact names the scenario its caller states

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0009](0009-panel-orchestrator-contract.md) (panel
  orchestrator contract), [ADR 0011](0011-release-artefact-and-mcp-contract.md)
  (the release artefact and its contract fields)

## Context

`marker_locus_crate(dossier, genome, ..., scenario = "J3")` documented its
`scenario` argument ("the artefact scenario, `\"J3\"` by default") and then
never read it. The label was fixed twice inside `marker_design_panel()`:

```r
solved$scenario <- "J3"
...
artefact = marker_artefact(solved, dir = dir, created = created, scenario = "J3")
```

so a crate asked for another scenario said `J3` everywhere:

```r
crate <- marker_locus_crate(dossier, genome, scenario = "J5")
crate$artefact$manifest$contract$scenario
#> "J3"
```

The RO-Crate keyword is built from the same field
(`paste0("scenario:", m$contract$scenario)`), so the published crate carried a
wrong attribution. ADR 0011 names a wrong attribution as worse than an
explicit gap: `marker_artefact()` already refuses anything outside
`J1`–`J7`/`unspecified` and hashes the value into `id`, but the panel
re-supplied a constant after the caller had chosen.

The same class as the recent guard work, one step earlier in the chain: the
value was not used at all, so no guard could have caught it.

## Decision

- `check_scenario()` is the single predicate for the allowed labels; it lives
  in `R/marker_artefact.R` next to the artefact that hashes the value, and
  `marker_artefact()` calls it instead of inlining the rule.
- `marker_design_panel()` takes `scenario = "J3"` (after `dir`, before
  `...`), judges it at entry, stores it on the solved plan and passes it to
  `marker_artefact()`.
- `marker_locus_crate()` judges its own `scenario` at entry — before the
  genome index is built — and passes it to the panel.

The default stays `"J3"`: the committed J3 fixture is byte-identical, and the
panel's own default is still the scenario it was graduated for. A crate with no
`scenario` therefore stamps exactly what it stamped before.

## Rejected alternatives

- **Drop the `scenario` argument from the crate.** The crate is the public
  entry point for a GWAS locus run; J1–J7 are the executable scenarios that run
  is supposed to be attributed to (ADR 0009). Removing the only way to state
  that would leave the label fixed forever.
- **Let the crate rewrite the manifest after the panel returns.** The value is
  hashed into the artefact `id`; rewriting the field after hashing would make
  `id` disagree with the record it names.
- **Keep the inline check in `marker_artefact()` and duplicate it.** Two copies
  of an allow-list drift; the panel is reached from three call sites.

## Consequences

- A crate or panel asked for `J5` stamps `J5` in `contract`, in the artefact
  `id` and in the RO-Crate keywords.
- `NA`, a vector, `"J9"` and a number refuse at entry with
  `` `scenario` must be one of J1-J7 or "unspecified". `` — the panel refuses
  before any designer runs, the crate before any index is built.
- Every existing caller keeps the `J3` default and byte-identical output.

## Verification

`Rscript dev/test.R '^panel$'` — `pass 104 / fail 0 / error 0 / warn 0 /
skip 0` (log `dev/logs/test-filter-panel-20261128-203456.log`). The new block
designs with `scenario = "J5"` (HRM path, no OligoArrayAux) and asserts the
solved plan and the manifest contract both say `J5`, then drives `NA`, a pair,
`"J9"` and `3L` to the refusal.
