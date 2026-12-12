# ADR 0233 — Delete instead of deprecate

- Status: accepted
- Date: 2026-12-13
- Builds on: ADR 0225 (public surface is the grammar), ADR 0173 (an identical
  body is a declared pair)

## Context

`T-API-MIGRATION` moved call sites onto the plan grammar but left the
flag-heavy builders and their duplicated internals alive as "compatibility".
The result was two APIs and a per-chemistry copy of the same gates.

## Decision

Breaking release. A symbol replaced by the grammar is removed, not wrapped:

- the 18 `design_*_marker()` builders and `design_kasp_markers()` are deleted;
- `avoid_schemes()`, `scheme_uses_avoid()` and the "cannot use the avoid set"
  refusal are deleted once every chemistry reads the layer;
- `specificity_candidates`, `pair_screen`, `as_beam`, `pick_target_snp(
  specificity_candidates=)` and `design_common_primers(n=)` are deleted;
- every reference is fixed in the same commit (R/, tests/, man/, vignettes/,
  dev/, inst/mcp, CSV, MD, DOT);
- NEWS carries a `Removed` section and the version is bumped.

A no-ghost gate fails on any occurrence of a deleted symbol anywhere in the
tree; a green gate is the proof that no compatibility shim survived.
