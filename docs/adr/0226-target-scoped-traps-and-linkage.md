# ADR 0226 — Traps are target-scoped; linkage fallback checks the linked target's own traps

- Status: proposed
- Date: 2026-12-08
- Builds on: ADR 0209 (a plan is a list of layers), ADR 0224 (traps are plan
  layers), ADR 0225 (the public API is the plan grammar)
- Supersedes: the plan-scoped `plan$traps` reading in `marker_apply_traps()`
- Related: `marker_crate_policy()` (`allow_linked_targets`, `ld_min`,
  `maf_min`), `competitive_homologs()`, `marker_traps()`,
  `marker_trap_policy()`

## Context

`marker_traps()` stores one `homolog_set` on the plan. `marker_apply_traps()`
then applies that one set to every designed assay. That is correct for a
single-target plan and wrong for a linkage region:

- a linkage region holds a lead target and several linked/neighbour targets,
  and each target has a different sequence, so each has a different set of
  homeologs/paralogs;
- a trap hit on the lead must not silently reject a linked target, and a clean
  lead must not licence a linked target whose own homolog was never screened;
- `allow_linked_targets` currently decides fallback before traps are consulted,
  so a linked target can be accepted with its traps unchecked.

The polyploid case makes this concrete: the A/B/D homeolog of the linked gene
is not the A/B/D homeolog of the lead SNP.

## Decision

### 1. One trap set per target, with an explicit plan-scoped legacy form

`marker_traps()` accepts either:

- a `homolog_set` / data frame with `sequence` (the historical plan-scoped set,
  stored under the key `"*"`), or
- a named list keyed by target id, or a data frame with a `target_id` column
  plus `sequence` (the target-scoped form).

The signature stays at two arguments, so ADR 0225's eight-argument rule holds.
`marker_traps()` stores `plan$traps` as a named list; the plan field
`trap_max_mismatch` and the `marker_trap_policy()` layer are unchanged.

### 2. Resolution order

`marker_apply_traps(m, plan)` resolves the set for assay `m` in this order:

1. the target id of `m` (`target_id`, falling back to `label`);
2. the `"*"` plan-scoped set, if no target-specific set exists.

When a multi-target plan resolves through `"*"`, the verdict note records
`trap_scope = "plan"`. That is a visible legacy path, not a silent default.

### 3. Linkage fallback is trap-aware

`marker_crate_policy(allow_linked_targets = TRUE, ...)` keeps its meaning: the
solver may try the next-ranked linked target when the lead is not usable. The
fallback now has one more condition:

- the linked target's own traps are applied before it can be accepted;
- a `"reject"` hit blocks the fallback with reason `linkage_trap_blocked`;
- a `"penalise"` hit turns the fallback into `warn` with the same reason;
- a `"report"` hit records the hit and leaves the verdict unchanged;
- if the linked target has no trap set and the plan has no `"*"` set, the
  fallback reports `trap_scope = "unchecked"`; it is not counted as clean.

The lead is never rejected because a linked target has a trap, and a linked
target is never rejected because the lead has one.

### 4. Region is not a new layer

A linkage region is already expressed by the target rows (`chrom`, `pos`,
`linkage_group`, `role`) and `marker_crate_policy()`'s LD bounds. This ADR does
not add a `marker_region()` layer; adding one would duplicate target identity
and create two places to describe the same interval.

### 5. Caching

A target-scoped `homolog_set` is cached by `hash(target_sequence) + build +
method + min_identity + max_homologs`. Two targets with different sequences
never share a cache entry, even when they sit in one LD block.

## Invariants

1. Every target has at most one trap set; the plan may also carry one `"*"`
   set. There is no region-level or panel-level policy set.
2. A trap hit on target A never changes target B's verdict.
3. Linked fallback never accepts a target whose traps were not consulted.
4. `design_kasp_markers(traps=...)` remains a global wrapper and produces the
   same verdict as a one-target plan with `marker_traps(traps)`.
5. A multi-target plan with only `"*"` is reported with `trap_scope = "plan"`.
6. Two `marker_traps()` layers with different sets are an error, not a silent
   overwrite; one layer replaces the previous only through the documented
   last-layer rule.
7. `marker_traps()` stays at two formals.

## Consequences

- Multi-target plans pay one `competitive_homologs()` call per target, but the
  sequence-hash cache makes a linked region cheap after the first pass.
- The verdict schema gains `trap_scope` (`target`, `plan`, `unchecked`); tests
  and reports must carry it.
- `marker_crate_policy()` remains the only linkage policy; no new flag is
  added to `design_kasp_markers()`.
- Existing single-target plans are byte-identical: the `"*"` set resolves
  exactly as before, only the note says `trap_scope = "plan"`.

## Acceptance tests

- synthetic plan with lead and linked target, lead traps clean and linked
  traps dirty: lead `pass`, linked blocked with `linkage_trap_blocked`;
- the reverse: lead blocked, linked clean: fallback accepted only when
  `allow_linked_targets = TRUE`;
- `design_kasp_markers(traps=)` and one-target plan agree byte-for-byte;
- a multi-target plan with only `"*"` notes `trap_scope = "plan"`;
- Omsk 51 and KASP 60 keep the same verdicts when every target resolves to the
  same trap set.
