# 0173 — An identical body is a declared pair, not a rule written twice

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (tenth), ZV234
- Builds on: ADR 0119 (the dependency audit reads parsed code), ADR 0165 (a
  helper no body names is removed or registered), ADR 0172 (a comment is not a
  call site)

## Context

`dev/audit-deps.R` (ADR 0119) already computes byte-identical function bodies:
it deparses each top-level `name <- function` in `R/`, groups the bodies that
match, and prints them. Under `--strict` it exited 1 on every group.

Nothing ran the script. Its own header says "It is a report, not part of
`dev/check.R`", and the gate never invoked it, so the class it measures was
outside the gate. The comment beside the check gives the reason the report
threshold was never exercised:

```r
message("identical bodies (delegation is legitimate; check each):")
```

A signal that is only printed cannot distinguish the two cases it names. The
audit run on this tree finds four groups, and every one is a delegation or a
registry pair that must carry two names:

| group | why two names exist |
|---|---|
| `capabilities.marker_engine` == `capabilities.genome_index` | one `engine$capabilities` reader for two engine classes |
| `marker_map_taqman` == `marker_map_dpcr` | both `probe_map_spec(marker)`; `R/marker_result_registry.R` names one per scheme |
| `marker_primers.marker_taqman` == `marker_primers.marker_dpcr` | both `as_primer_set(probe_primers(marker))`; same registry, one per scheme |
| `vec_restore.marker_criteria` == `vec_cast.marker_criteria.*` | the vctrs cast always goes through `new_marker_criteria()` |

So a gate that simply ran `--strict` would be red forever on legitimate code,
and a gate that kept printing would never fail on a copy. The class needed the
same shape the dead-code roster already uses (ADR 0165): a ledger of the
exceptions, and a gate that fails on anything not in it.

## Decision

`dev/deps-duplicates.yml` declares each identical-body group and the reason it
must carry more than one name. `dev/audit-deps.R --strict` compares the measured
groups with the ledger and fails in both directions:

- a measured group that no entry declares — a second copy of a rule;
- an entry whose group is gone — a stale declaration that would hide the next
  copy under the same names;
- an entry without a reason — a declaration nobody can re-check.

The comparison lives in a pure helper, `body_ledger_problems(groups, entries)`,
so the self-test covers it without a fixture tree: a declared pair passes, an
undeclared group fails, a stale entry fails, an entry without a reason fails
(the self-test now runs 8 rules).

`dev/check.R` step 2b3i runs `Rscript dev/audit-deps.R --strict` on every gate.
That step also carries the audit's three always-mistake classes — an unused
`Imports` entry, a duplicate name, an internal function nothing references —
which the script already failed on but no gate ever asked it. The `Suggests`
class stays a warning, so a package an external workflow needs does not block
CI; that is why the script is safe to run in the gate at all.

## Consequences

- A new copy of a rule is red at the next gate, not at the next reader.
- Registry and dispatch pairs are stated in one file with their reason, so the
  next reviewer sees why the names exist instead of re-deriving it.
- `docs/deps-audit.md` is no longer "a report, not a step of the gate"; it now
  documents the ledger and both directions of the check.
- Any future legitimate pair costs one entry plus one sentence of reason. That
  is the price of making the class visible, and it is the same price the
  dead-code roster charges.

## What this does not decide

- Whether a near-identical pair (below byte equality) is a copy. The scan is
  exact after whitespace normalisation on purpose: the one near pair found this
  shift (`marker_print_hrm()` / `marker_print_indel_size()`) is two print
  methods, and a similarity threshold would need a number nobody measured.
- Whether an identical body in `tests/` or `dev/` is a copy. The scan reads
  `R/`, because that is where a rule the package runs lives.
