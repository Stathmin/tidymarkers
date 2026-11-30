# ADR 0201 — A tolerated exception is a roster and is checked in both directions

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0172, ADR 0191, ADR 0196, ZV253, ZV261, ZV262, ZV270

## Context

`dev/check-examples-noengine.R` runs every `man/*.Rd` example with
OligoArrayAux taken off `PATH`, because the macOS CI leg installs BLAST+ only
and an example that reaches the engine fails there (ADR 0196, ZV261). Six
examples are allowed to reach the engine because their one documented call
tolerates its absence (it warns once and answers `NA`); they live in a
hand-written `tolerated` vector named by ZV262 as the place the decision is
parked.

The loop read that vector one way only. A name was consulted when an example
did reach the engine:

```r
if (nm %in% tolerated) {
  tolerated_hits <- c(tolerated_hits, nm)
} else {
  fails <- c(fails, ...)
}
```

A tolerated name that stopped reaching the engine was never looked at. Three
ways that happens, none of them loud: the example was fixed to run without the
engine (the desired ZV262 outcome), the Rd file was renamed or removed, or the
`tolerated` entry was itself misspelled. In every case the gate stayed green
and the closing line counted `length(tolerated_hits)` — a number that can only
fall, never be questioned, while the vector it comes from can only grow.

That is the defect ADR 0191 named for the `dev/` rosters ("an entry must still
have a site") and ZV253 named for the hand-rolled registry. A tolerated
exception is a roster too: each entry is a claim that the example reaches the
engine *today*, and a claim that has stopped being true is what lets the
exception outlive its reason.

## Decision

1. The staleness test is a pure function with a self-test that runs on every
   gate run:

   ```r
   stale_tolerated <- function(tolerated, hit) setdiff(tolerated, hit)
   ```

   The self-test covers a stale entry, an empty roster and an empty run, so
   the direction cannot be lost in a later edit.
2. A stale entry is a **failure**, reported by name and with the repair:
   ``"<name>: tolerated but no longer reaches the engine (drop it from
   `tolerated`)"``. It is not a warning: the closing count would otherwise
   keep asserting an exception nobody uses.
3. The failure keeps ZV262's decision with the operator. Dropping a name is
   the mechanical consequence of an engine-free example landing; choosing that
   example is a different question, and this ADR does not answer it.

## Consequences

- The live answer does not move. All six still reach the engine today:

  ```text
  $ Rscript dev/check-examples-noengine.R
    ok   all 212 examples run without OligoArrayAux (6 reached it and answered NA:
    assemble_primer_assay, design_lamp_marker, design_rpa_marker,
    design_snapshot_marker, marker_tubes, primer_set_compatibility)
  ```

- The gate can now be shown to fail for the right reason. Negative control: a
  copy of the script with the bogus name `marker_core` appended to `tolerated`
  exits 1 and names it:

  ```text
  marker_core: tolerated but no longer reaches the engine (drop it from `tolerated`)
  ```

  Before this change the same copy was green and printed `(6 reached it ...)`
  with the extra name silently ignored.
- The closing line can no longer over-count: `tolerated_hits` is bounded by the
  examples that actually warned, and every tolerated name is either hit or
  named in the failure.
- Cost: one `setdiff` over six strings per run. The script's runtime is
  unchanged.
- The rule for the next exception list in `dev/`: an allow-list is read twice,
  once for members that fire and once for members that no longer do, and the
  second read fails. A list that is only read on the way in is a permission
  slip, not a roster.
