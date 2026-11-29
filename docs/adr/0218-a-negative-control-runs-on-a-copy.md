# ADR 0218 — A negative control runs on a copy, and the fix is read back from HEAD

- Status: accepted
- Date: 2026-11-30
- Related: ADR 0001, ADR 0173, ADR 0217, ZV286, ZV287

## Context

ADR 0217 replaced the `message("skip (yaml not installed)"); quit(status = 0L)`
guard in ten ledger gates with `stop()`. Its proof was a negative control: plant
a skip line in `dev/check-rng.R`, watch the new step fail, then revert it.

The revert used `git checkout dev/check-rng.R`, which restores the file to
`HEAD` — and `HEAD` was still the *unfixed* file, because the fix had not been
committed yet. The checkout therefore removed both the planted probe and the
repair. The commit that followed (`63b80bf3`) named nine gates instead of ten,
and `dev/check-rng.R` still opened with the skip it was supposed to lose. The
claim in the commit message and in ADR 0217 was false in the tree it landed on.

It was found by the guard that same commit added: `dev/check.R`'s "gate script
ledger" step refuses any `dev/check-*.R` carrying `message("skip`. The next run
of the gate turned red with

```
a gate skips instead of failing: check-rng.R
```

on the tree that had just been called green. The guard worked; the proof of the
fix did not.

## Decision

A negative control never edits the file it is proving.

1. Plant the defect in a copy. A probe directory (`/tmp/opencode/probe-*`) with
   the old script, the new script and a synthetic subject is the default, as
   ZV283–ZV285 did.
2. When the probe must run inside the real gate, commit the fix first, then plant
   the defect in a second edit and revert it with a reverse edit, not a
   checkout. Never `git checkout <path>` a file whose current state you intend to
   keep.
3. Read the fix back from `HEAD`, not from the working tree: `git show HEAD:<path>`
   carries what the commit landed. The commit's own stat is the second check — a
   claim that names ten files must show ten files.

## Consequences

- A fix commit is judged by its content in `HEAD`, and a claim's file list is
  checked against the commit stat before the message is written.
- `git checkout <path>` is only for discarding an edit on purpose; a revert of a
  probe is written as the inverse edit.
- The ledger step states the invariant for every gate, so a dropped repair is
  red on the next run, not silent: this shift's own regression was caught that
  way.
- The repair itself is one edit in `dev/check-rng.R` plus a rule that a `stop()`
  in one of the ten gates is verified by the gate, so a second regression cannot
  pass the same way.
