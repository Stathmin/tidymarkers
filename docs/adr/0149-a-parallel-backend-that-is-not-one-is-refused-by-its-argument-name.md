# 0149. A parallel backend that is not one is refused by its argument name

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV200
- Builds on: ADR 0137 (a file that names no record is refused) — same principle
  for an argument: the error names the input that is wrong

## Context

Ten exported entry points take `BPPARAM`, an optional `BiocParallel` backend:
`in_silico_pcr()`, `marker_scan()`, `design_crispr_guides()`, `marker_batch()`,
`dimer_thermo()`, `marker_specificity()` and the helpers around them.  Each one
treats `NULL` as "run in this process" and hands anything else to
`bp_lapply()`, which calls `BiocParallel::bplapply()`.  Nothing checked that the
value was a backend.  Measured on `b3f14884`:

```r
dimer_thermo(c(a = "ACGTACGTAC"), BPPARAM = "SerialParam")
#> Error: unable to find an inherited method for function 'bplapply' for
#> signature 'X = "list", BPPARAM = "character"'
```

The message comes from S4 dispatch inside another package.  It names neither the
function the caller called nor the argument that is wrong, and the same text
appears whether the caller passed a string, an empty list or a data frame.  A
typo in `BPPARAM =` is the likely cause, and the message sends the reader to
`bplapply`'s signature instead of to `BPPARAM`.

The package already uses this shape for its own inputs: a wrong
`chunksize` is `` `chunksize` must be a positive integer.``, and a wrong pool
entry is refused by its name (ADR 0143, 0144).  A wrong backend was the one
argument of `bp_lapply()`'s contract that spoke in another package's voice.

## Decision

`bp_lapply()` judges `BPPARAM` before it calls BiocParallel:

- `NULL` keeps its meaning (the caller has chosen the serial path; `bp_lapply()`
  is not called with it on the public paths, but the branch is preserved);
- one `BiocParallelParam`, or a non-empty list of them (BiocParallel's nested
  backends), is accepted unchanged;
- anything else aborts with
  `` `BPPARAM` is not a `BiocParallel` backend: it is <character>.`` and the
  hint to pass `SerialParam()`, a registered backend or `NULL`.

The check lives in one internal predicate, `is_bpparam()`, beside
`serial_backend()`, so every entry point that funnels through `bp_lapply()`
gets the same message without ten guards.

## Consequences

- A wrong `BPPARAM` fails at the argument, naming it and its class, before any
  work is split; the caller does not have to read `bplapply`'s dispatch error.
- The accepted set is exactly what `bplapply()` accepts, including a nested list;
  a list of one backend still runs.
- No working call changes: a real backend is passed through untouched, and the
  cost is one `methods::is()` per `bp_lapply()` call.
- The ZV141 test that pinned the failure inside `bplapply()` now asserts the
  refusal in `bp_lapply()`: the guarantee it protects (a backend the run cannot
  use is not silently dropped) is unchanged, and the refusal comes earlier.
