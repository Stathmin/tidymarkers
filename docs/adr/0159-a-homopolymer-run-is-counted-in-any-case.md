# 0159 — A homopolymer run is counted in any case, and nothing to count is unknown

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0122 (a lower-case sequence is the same sequence),
  ADR 0132 (an unknown frequency is answered, not crashed),
  ADR 0157 (a run is counted in any case and an unknown anchor is not zero),
  ADR 0158 (a lower-case primer is the same primer in the criterion table)

## Context

`longest_run()` (`R/marker_checks.R`) is the shared homopolymer primitive behind
the "longest homopolymer (bp)" row and the scheme checks. It was one line:

```r
max(nchar(stringr::str_extract_all(seq, "([ACGT])\\1*")[[1L]]))
```

Two inputs break it, and both answer a number that reads as a perfect score:

- `"acgtaaaa"` — the pattern is case-sensitive, so no run matches at all and the
  count is `-Inf`, not 4.
- `"NNNN"` or `""` — nothing to count, `max(integer(0))` is `-Inf` with the
  warning `no non-missing arguments to max; returning -Inf`.

`-Inf` passes every threshold the package compares it with (`observed < max_run`,
`< gate`), so the row becomes a silent `pass` instead of `unknown`. The warning
is the only signal, and callers that wrap the row in `suppressWarnings()` or read
the table with `withCallingHandlers()` never see it.

The generic table already folds case before calling the primitive (ZV212,
ADR 0158), so a package-built marker was unaffected. The scheme checks call the
primitive directly on the assay primers (`R/marker_checks.R`, the `run` memo), so
an imported marker with lower-case primers could reach the broken branch.

## Decision

```r
longest_run <- function(seq) {
  seq <- stringr::str_to_upper(seq)
  if (length(seq) != 1L || is.na(seq)) {
    return(NA_real_)
  }
  runs <- nchar(stringr::str_extract_all(seq, "([ACGT])\\1*")[[1L]])
  if (!length(runs)) {
    return(NA_real_)
  }
  as.numeric(max(runs))
}
```

The case fold follows ADR 0122; the `NA` answer follows ADR 0132 — the row says
`unknown`, which is never a pass. A sequence with no `ACGT` base at all (all
`N`, or empty) has no homopolymer to report; it is not a zero-run sequence.

## Consequences

- A lower-case primer is measured, not scored `-Inf`.
- An unreadable sequence is `unknown`, so the criterion no longer passes on a
  sequence the package cannot read.
- The warning `no non-missing arguments to max` disappears from this path; no
  caller relied on it (the test suite asserts the absence).
- The return type is now `double` (`4` reads as `4`), which keeps
  `vapply(seq, longest_run, numeric(1))` in `dev/single-score-baseline.R` valid.

## What this does not decide

- IUPAC letters other than `ACGT` are still not counted as runs: `R` is not a
  homopolymer of `A`. A degenerate base breaks the run, as before.
- `longest_run()` still takes one sequence; a vector argument answers `NA`
  rather than a vector. Callers keep using `vapply()`, which is how the package
  already reads them.
- The 3' run of a primer (`terminal_run()`, ADR 0157) is a different primitive
  with a different tolerance; this ADR does not touch it.
