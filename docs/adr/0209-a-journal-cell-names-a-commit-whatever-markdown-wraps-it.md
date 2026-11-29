# ADR 0209 — A journal cell names a commit, whatever markdown wraps it

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV278
- Builds on: ADR 0012 (autonomy and self-repair), ADR 0184 (a journal time is
  an instant with an offset)

## Context

The repair journal is a markdown table, and `dev/metrics.R` reads one column of
it as a commit id:

```r
commits = vapply(cells[whole], function(x) trimws(x[[7L]]), character(1))
```

`dev/check-repair-row.R` then compares that string to the SHAs from `git log`
with `==`. The comparison is exact, so the cell has to be a bare SHA.

49 rows in `docs/plans/self-repair-log.md` write the commit as a code span —
`` `c74ef0b` ``, `` `c2938e1` ``, `` `9a13a8e` `` — which is the natural way to
write an id in a markdown table. At least one row writes a phrase (`в этом
коммите`) instead. For a ticked row the comparison sees `abc1234` with two
backticks attached, matches no commit, and the shift is reported unlogged even
though its row exists.

The failure is silent in the other direction too: `repair_stats()` publishes the
ticked string as `commits`, so any reader of the JSONL that joins on a SHA gets
no row for those 49.

The hour reader already answers the same shape of question: `log_time()`
accepts one spelling (an instant with `Z`) and treats everything else as
unknown, deliberately. A commit id is different: the wrapping characters are
markdown, not part of the name, so the name is recoverable and the reader should
recover it.

## Decision

One reader, beside `log_time()`, strips the markdown wrappers before the cell is
compared or published:

```r
log_commit <- function(x) {
  out <- trimws(x)
  out <- sub("^[`<]+", "", out)
  sub("[`>]+$", "", out)
}
```

`repair_stats()` passes its commit column through it once. Backticks and angle
brackets are the two wrappers the journal uses; anything else stays as written,
including a phrase, which then still matches no SHA and is reported.

## Consequences

- A row that writes `` `abc1234` `` names commit `abc1234` for both the gate and
  the metrics reader; the 49 historical rows become joinable.
- A row that writes a phrase is still not a commit; `check_repair_log()` names
  it as a problem rather than a match.
- A test writes the three shapes (ticks, angle brackets, bare) through the real
  `repair_stats()` so the normalisation is measured, not assumed.
- The stripping is deliberately narrow: no attempt to extract an id from prose.
  A cell that carries extra text is a journal defect, not a parsing problem.
