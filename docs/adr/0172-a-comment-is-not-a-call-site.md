# 0172 — A comment is not a call site

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (ninth), ZV233
- Builds on: ADR 0165 (a helper no body names is removed or registered), ADR 0160
  (a predicate no caller folds is registered), ADR 0171 (a gate that matches a
  spelling matches its whitespace)

## Context

`dev/check-dead.R` (ADR 0165) decides that a top-level helper is called when its
name appears on a line of `R/` other than its own definition. `mentions()` reads
the raw file lines:

```r
mentions <- function(name, lines) {
  pattern <- paste0("(^|[^A-Za-z0-9._])", gsub("[.]", "[.]", name), "([^A-Za-z0-9._]|$)")
  sum(grepl(pattern, lines))
}
```

A line of prose in a comment is therefore a caller. The gate's whole purpose is
to tell a rule the body runs from a copy that only its test names, and prose
cannot run anything:

```r
# `two_pass_schemes()` is decided here
pair_failure_dooms <- function(scheme) { ... }
```

The hole was not theoretical. Removing comments before counting names five
helpers that the gate had been passing, all of which no body names:

| helper | what it is | reached from |
|---|---|---|
| `two_pass_schemes()` | the partition of schemes that walk a genome-level second pass | its test only |
| `evaluation_evidence()` | the weakest evidence rung among passing checks | its test only |
| `crispr_seed_evidence()` | the measured seed-mismatch ratios, with a print method | its test only |
| `index_verify()` | re-hashes the shards against the manifest | its test only |
| `plot_hrm_amplicon()` | the HRM amplicon bar renderer | its test only |

The first one also shows why prose is a bad witness: ZV224 removed `two_pass()`
and kept `two_pass_schemes()` on the stated ground that "the designers read
`two_pass_schemes()` where they screen". Nothing reads it; the sentence above
`pair_failure_dooms()` is the only mention left in `R/`. The gate confirmed the
sentence instead of testing it, and the roster froze on the strength of a
comment.

## Decision

`dev/check-dead.R` removes comments before it counts mentions, in one pass that
keeps string literals:

```r
unused_names <- function(lines, exported = character()) {
  lines <- without_comments(lines)
  ...
}
```

- A `#` inside a string is text, not a comment: `sprintf("##synthesized_by=...")`
  in `R/marker_reprex.R` must not truncate the call after it.
- A quote inside a comment is prose (`# don't`), so the scan tracks quoting and
  commenting in the same pass instead of trimming at the first `#`.
- String literals still count as mentions, because `get("name")` is a call the
  tree does make; only comments are dropped.
- The self-test carries all three shapes: a helper named only in a comment is
  reported, a helper called after a string containing `#` is not, and the
  apostrophe in a comment does not swallow the rest of the file.

The five helpers the corrected scan found stay, registered in `dev/dead.yml`
with a reason each. None is drift: each is a documented law, a measured table or
a check a caller runs explicitly, and each has a test that asserts its values.
`two_pass_schemes()` is the exception in kind — it is the only statement of
which schemes take a genome-level second pass, so deleting it would delete the
partition rather than a copy of it.
