# 0165 — A helper no body names is removed or registered

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV224
- Builds on: ADR 0106 (an argument no body reads is removed), ADR 0153 (an
  empty answer keeps its columns), ADR 0160 (a predicate no caller folds is
  registered)

## Context

The tree had no dead-code check. Every roster in `dev/` asks a question about
code that runs — a missing value is justified, an empty answer keeps its
schema, a base predicate folds case, an R idiom is re-measured — and none asks
whether the function is called at all. A helper that only its own test names
reads like internal API and is not: it is a second copy of a rule the body
already states, free to drift from it.

On 2026-11-29 a textual scan of `R/` (a top-level `name <- function`
definition whose name appears on no other line, and which no anchored
regex-prefix discovery reaches) found five such helpers:

| helper | what it was | measured |
|---|---|---|
| `two_pass()` | a predicate over `two_pass_schemes()` | declared for tests only; the designers screen on `two_pass_schemes()` directly |
| `failure_columns()` | the failure-registry column vector | duplicated `failure_empty()`, which builds the same schema |
| `poisson_lambda()` | the inverse dPCR counting law | documented law, no stage converts a negative count yet |
| `rpa_anchor_weights()` | the anchor-penalty table | test oracle against `inst/extdata/rpa_mismatch_terminal.csv` |
| `rpa_anchor_score()` | the measured 3'-anchor penalty | ZV185: no production caller until the operator places the row |

Two of the five were drift, not API. `two_pass()` restated a membership test
that `two_pass_schemes()` already answers at every design site, and its test
asserted the copy. `failure_columns()` restated the schema `failure_empty()`
constructs. Both were removed in the same commit; their tests now assert the
function the package calls.

## Decision

A top-level helper no body names is removed, or registered with a reason.

- `dev/check-dead.R` scans `R/` and, like the other rosters, has a built-in
  self-test (`top`, `orphan`, `registry` and an exported-name case) so a scan
  that stopped matching is caught on the same run.
- `dev/dead.yml` carries the three entries that must stay: a documented law kept
  for a reader, and two test oracles whose values a test asserts. A reason is
  required, and an entry that gains a caller fails as stale.
- Three name classes are skipped because the language or a registry names them,
  not because they are exempt: an exported name (NAMESPACE `export()`), a name
  containing `.` (S3/vctrs dispatch), and a name matched by an anchored
  plain-name regex literal in `R/` (a prefix registry, e.g. `"^scheme_def_"`).
- The gate runs as step 2b3h of `dev/check.R`, which fails when an uncalled
  helper is undeclared, a registered helper now has a caller, a registered name
  is exported or dotted, or an entry has no reason.

`two_pass()` and `failure_columns()` are removed; `two_pass_schemes()` and
`failure_empty()` stay and are what the tests name.

## Consequences

- A function reached only from its own test is a hit. Tests are not a caller:
  a test that asserts a helper which nothing else calls asserts a copy of the
  rule, so the copy is what the test would keep alive.
- The scan is textual over `R/`. A helper invoked through `do.call()`/`get()`
  from a string that is not a literal or a `paste0()` of literals is outside it;
  a discovery registry is covered only when its pattern is an anchored literal
  prefix, which is how the tree writes them.
- The three entries are visible debt with a reason attached. `rpa_anchor_score()`
  is the one that will leave the ledger when ZV185's placement decision lands:
  it is registered because a decision needs the measured rule, not because the
  rule is used now.

## What this does not decide

- It does not judge a helper's quality, only whether anything names it.
- It does not cover arguments, constants or data files named once; ADR 0106's
  argument rule and the artefact hashes own those.
- It does not decide where a test-only oracle belongs. It only requires that a
  helper kept for a test says so in `dev/dead.yml`.
