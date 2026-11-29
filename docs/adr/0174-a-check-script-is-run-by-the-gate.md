# 0174 — A file named `check-` is run by the gate, or it is not a check

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (tenth), ZV235
- Builds on: ADR 0119 (the dependency audit reads parsed code), ADR 0165 (a
  helper no body names is removed or registered), ADR 0172 (a comment is not a
  call site), ADR 0173 (an identical body is a declared pair)

## Context

ADR 0173 closed one instance of a class: `dev/audit-deps.R` computed a rule,
printed the answer, and no gate ran it. The class is larger than that script.
`dev/check.R` is the gate, and the gate's own coverage was never measured:

```sh
ls dev/check-*.R | wc -l        # 18
grep -c '"dev/check-' dev/check.R
```

Eighteen scripts carry the name that promises a gate. Measured this shift, all
eighteen are reached: seventeen through a `system2()` step and
`dev/check-reporter.R` through `source()`. Nothing enforced that. A new
`dev/check-foo.R` could be added, reviewed, and never wired, and the gate would
stay green while the file's name claimed a rule it did not run. The same shape
was already found twice in this tree — a roster that nothing read (ADR 0165's
predecessor) and an audit that nothing ran (ADR 0173) — so the third instance
was a matter of measuring, not of luck.

The wider `dev/` tree has 71 scripts. Twelve of them appear in no other file at
all. Every one is a bench, a one-off measurement, a data-regeneration tool or
an interactive status reader (`dev/bench-near-pcr.R`, `dev/compare-thermo.R`,
`dev/fetch-rebase.R`, `dev/ci-status.R`, …). Being unreferenced is their design:
they answer a question once and are re-run by hand. A rule "every `dev/*.R` is
referenced" would therefore be red on arrival and teach the reader to ignore it.

Reading the file to measure that also showed the same file keeps two maps of its
own steps, and the two had drifted: the head listed `2e` twice (once for the MCP
contract, once for the exported surface), named a `3b` no banner carried, and
never mentioned the banners for the writer roster, the licence invariant or the
MCP contract (`2b2`, `2c`, `2d`). A reader following the head looked for a step
the body did not label, and a reader following the body found three banners the
head never named.

## Decision

`dev/check.R` step 2b3j reads its own file and fails when a `dev/check-*.R`
script (other than `check.R` itself) is not named in a quoted path — the form a
`system2()` call or a `source()` uses — on a line that is not a comment.

Comments are dropped before the search, because a comment is not a call site
(ADR 0172): the gate's own header lists every step as `(dev/check-casts.R)`,
and a scan that counted those would pass a script mentioned only in the list of
steps it was removed from.

The step carries a two-line self-test: a path inside a comment is not a run, a
quoted `source("dev/check-x.R")` is. A scanner that stopped matching therefore
fails where it used to pass.

The same step compares those two maps, because both come from the one file it
already reads. `map_problems(header_labels, banner_labels)` returns a repeated
head label, a head label with no banner, and a banner the head never names; the
step self-tests the helper on a matching pair and on each of the three faults,
then fails on any problem the measured pair produces. The head and the banners
now name the same 28 labels.

There is no ledger. Today no `dev/check-*.R` script is legitimately manual, so
an exemption file would be empty. A script that must stay manual is a script
whose name is wrong — it is an audit, a bench or a measurement — and the entry
list is added when the first real case appears, not before.

## Consequences

- A new check script is red at the next gate until a step runs it. The name
  `check-` now states an obligation the gate holds the author to.
- A step deleted from `dev/check.R` no longer leaves its script behind as a
  silent orphan.
- The rule stays cheap to satisfy: 18 files, one `grepl()` each, no package
  load and no subprocess.
- The measured answer is printed on every gate — `ok 18 check script(s) are run
  by this gate; 28 step(s) are named once in the head and once in a banner` — so
  a reader sees the size of the checked surface, not just a pass.
- A step added without a line in the head, or a line left behind after the step
  is removed, is red at the next gate. The map a reader skims stays true without
  a reader re-deriving it.

## What this does not decide

- Whether an unreferenced `dev/audit-*.R`, `dev/bench-*.R` or `dev/render-*.R`
  should be wired. The twelve unreferenced scripts measured this shift are
  one-off tools by design; the rule is scoped to the name that promises a gate.
- Whether the step a script is wired into actually fails on a problem. Step
  2b3j proves the script is reached, not that its exit code is checked — every
  step already reads `status` explicitly, and a self-test for that would have
  to run each script.
- Whether a check script outside `dev/` (a `tests/testthat/` helper, a workflow
  step in `.github/`) is reached. Those have their own runner.
