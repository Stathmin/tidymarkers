# 0106 — An argument that is never read is not an API

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0011](0011-release-artefact-and-mcp-contract.md) (the
  exported surface is a contract with a checked row), [ADR 0004](0004-mcp-ci-and-cross-project-tooling.md)

## Context

`in_silico_pcr(f_primer, r_primer, genome, max_mismatch, BPPARAM, scheme,
pam)` documented `pam` as "optional PAM / protospacer-flanking site to check for
`\"crispr\"` … An exact case-insensitive match is the only tolerated state; a
mismatch is a hard loss of target". The body never mentions it:

```r
in_silico_pcr(f, r, genome, scheme = "cas12a", pam = "TTTA")
#> identical to the call without `pam`
```

The argument arrived in the Z5 scoring commit, where the PAM state belongs to
`specificity_verdict()` (which does read `pam` through `pam_state()`). The copy
on the product function stayed and was published in
`docs/user-api-surface.csv`, so the exported contract promised a filter that
did not run. A caller who passed a PAM got products with no PAM grading and no
warning.

This is the third shape of the same defect found on this shift: a value used
raw (ZV136, ZV137), a value accepted and replaced by a constant (ZV139), and a
value accepted and never read at all.

## Decision

Remove `pam` from `in_silico_pcr()` and from its documentation; the argument
is gone from the exported surface and from `docs/user-api-surface.csv`.

Passing it is now an error naming the argument (`unused argument (pam = …)`),
which is the honest answer: the product list cannot carry a PAM verdict. A
caller who has a PAM observation grades products with
`specificity_verdict(hits, scheme, genome, pam = …)`, where the value is read.

The same rule applies to a formal that is documented as reserved.
`marker_replay(…, tolerance = NULL)` carried "accepted; reserved for numeric
comparison of the markers": no line of the body read it, no caller passed it,
and the comparison it promised (`identical_na()` over scheme and verdict) is
exact, so a caller who set a tolerance would silently get the strict compare.
A reserved argument is a promise with no reader; it is removed the same way.

A value that is accepted and then dropped on the next frame is the same failure
with a shorter life. `assay_amplicons(BPPARAM = )` forwarded its backend to
`in_silico_pcr_pool()`, which had no `BPPARAM` formal, so every `SnowParam`
silently ran the pooled PCR serially. The pool now takes the backend and hands
it to `pcr_products_from_hits()`, where `bp_lapply()` splits by chromosome.

`...` is a formal of the same kind. Five exported functions declared it and
never forwarded or listed it — `plot_alignment()`, `marker_patent_export()`,
`marker_defensive_publication()`, `marker_plot()` and
`design_taqman_marker()` — and four documented it as "reserved for future
options". It swallowed every misspelled argument silently. It is removed from
all five; `...` stays only where the body forwards it, or where an S3 method
must accept the generic's arguments. `dev/check-formals.R` now enforces this for
every exported plain function: an unread `...` is a red gate, not a review note
(ZV146).

## Rejected alternatives

- **Implement PAM filtering in the product function.** The scan pairs primers
  and reports products; a PAM/PFS state is a property of the guide-vs-target
  comparison, and `specificity_verdict()` already owns its vocabulary
  (`pam_state()`, `requires_pam`). Duplicating it would create two places that
  decide what "PAM lost" means.
- **Keep the argument and warn when it is not `NULL`.** A warning still
  returns ungraded products, and the signature would keep advertising a
  capability the function does not have.
- **Keep it for source compatibility.** The compatibility is false: no caller
  can have depended on an argument with no effect, and a silent no-op in a
  specificity function is a wrong verdict waiting to be trusted.

## Consequences

- `in_silico_pcr()` has six formals; the exported-surface row and the user
  API table list six.
- The removal is a user-visible API change: `NEWS.md` names it under the
  in-development version.
- `specificity_verdict()` remains the only PAM/PFS entry point, and its tests
  are unchanged.
- `marker_replay()` has four formals; `tolerance` is gone from the exported
  surface and from the two API tables. A future tolerant compare needs a
  decision about what a tolerated difference is, not a silent formal.
- `in_silico_pcr_pool()` has six formals; `BPPARAM` reaches the chromosome
  split, and a backend object of the wrong class fails at `bplapply()` instead
  of being ignored.

## Verification

`Rscript dev/test.R '^specificity$'` — `pass 328 / fail 0 / error 0 / warn 0 /
skip 2` (log `dev/logs/test-filter-specificity-20261128-204328.log`). The new
test asserts `pam` is not a formal and that passing it raises `unused
argument`. `dev/check.R --quick --no-render` keeps the exported-surface check
green against the edited CSV. The replay test asserts `tolerance` is not a
formal either. `tests/testthat/test-api-formals.R` asserts the five exported
functions from this ADR have no `...`, and that a `bogus = 1` argument is now
an `unused argument` error on each.
