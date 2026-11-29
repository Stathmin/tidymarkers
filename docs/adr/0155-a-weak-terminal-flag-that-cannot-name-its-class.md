# 0155. A weak-terminal flag that cannot name the class it tests

Status: accepted (defect recorded; the ranking is deliberately left unchanged)

Builds on [0154](0154-a-wobble-guard-is-defeated-by-the-test-it-feeds.md),
[0135](0135-an-unknown-base-in-the-anchor-window-is-not-a-match.md) and the
decision record `data-raw/proposed/arms_mismatch_position.decision.md`.

## Context

`design_as_primers()` marks each configuration with `weak_terminal`, and the
selection policy uses the flag to decide whether a `-2` mismatch may take the
fallback priority:

```r
cfgs$weak_terminal <- !is.na(cfgs$stab_at) & weak_pairs
```

with the class written as a set of pair strings:

```r
wobble <- c("G:T", "C:T", "T:T")
term_base <- substr(cfgs$ref_primer, nchar(cfgs$ref_primer), nchar(cfgs$ref_primer))
on <- rep(as.character(ref)[1L], nrow(cfgs))
term_pair <- vapply(seq_along(term_base), function(i) {
  paste(sort(c(term_base[[i]], on[[i]])), collapse = ":")
}, character(1))
```

`term_base` is the REF primer's 3' base, `on` is the REF allele.  The decision
record says the fallback belongs to the weak terminal class — "the package's own
index: T:G / T:C / T:T, i.e. Kwok's `minimal` class, plus the G:T / A:C wobble
`specificity_policy()` already flags" — so the set is meant to be four pairs.

## What the code can actually produce

Because the REF primer is built to match the REF allele, its 3' base is `ref`
on the plus strand and `complement(ref)` on the minus strand.  The pair is
therefore always made of REF with itself or its complement.  Exhaustive probe
over `ref` × `alt` (four bases each, `alt != ref`), `lengths = 20`, `stab_ats =
2L`, both strands:

| reachable `term_pair` |   |   |   |   |   |
|---|---|---|---|---|---|
| `A:A` `A:T` `C:C` `C:G` `G:G` `T:T` | | | | | |

and `weak_terminal` is `TRUE` only for `T:T` — for `ref = "T"`, whatever `alt`
is:

```
weak: T A T:T
weak: T C T:T
weak: T G T:T
reachable pairs: A:A A:T C:C C:G G:G T:T
```

Three of the four documented pairs (`G:T`, `C:T`, `A:C`) are strings this code
cannot form, so the documented wording of the rule and the implemented rule do
not describe the same set.  The flag is also invariant to `alt`: the terminal
mismatch it is meant to classify is REF against ALT, and `alt` never enters the
computation.

## Decision

Record the defect and keep the ranking unchanged for now.  The reason is not
that the current rule is right: the pair must be read as the primer's 3' base
against the ALT template's base, and that reading changes which configurations
take the fallback.  `ARMS_EXTRA_MISMATCH_POSITION` is a measured preference and
`weak_terminal` reorders but never deletes a row, so a wrong flag costs
discrimination at one site, not an assay.  Changing the reading needs a pair
orientation the sources do not settle: `marker_mismatch_severity()` documents a
`T` family that only reproduces when the primer base is complemented, so the
plus- and minus-strand reads of the same allele pair are not interchangeable.

The stale comment that claimed "the same four pairs `wobble_mismatch()`
classifies" is replaced by one that states the implemented set and points here.
The open work is ROADMAP `ZV208` with its required check.

## Consequences

- No verdict, threshold or ranking changes; no golden-set result moves.
- The flag stays conservative: an unnamed terminal class answers `FALSE`, which
  keeps the measured `-3` default (a `FALSE` flag never awards the fallback).
- `design_as_primers()` now documents the set it tests, so the next reader does
  not trust a comment that was never true.

## What this does not decide

Whether `weak_terminal` should use `marker_mismatch_severity()` (plus the
`wobble_mismatch()` wobble) with the strand-dependent orientation, or a single
strand-agnostic plus-strand pair as `assemble_kasp_assay()` already does at
`R/marker_assemble.R:292`.  Both readings are defensible; only one can be
implemented, and the choice needs the measured terminal class on both strands
before it is made (ROADMAP `ZV208`).
