# 0155. A weak-terminal flag that cannot name the class it tests

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV208
- Builds on: ADR 0154 (a wobble guard is defeated by the test it feeds), ADR
  0135 (an unknown base in the anchor window is not a match), and the decision
  record `data-raw/proposed/arms_mismatch_position.decision.md`.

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

Read the pair physically.  A primer's terminal class is the base it faces on
the template it is meant to discriminate against:

| strand | primer 3' base | ALT template base | class of (`ref` = A, `alt` = G) |
| ------ | -------------- | ----------------- | ------------------------------- |
| `+` | `ref` | `complement(alt)` | A over C — the wobble |
| `-` | `complement(ref)` | `alt` | T over G — `minimal` |

`marker_mismatch_severity()` documents its table as PRIMER BASE : TEMPLATE BASE
and does not complement either argument, so passing it the physical bases is
the one reading that does not need a strand convention.  The wobble is
`{G, T}` / `{A, C}` on the same pair, which is what `wobble_mismatch()` calls
with the primer's plus-strand allele.  The flag is granted when any ALT's
terminal class is weak, because one physical REF primer has to bind them all;
`minimal` is Kwok's weak class, and an unpublished pair (`C:C`, `G:G`, `A:A`)
stays `FALSE`, keeping the measured `-3` default.

This resolves the open question ADR 0154 left: the orientation is not a
strand-agnostic plus-strand pair (that is the reading that made the documented
pairs unreachable), it is the physical duplex.

## Consequences

- Every documented weak pair is reachable and the flag moves with `alt`, which
  the old pair could not express: `ref = A, alt = G` is weak on both strands,
  `ref = A, alt = C` only on the minus strand.
- The flag changes which configurations take the `-2` fallback, so the ranking
  can move.  Nothing is deleted: the pool and the `-3` default are unchanged,
  and `dev/test.R "arms|design|scenario|select"` passes 698 / 0.
- No golden-set verdict moves (the flag orders configurations; it is not a
  specificity verdict).
- The stale comment that claimed "the same four pairs `wobble_mismatch()`
  classifies" is gone; the code states the physical pair it reads.
