# 0142. A lower-case oligo is the same oligo to the run screen

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV192
- Builds on: ADR 0122 (a lower-case sequence is the same sequence), ADR 0065
  (a base-pair rule is judged before the verdict)

## Context

`complementary_run()` (`R/marker_duplex.R`) is the base-pair rule behind the
multiplex screen: the longest stretch over which one oligo matches the reverse
complement of the other. It splits the caller's spelling of `a` into characters
and compares them literally with the characters of
`reverseComplement(DNAString(b))`. Biostrings answers the reverse complement in
**upper case** even when `b` was lower case, so a lower-case `a` never matched
anything. Measured before the fix:

```r
p  <- "ACGTACGTACGTACGTACGT"
rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(p)))
complementary_run(p, rc)            # 20
complementary_run(tolower(p), tolower(rc))  # 0
```

`duplex_selfcomp()` had the same defect twice: its `run` comes from
`complementary_run()`, and its 3'-fold test searched the upper-case
`reverseComplement(tail4)` inside the caller-spelled `substr(p, …)` with
`fixed = TRUE`, so a lower-case fold-back was not seen either. The pool report
inherits both, and the thermodynamic column did not: `dimer_thermo()` upper-cases
its input, so on the same lower-case pair the table read `run 0`, `pass TRUE`,
`dg -18.6` — the two halves of the report contradicted each other, and the
silent one was the verdict.

Measured before the fix (`primer_set_compatibility()` on `p` and its reverse
complement):

| input | `run` | `pass` |
|---|---|---|
| upper case | 20 | `FALSE` |
| lower case | 0 | `TRUE` |

The package already reads case as the same sequence everywhere else (ADR 0122):
readers upper-case, `gc_frac()` upper-cases, `check_oligo_seq()` returns the
upper-cased oligo. A primer pasted from a paper or a soft-masked FASTA is a
legitimate lower-case input, and it was the one input that made the screen
report a perfect dimer as clean.

## Decision

Both sides of the run comparison are judged in one case:

- `complementary_run()` upper-cases `a` and the reverse complement of `b`
  before splitting them into characters.
- `duplex_selfcomp()` upper-cases the primer before the 3'-fold search, so both
  halves of the self-complementarity rule read case the way the rest of the
  package does.

`toupper()` is the normalisation the package already applies at this boundary;
no new rule is introduced, and no input is refused for case alone (ADR 0122).

## Consequences

- The lower-case pair of `p` and its reverse complement now reports `run 20`
  and `pass FALSE`, the same row as the upper-case pair; `dg` is unchanged.
- Upper-case input is untouched: `toupper()` of an upper-case string is that
  string, so no measured design changes a run, a gate or a verdict.
- The cost is one `toupper()` over the oligo the function already splits, on a
  path that is already quadratic in the oligo length.
