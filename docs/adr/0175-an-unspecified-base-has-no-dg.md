# 0175 — An unspecified base has no dG

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (eleventh), ZV236
- Builds on: ADR 0098/0099 (an impossible engine input is refused or answered
  `NA`, not read as a physical value), ADR 0135 (an unknown base in the RPA
  anchor is `NA`, not a match)

## Context

`oligo_dg()` is the UNAFold (OligoArrayAux) adapter at the `dg` seam: duplex
dG when `seq2` is given, hairpin folding when it is not. Its own validator,
`check_oligo_seq()`, accepts exactly `A`, `C`, `G`, `T` and `N`, and the
documentation says so. `N` is the unspecified base: a DNA molecule with an `N`
is one of four sequences, not a fifth base.

UNAFold's `hybrid-min` / `hybrid-ss-min` do not model an unspecified base. They
accept the character, treat it as a mismatch and still print a number. Measured
at `7ef23636` with the project build (R 4.6.1, OligoArrayAux from `.tools/`):

| call | dG (kcal/mol) |
|---|---|
| `oligo_dg("ACGTACGTACG")` — A at position 5 | -0.815 |
| `oligo_dg("ACGTCCGTACG")` — C | -0.715 |
| `oligo_dg("ACGTGCGTACG")` — G | -0.715 |
| `oligo_dg("ACGTTCGTACG")` — T | -0.515 |
| `oligo_dg("ACGTNCGTACG")` — N | **-0.215** |
| `oligo_dg("NNNNNNNNNNN")` | **0** |
| `oligo_dg("NCGTACGTACGTACGTACG")` | -4.288 (the all-ACGT 20-mer: -5.336) |

Every real base at the `N` position is at least 0.3 kcal/mol more stable than
the value reported for `N`, and a fully unknown oligo reports `0` — UNAFold's
"no foldable structure" answer. So the unknown sequence is not merely
imprecise; it is reported as the *best* fold a sequence can have.

That value reaches the gates. `dimer_thermo()` on a pair where the first
primer carries one `N` reported `p1/p1 = -15.9`, `p1/p2 = -17.7`,
`p2/p2 = -18.6`: the degenerate primer looks safer than the measured one on
both axes. `KASP_LIMITS$homodimer_dg` is `-9` and the check is
`observed >= limits$homodimer_dg`, so `0` passes with the largest possible
margin. A user-supplied degenerate primer (IUPAC input is a supported search
alphabet, and a fixed primer may carry `N`) therefore bought a free pass on the
structure gate.

Two siblings in the same seam already disagreed with this:

- `primer_tm("ACGTNACGTAC")` refuses: ``Oligo 1 has `N`; the Tm alphabet is A,
  C, G, T, I.``
- `internal_duplex_dg("ACGTNCGTACGTACGTACGT", ...)` and
  `internal_hairpin_dg("ACGTNCGTACGTACGTACGT")` answer `NA`: the
  nearest-neighbour table has no entry for `N` and the sum propagates the
  missing value.

So the two dG engines answered the same input differently, and the answer that
travelled into the gates was the fabricated one.

`gc_frac()` is *not* this defect and keeps its answer (`gc_frac("NNNN")` is
`0`): `N` is a real position in a string and it is not a G or C, so the count
is a count, not a claim about an unknown. A GC fraction is computed from what
the string says; a dG is computed from what the molecule is.

## Decision

`oligo_dg()` returns `NA_real_` when either oligo contains `N`, before the
engine is looked up, and warns once per session that an `N` has no dG. The
documentation of `seq1`/`seq2` and of the return value says so.

`NA` rather than a refusal, because that is this seam's existing vocabulary for
"no answer": a missing OligoArrayAux, a failed run, an unparsable result and
`na = 0` all return `NA_real_`, and the dG seam is consumed per pair by
`oligo_dg_vec()`, `dimer_thermo()`, `duplex_dg_thermo()` and
`hairpin_dg_thermo()`. A refusal would turn one degenerate oligo in a panel
into a failed design; `NA` turns its structure checks into `unknown`, which is
what the gates already do with a non-finite dG.

`primer_tm()` keeps its refusal: its contract is one number against a named
alphabet (`A`, `C`, `G`, `T`, `I`) and it has no documented `NA` return to
carry an unmodelled input.

## Consequences

- Both dG engines give the same answer for the same alphabet: `N` is `NA`.
- A degenerate or unknown-base primer no longer passes a dimer/hairpin gate on
  the strength of the best possible fold; with only unknown dGs the criterion
  reads `unknown`, and with measured ones the finite values are judged as
  before.
- `tests/testthat/test-oligo-dg.R` pins the three cases (all-`N`, an `N` in
  the duplex, an `N` in `seq2`) and the sibling engine's `NA`, so a future
  adapter that starts answering a number for `N` fails there.
- No installed design changes its verdict: the designers emit `ACGT` from the
  genome, and a degenerate genome base was already unfit to design on. The
  change is reachable through the public `oligo_dg()` and through fixed
  primers that carry `N`.

## References

- `R/marker_core.R` — `oligo_dg()`, `check_oligo_seq()`
- `R/marker_dg_internal.R` — `internal_duplex_dg()`, `internal_hairpin_dg()`
- `R/marker_thermo.R` — `primer_tm()`, `oligo_dg_vec()`
- `R/marker_qc.R`, `R/marker_thermo.R` — `dimer_thermo()`,
  `duplex_dg_thermo()`, `hairpin_dg_thermo()`
