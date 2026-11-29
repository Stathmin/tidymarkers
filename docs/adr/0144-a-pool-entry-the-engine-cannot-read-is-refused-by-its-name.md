# 0144. A pool entry the engine cannot read is refused by its name

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV194
- Builds on: ADR 0143 (a pool entry that was not given is refused by its name),
  ADR 0141 (the empty pool keeps its columns)
- Corrects: the alphabet paragraph of ADR 0143

## Context

`primer_set_compatibility()` is the exported multiplex screen: one row per
unordered pair of the pool, a `run` count, a `dg` and a verdict.  ADR 0143
judged `NA` and blank entries by their pool name and then deliberately left the
alphabet to the engine:

> The alphabet is not judged here: `tube_compatibility()` maps modified probe
> marks to `N` before the screen and the run comparison already treats an
> unmatched character as non-complementary, so a probe mark is not a missing
> oligo.

The second half of that sentence is false for characters *outside* the engine's
alphabet.  `complementary_run()` reaches
`Biostrings::reverseComplement(Biostrings::DNAString(b))`, and `DNAString()`
rejects such a character before any comparison happens.  Measured on
`2435f65f`, entry `B` of a two-entry pool:

```r
primer_set_compatibility(c(A = "ACGTACGTACGTACGT", B = "123"))
#> Error in `purrr::map2_int()`:
#> ℹ In index: 2.
#> Caused by error in `h()`:
#> ! ... in selecting a method for function 'reverseComplement':
#>   key 49 (char '1') not in lookup table

primer_set_compatibility(c(A = "ACGTACGTACGTACGT", B = "ACGTU"))
#> ... key 85 (char 'U') not in lookup table

primer_set_compatibility(c(A = "ACGTACGTACGTACGT", B = "ACGT ACGT"))
#> ... key 32 (char ' ') not in lookup table
```

An unnamed pool fails the same way and the entry is then called `p2`, so the
only name in the message is the purrr index, not the pool name.  The alphabet
the engine does read was measured character by character
(`reverseComplement(DNAString("ACGT<char>ACGT"))`): the twelve IUPAC DNA letters
in either case (`ABCDGHKMNRSTVWY`), plus the three non-letter marks `+`, `-`,
`.`; every digit, space, `U`, and the remaining letters and punctuation are
rejected.

The same pool through `tube_compatibility()` does not fail: it maps every
non-`ACGTN` mark to `N` first (`R/marker_pool.R:116`), as documented.  So a
labelled or modified oligo screens fine through the tube path and dies through
the exported one, which is the ADR 0143 family again - the entry is judged
late, by the engine, and without a name.

## Decision

After the empty-pool return, after `unlist()`, after the `NA`/blank refusal of
ADR 0143, and before the pairwise loop, every pool entry is put through the
constructor the screen itself uses (`Biostrings::DNAString()`).

- An entry the constructor rejects is refused by its pool name, quoting the
  entry: `` `primers` has no DNA oligo for `B`: `ACGTU` is not one.``
- The alphabet is **not** re-declared in this package.  The engine's own
  constructor is the rule, so a future engine alphabet (a new IUPAC code, a new
  mark) is admitted without a second table to keep in sync - the mistake ADR
  0143 made was assuming, not checking.
- `tube_compatibility()` keeps mapping modified marks to `N` before it calls the
  screen; its documented tolerance is unchanged, because by then the pool holds
  only `ACGTN`.

## Consequences

- A digit, `U`, a space or a label prefix in a pool entry aborts with the entry's
  name instead of a Biostrings lookup error naming neither the function nor the
  entry.
- Every entry the engine could read before is still read, with the same rows:
  IUPAC ambiguity codes, lower case, and the `+` / `-` / `.` marks all reach the
  screen unchanged (asserted in `tests/testthat/test-pool.R`).
- Production callers are unaffected: the LAMP and tube paths sanitise to
  `ACGTN` before the call, and `marker_lax` passes designed oligos.
- The cost is one `DNAString()` construction per entry, before the quadratic
  pairwise screen that already constructs them.
- `dg` was already `NA` for these pools (the thermo engine fails on the same
  characters and the screen caught it), so no verdict moves: a pool that used to
  error now names its bad entry.
