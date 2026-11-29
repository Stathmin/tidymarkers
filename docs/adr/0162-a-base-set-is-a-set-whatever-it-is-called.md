# 0162 — A base set is a set whatever it is called, and an allele is folded before it becomes a primer base

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV217 (gate) and ZV218 (defect it found)
- Builds on: ADR 0161 (the base predicates are a checked roster),
  ADR 0160 (a drawn base is read in the case it was written in)

## Context

`dev/check-case.R` read only the literal in the call: `x %in% c("A", "C", "G",
"T")` and `match(x, c(...))` were hits, while

```r
BASES <- c("A", "C", "G", "T")     # R/marker_qc.R
match(c(p[idx], t[idx]), BASES)    # R/marker_rpa.R
setdiff(BASES, base)               # R/marker_design.R
```

was not (`ROADMAP` ZV217). The scan also ignored `setdiff()`/`union()`/
`intersect()`, where a base is compared against a set like in any other
predicate.

The gate now resolves a bare name to the set it was assigned, per body and at
package level, and names the three set operations. The first run over `R/`
flagged three functions. One was a false alarm by construction: in
`design_as_primers()`'s `mismatch_bases()` the base is read with
`Biostrings::subseq()` from a `DNAString`, and a `DNAString` is upper-case by
construction (measured: `DNAString("acgt")` answers `ACGT`).

The other two were the same defect. `lamp_geometry()` judges the 3' clamp of the
inner primers:

```r
last_base <- function(p) substr(p, nchar(p), nchar(p))
clamps <- c(FIP = last_base(fip$primer), BIP = last_base(bip$primer))
if (folds[[nm]] || !clamps[[nm]] %in% LAMP_3P_CLAMP) return(FALSE)
```

and `design_lamp_marker()` writes the caller's ALT into FIP's 3' terminus:

```r
alt_base = if (nchar(snp$alt[1L]) == 1L) snp$alt[1L] else NULL
```

so a target spelled in lower case gets a lower-case clamp, and the set is
reported unstable. Measured on the committed fixture (`example_region.fa`,
target `Chr4:2844 T>C`):

| target | `fip_3p_stability` | report |
|---|---|---|
| `T` / `C` | passes | `BIP 3' end is unstable: terminal base T is not G/C` |
| `t` / `c` | **fails** | the BIP line **and** `FIP 3' end is unstable: terminal base c is not G/C` |

Probe level, the same oligo in two spellings: `fip_3p_stability` is `TRUE` with
`…G` and `FALSE` with `…g`.

The ALT is read in four places: it is written into FIP (`lamp_fip(alt_base=)`),
compared with FIP's terminus (`lamp_variant_gate()`), used to rebuild the REF
counterpart (`lamp_paired_set()`), and judged as a clamp (`lamp_geometry()`).
Folding each comparison would leave the product itself mixed-case; the spelling
enters once, at the designer's door.

The same question was then asked of every builder that pastes an allele into an
oligo. `make_as_primer()` builds the AS primer from a plain string:

```r
p <- paste0(substr(seg, 1L, IRanges::start(blk) - 1L), allele, ...)
if (!identical(strand, "+")) p <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(p)))
```

so on `"+"` the caller's spelling reached the primer, while `"-"` answered upper
through `reverseComplement()`. Measured through `design_as_primers()` on the
committed fixture (`T`/`c`, lengths 18:20): **21 of 42 ALT primers carried a
lower-case base**, and the REF primers (built from an upper `ref`) none. The
builder folds the allele it pastes:

```r
# make_as_primer()
allele <- toupper(as.character(allele))
```

## Decision

Fold the target's alleles once, at the entry of the designer, before an allele
becomes a primer base or a comparison:

```r
# design_lamp_marker()
snp$ref <- toupper(as.character(snp$ref))
snp$alt <- toupper(as.character(snp$alt))
```

The value is an allele from a public `snp` row, so this is a spelling fold, not
a re-interpretation: nothing is normalised to `N`, and no other column moves.
The returned `marker_lamp$snp` therefore reports the allele the design actually
used.

The gate keeps the roster checked rather than remembered:

- a `%in%`/`match()`/`setequal()` table may be a literal `c()` or a name
  assigned that set in the same body or at package level;
- `setdiff()`, `union()` and `intersect()` are predicates when either side is
  such a set (the set may be the first argument);
- a name assigned something that is not a base set is not a set — the
  self-test pins `y <- c("foo"); x %in% y` as silent.

The two `lamp_geometry()` closures and `design_as_primers()/mismatch_bases()`
are registered in `dev/case.yml` with the value that guarantees the upper case:
the primers are built from a `DNAString` template with a folded ALT, and the
`mismatch_bases()` key is read from a `DNAString`.

## Consequences

- A lower-case target designs the same LAMP set as its upper-case twin: the same
  primers, the same geometry checks, and no "not G/C" warning for a base that is
  a G/C. `test-lamp.R` pins it; the old bodies give 4 failures, the fix gives 0
  (`pass 467 / fail 4` vs `pass 471 / fail 0`).
- Every allele-specific primer is written upper-case by the builder, so an ARMS,
  CAPS, castPCR or KASP primer built from a lower-case allele is the same oligo
  as its upper-case twin. `test-as-primer.R` pins both strands and a
  substitution block; the old builder gives 3 failures, the fix 0 (`55 / 3` vs
  `58 / 0`).
- The sweep of the 17 designers that take `(genome, snp)` on the committed
  fixture: 8 answer identically, and the other 9 differ only in the label that
  spells the caller's alleles back (`T>C` vs `t>c`, `detects ALT C` vs
  `detects ALT c`) — the display keeps the caller's spelling, per ADR 0160. No
  verdict moved.
- A base set written once as `BASES` and used ten times is now a gate hit at
  every call site; a new one is red on the next run, not a review finding.
- No verdict moves on an upper-case input: the designer folds what was already
  upper, and every comparison sees the same string it saw before.
- The ledger now names three more guarantees by value; a stale one fails when
  its predicate disappears.

## What this does not decide

- Other designers take `snp$alt` raw from the same public row
  (`marker_taqman.R`, `marker_crispr.R`, `marker_haplotypes.R`,
  `marker_specificity_pcr.R`), and `marker_site_class()` /
  `hrm_resolvability()` classify a pair by its two strings. The 17-designer
  sweep measured no verdict difference on the fixture, and the two classifiers
  answer the same for `t/c` as for `T/C` (`biallelic` / `disc = TRUE`, and
  `bimorphism = C/T, status = resolvable`), so none is folded here.
- `seed_ball()` enumerates `c("A", "C", "G", "T")` into a local variable and
  builds strings with it rather than testing a base against it. It is outside
  the predicate class, and a lower-case seed still yields upper-case neighbours
  — a spelling question for the caller, not a verdict.
