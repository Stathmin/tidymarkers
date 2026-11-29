# 0154. A wobble guard is defeated by the test it feeds

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV207
- Builds on: ADR 0135 (an unknown base in the anchor window is unknown, not a
  match), ADR 0082 (a guard covers the cast it names)

## Context

`wobble_mismatch()` (`R/marker_qc.R`) is an exported classifier of a 3'-terminal
allele pair. It answers the question "is this pair the weak G:T / A:C wobble?" —
a soft ranking index for KASP design (the pair a deliberate extra mismatch is
meant to rescue), never a pass/fail gate.

The function already carries a guard for an unnamed allele:

```r
pair <- mapply(function(a, b) {
  if (is.na(a) || is.na(b)) {
    return(NA_character_)
  }
  ...
}, toupper(on_allele), faced, USE.NAMES = FALSE)
pair %in% c("GT", "AC")
```

The guard returns `NA_character_`, and the next line feeds that `NA` to `%in%`,
which answers `FALSE` for an `NA` needle. The guard is therefore defeated by the
test it feeds: an allele pair that was never named is reported as a measured
"this is not the wobble pair".

The same blindness covers every other spelling that is not a single A/C/G/T
base.`R` is a valid `DNAStringSet` (IUPAC), so `complement()` accepts it; the
pair is then built (`"RA"`), and `%in% c("GT", "AC")` answers `FALSE`.
`DNAStringSet("")` is a zero-width string, `DNAStringSet("ACGT")` is a
multi-base string, and both also answer `FALSE`.

Measured on `283fb806`:

| call | `wobble_mismatch()` | `marker_mismatch_severity()` |
| --- | --- | --- |
| `("A", "G")` | `TRUE` | `"severe"` |
| `("G", "A")` | `TRUE` | `"severe"` |
| `("G", "T")` | `FALSE` | `NA` |
| `(NA, "A")` | `FALSE` | `NA` |
| `("N", "A")` | `FALSE` | `NA` |
| `("R", "A")` | `FALSE` | `NA` |
| `("", "A")` | `FALSE` | `NA` |
| `("ACGT", "A")` | `FALSE` | `NA` |
| `(c("A","C"), c("G","T"))` | `TRUE, TRUE` | `NA, "minimal"` |

The two exported classifiers of the same pair disagree only on the unknown
input, which is exactly where a reader cannot check them against each other. A
caller that binds a single-pair answer with a batch answer sees `NA` next to
`FALSE` and has to decide which one means "not measured". The `marker_select.R`
reading already handles the honest answer: `gate_wobble = is.na(.data$wobble) |
!.data$wobble` passes an unknown pair, and `m_wobble = -as.numeric(.data$wobble)`
ranks it as unknown. So the defect is in the classifier, not in its consumers.

This is the same family ZV184/ADR 0135 closed for `rpa_anchor_score()`: a
reduction removed the member the input did not name and the remainder was
reported as the whole set. Here the reduction is `%in%` on an `NA` needle, and
the word it earns is `FALSE` — a claim about a pair that does not exist.

## Decision

`wobble_mismatch()` judges both alleles before it complements and pairs them. An
allele that is not exactly one base of `A`, `C`, `G`, `T` (after `toupper()`) is
unknown, and every pair that holds one is answered `NA`:

```r
wobble_mismatch <- function(on_allele, off_allele) {
  on <- toupper(as.character(on_allele))
  off <- toupper(as.character(off_allele))
  n <- max(length(on), length(off))
  on <- rep_len(on, n)
  off <- rep_len(off, n)
  bases <- c("A", "C", "G", "T")
  known <- !is.na(match(on, bases)) & !is.na(match(off, bases))
  faced <- rep(NA_character_, n)
  faced[known] <- as.character(Biostrings::complement(Biostrings::DNAStringSet(off[known])))
  pair <- ifelse(on <= faced, paste0(on, faced), paste0(faced, on))
  out <- pair %in% c("GT", "AC")
  out[!known] <- NA
  out
}
```

`match()` and not `%in%` decides membership, because `%in%` is what dropped the
unknown here (see `AGENTS.md` on this build). `rep_len()` keeps the batch
recycling the old `mapply()` gave, and the scalar and batch forms still answer
the same thing. `@return` names the `NA` branch, so the documented answer is the
one the function gives.

## Consequences

- `wobble_mismatch(NA, "A")`, `("N", "A")`, `("R", "A")`, `("", "A")` and
  `("ACGT", "A")` answer `NA`; every measured A/C/G/T pair answers exactly what
  it answered before (lowercase still means the same base).
- No verdict changes. The flag is a soft index: `marker_select.R` already passes
  an `NA` wobble through `gate_wobble` and ranks it as unknown in `m_wobble`, and
  `assemble_kasp_assay()` only reaches the call with bases a variant validator
  has already accepted. An `NA` there now means "an upstream input was not a
  base", not "the primer is fine".
- `wobble_mismatch()` and `marker_mismatch_severity()` agree on the unknown
  input again: both answer `NA` for a pair that is not two named bases, so the
  two can be bound side by side.
- The comment that says an unmeasured pair is `NA` is now true of the returned
  value, not only of the intermediate `pair` vector.

## What this does not decide

The variant of the same rule in `design_as_primers()`
(`R/marker_design.R:409`) reads the three weakest Kwok pairs
(`G:T`, `C:T`, `T:T`) off `sort(paste(...))` instead of calling
`wobble_mismatch()`, and its result is gated by `!is.na(stab_at)`. It is a
different question (Kwok's `minimal` class, not the G:T / A:C wobble), so this
decision does not move it. A future change that makes the two one call must
keep the `stab_at` guard.
