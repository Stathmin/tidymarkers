# 0177 — A base-set predicate is read as a call, not as one spelling of it

- Status: accepted
- Date: 2026-11-29
- Found by: night shift 2026-11-29 (thirteenth), ZV237
- Builds on: ADR 0162 (a base set is a set, whatever it is called), ADR 0171 (a
  gate that matches a spelling matches its whitespace), ADR 0172 (a comment is
  not a call site), ADR 0082 (a guard covers the cast it names)

## Context

`dev/check-case.R` (ADR 0160, ZV215) fails on a top-level function in `R/` that
tests a base against an upper-case literal set without folding case in the same
body. ZV217 taught it that a base set may be written as a named constant
(`BASES <- c("A", "C", "G", "T")`), and ZV217/ADR 0162 taught it that a set
operation takes the set on either side. Four spellings of the same predicate
stayed invisible, and one of them was read backwards.

Measured on `main` @ `3398f6fc`, with the gate's own `base_call()`:

```r
grepl("^[ATGC]+$", x)                                   -> NA      # MISSED
match(x, c("A","C","G","T"), nomatch = 0L)               -> NA      # MISSED
match(c("A","C","G","T"), x)                             -> NA      # MISSED
c("A","C","G","T") %in% x                                -> NA      # MISSED
grepl("^[ACGT]+$", x, ignore.case = TRUE)                -> "grepl" # FALSE HIT
grepl("non-ACGT", x, fixed = T)                          -> "grepl" # FALSE HIT
```

The four misses are the same question as the caught spelling:

1. **Order.** `is_case_pattern()` required the substring `ACGT`, so a class
   written `[ATGC]`, `[GCATN]` or `[^TGCA]` was invisible. A regex class is a
   set: its letter order carries no meaning.
2. **Arity.** `match()` and `setequal()` were matched only when they took
   exactly two arguments. `match(x, BASES, nomatch = 0L)` is the idiomatic
   spelling of "which bases are known", and the named argument hid the call.
3. **Side.** `%in%` and `match()` were read only with the set on the right.
   ZV217 had already made `setdiff()`/`union()`/`intersect()` symmetric, so the
   gate disagreed with itself about the same set. `c("A","C","G","T") %in% x`
   asks which canonical bases occur in `x`, and a lower-case `x` answers
   differently there too.
4. **A fold written as a flag.** `ignore.case = TRUE` folds the subject, so the
   predicate is already case-insensitive; the gate called it a hit and pushed
   the author to register a body that needed no entry. `fixed = T` was read as
   "not fixed" for the same reason: `identical(value, TRUE)` sees a literal,
   not a flag.

No site in `R/` uses any of the six spellings today, so the hole cost nothing
yet — the same state ADR 0171 describes: the next site is written by someone who
has not read this file, and the gate's self-test could not catch the hole
because it probed only the spelling the matcher already knew.

## Decision

`dev/check-case.R` reads the call, not one spelling of it:

- a character class names the base set when it lists all of `A`, `C`, `G`, `T`
  (plus `N`) **in any order**, written as `[ACGT]`, `[ATGC]`, `[^GCATN]`; a
  class that lists only some of them (`[ACG]`), or a range (`[A-Z]`), is not
  that set and is not reported;
- `match()`/`setequal()` are read by their first two arguments, so a named
  argument after them (`nomatch =`, `incomparables =`) does not hide the call;
- `%in%` and `match()` accept the set on either side, as the set operations
  already did;
- `ignore.case = TRUE` makes a `grepl()`/`gsub()`/`sub()`/`gregexpr()`/
  `regexpr()` call a case-insensitive predicate, and both `TRUE` and `T` are
  read as the flag's true spelling.

The body-wide fold (`folds_case()`) stays coarse on purpose: a fold that lands
in a `tibble()` column or a `dplyr::transmute()` is not visible to a syntactic
gate, and binding a fold to its value by text alone would report thirty correct
bodies as defects (measured). A fold anywhere in the body still counts; the
ledger still names every body that has none.

## Consequences

- The self-test names both spellings of every axis it fixed: `grepl_reordered`,
  `grepl_negated_class`, `match_nomatch`, `match_set_left`, `in_set_left`,
  `in_set_partial` are hits, while `ignore_case`, `fixed_short`, `fixed_literal`
  and `both_cases` are not. A scanner that stops reading any of them fails its
  own run.
- The live scan is unchanged: 18 functions, 19 predicates, 18 registered
  entries before and after. No ledger entry was added, and none went stale.
- A gate failure now names the predicate the author wrote rather than the one
  the scanner knew: a body that folds with `ignore.case = TRUE`, or fixes with
  `fixed = T`, is no longer pushed to `dev/case.yml`.
- The remaining gap is recorded, not closed: a predicate written through a
  variable (`grepl(p, x)` where `p` holds the class) is still outside a
  syntactic scan, as `dev/case.yml` says in its header.

## Negative controls

Run by `Rscript dev/check-case.R` on every gate run:

| spelling | before | after |
|---|---|---|
| `grepl("^[ATGC]+$", x)` | missed | `grepl` |
| `grepl("[^GCATN]", x)` | missed | `grepl` |
| `match(x, c("A","C","G","T"), nomatch = 0L)` | missed | `match` |
| `match(c("A","C","G","T"), x)` | missed | `match` |
| `c("A","C","G","T") %in% x` | missed | `%in%` |
| `c("A","C") %in% x` | missed | `%in%` (a partial set, as `x %in% c("A","T")` already was) |
| `grepl("^[ACGT]+$", x, ignore.case = TRUE)` | false hit | not a predicate |
| `grepl("non-ACGT", x, fixed = T)` | false hit | not a predicate |
| `grepl("^[ACG]+$", x)` | not a predicate | not a predicate |
