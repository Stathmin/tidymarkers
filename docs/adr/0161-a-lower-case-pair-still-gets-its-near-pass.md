# 0161 — A lower-case pair still gets its near pass, and the base predicates are a checked roster

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV216
- Builds on: ADR 0122 (a lower-case sequence is the same sequence),
  ADR 0142 (a lower-case oligo is the same oligo to the run screen),
  ADR 0158 (a lower-case primer is the same primer in the criterion table),
  ADR 0160 (a drawn base is read in the case it was written in)

## Context

ADR 0160 folded the last six case-sensitive readers in the plot layer and left
two things open: the specificity scan's own predicates, and a roster gate for
the whole `ACGT` family (`ROADMAP` ZV216). This ADR closes both.

The scan layer classifies a primer with a literal test —

```r
if (grepl("[^ACGT]", f_primer) || grepl("[^ACGT]", r_primer)) {
  return(NULL)                       # near_products()
}
```

— and `Biostrings` matching is case-insensitive, so the exact pass answers the
same for `ACGT` and `acgt`. The near pass does not: it is guarded by the literal
test, so a lower-case pair is classified as degenerate and skipped. Measured on
`example_region.fa` with a one-mismatch product:

| input | `near_products()` | `in_silico_pcr()` warning |
|---|---|---|
| `ACGT…` / `TGCA…` | 1-row table | `near-match` |
| `acgt…` / `tgca…` | `NULL` | none |

The second row is the defect: the exact product is found, the near product is
hidden, and no warning says so. `primer_hit_table()` had the same literal test,
so a lower-case plain primer was reported as "a degenerate primer cannot be
scanned with `max_mismatch > 0`" — a warning about a defect the primer does not
have. `pattern_hits_scan()` and `batch_probe()` used the same test only to pick
the fast `fixed = TRUE` / `PDict()` path, so they answered correctly on the slow
path; the cost was the hot path, not the answer.

## Decision

Fold case in the predicate, keep the caller's spelling everywhere it is read
back:

```r
# near_products(), warn_near_pool(): the pair is the caller's spelling
plain <- !grepl("[^ACGT]", toupper(f_primer)) && !grepl("[^ACGT]", toupper(r_primer))

# primer_hit_table(), primer_hit_table_from_hits(): the warning is about IUPAC
if (max_mismatch > 0L && grepl("[^ACGT]", toupper(pattern))) { ... }

# pattern_hits_scan(), batch_probe(): the test chooses the path, not the answer
if (!grepl("[^ACGT]", toupper(pattern))) { ... }
fixed <- !any(grepl("[^ACGT]", toupper(group)))
```

The primers handed to the engine are not rewritten, so hit tables, warnings and
messages keep the spelling the caller gave (`ADR 0160`: display spelling is the
caller's).

The family becomes a checked roster. `dev/check-case.R` scans `R/` by syntax for
a base predicate written against the literal `ACGT`:

- a regex class in `grepl()`/`gsub()`/`sub()`/`gregexpr()`/`regexpr()` that
  contains `ACGT` and no lower-case letter, unless `fixed = TRUE`;
- a `%in%`, `match()` or `setequal()` table written as `c()` of single
  upper-case `ACGTN` letters;
- a `chartr()` whose `from` names a base and has no lower-case letter.

A function that calls `toupper()`/`tolower()`/`str_to_upper()`/`str_to_lower()`/
`casefold()` in the same body folds and needs no entry. Otherwise the function
must be registered in `dev/case.yml` with a reason. The gate fails on a new
unregistered predicate, on a stale entry, and on an entry with no reason; a
self-test runs on every invocation so a scanner that stopped matching is caught.
It runs as step `2b3f` of `dev/check.R`.

The 14 registered entries are sites where the upper case is guaranteed by the
value the function is given: a caller that folded already (`internal_*`), a
contract of upper-case alphabet (`iupac_code()`), a validation predicate that
refuses the lower-case row (`check_target_loci()`), or the genome, which
`read_genome_fasta()` hands back upper-cased (ADR 0122).

## Consequences

- A lower-case pair gets the same near pass and the same `near-match` warning as
  its upper-case twin; a lower-case plain primer no longer draws the
  degenerate-primer warning. `test-insilico-pcr.R` pins both.
- The fast path is chosen by the base content, not the spelling, so a lower-case
  plain primer no longer pays the block-split cost.
- No verdict moves on an upper-case input: the folded test picks the same branch
  and the engine receives the same string.
- A new `grepl("[^ACGT]", …)` in `R/` is a red gate, not a review finding. The
  ledger's reasons are auditable, and a reason that stops being true fails as
  stale when the predicate is folded or removed.

## What this does not decide

- A predicate written through a variable (`bases <- c("A", "C", "G", "T");
  x %in% bases`) is outside the syntactic scan. The gate is narrow on purpose;
  the ledger names the literal form (follow-up: ZV217).
- `exact_hit_table()` still builds `PDict()` from the caller's spelling when the
  set is plain; a lower-case set answers the same rows on the per-pattern path
  (measured), and the entry move is a performance question, not a verdict.
