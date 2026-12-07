# T-COMPETITIVE-HOMOLOGS — competitive homologs for polyploid design

Date: 2026-12-07. Task: sprint 2026-11-30, `T-COMPETITIVE-HOMOLOGS`.
Branch: `main` (one writer).

## Goal

A polyploid genome carries near-identical copies of a locus (homeologs A/B/D,
paralogs). A KASP primer designed on one copy can anneal to another copy, so the
target is no longer the only template and the assay loses allele specificity.
The task adds a homolog search and a trap gate to `design_kasp_markers()`.

## API

```r
competitive_homologs(
  target, genome,
  max_homologs = 50L, min_identity = 0.9,
  method = c("minimap2", "blast", "kmer")
)

design_kasp_markers(
  ..., traps = NULL,
  trap_policy = c("reject", "penalise", "report"),
  trap_max_mismatch = 1L
)
```

`competitive_homologs()` returns a `homolog_set` tibble:
`homolog_id`, `chrom`, `start`, `end`, `strand`, `identity`, `source`, `build`,
`sequence`. The target's own locus is excluded; rows are sorted best identity
first, overlapping hits collapse to one row, and `H1..Hn` are reassigned after
the cut to `max_homologs`. `target` and `method` are attributes.

Engines:

| method | what it does | provenance |
|---|---|---|
| `minimap2` | `minimap2 -c -x asm10`, PAF identity `nmatch/alen` | `source = "minimap2"` |
| `blast` | `blastn -task blastn -outfmt 6`, identity `pident/100` | `source = "blast"` |
| `kmer` | pure-R exact 21-mer seed scan, ungapped Hamming identity | `source = "kmer"` |

When the requested binary is absent, the call warns and falls back to `kmer`,
so the default works on a bare machine. `build` comes from
`index_genome_build(genome)` on every row.

Trap gate: `homolog_trap_hits()` searches each of the three assay primers and
its reverse complement in every trap sequence at `<= trap_max_mismatch`
mismatches (default 1) and records the exact mismatch count. Then:

- `reject`: verdict becomes `fail`, `n_fail` grows by one, reason in `note`;
- `penalise`: a `pass` becomes `warn`, reason in `note`;
- `report`: verdict unchanged, reason in `note`.

`traps = NULL` (the default) skips the scan entirely, so pre-existing calls
return exactly the earlier result.

## Example

Synthetic 600 bp locus, one reference chromosome and three >99% copies:

```r
fx <- snp_fixture(600L, 2L)                    # test helper
homologs <- DNAStringSet(c(
  Chr1 = fx$W,
  Chr2 = swap_base(fx$W, 300L),
  Chr3 = swap_base(fx$W, 100L),
  Chr4 = swap_base(fx$W, 500L)
))
writeXStringSet(homologs, "homologs.fa")
indexed <- marker_genome("homologs.fa", build = "TEST1")
traps <- competitive_homologs(
  data.frame(chrom = "Chr1", start = 1L, end = 600L),
  indexed, method = "kmer"
)
```

Traps found (all three copies, target excluded):

| homolog_id | chrom | start | end | identity | source | build |
|---|---|---|---|---|---|---|
| H1 | Chr2 | 1 | 600 | 0.9983333 | kmer | TEST1 |
| H2 | Chr3 | 1 | 600 | 0.9983333 | kmer | TEST1 |
| H3 | Chr4 | 1 | 600 | 0.9983333 | kmer | TEST1 |

Design on the single-copy genome (so the exact multi-copy off-target filter is
not already tripped by the fixture itself):

| call | verdict | n_fail |
|---|---|---|
| `design_kasp_markers(fx$genome, fx$snp, flank = 150)` | `warn` | 1 |
| `... traps = traps, trap_policy = "reject"` | `fail` | 2 |
| `... traps = traps, trap_policy = "penalise"` | `warn` | 1 |
| `... traps = traps[0, ], trap_policy = "reject"` | identical to the base row | 1 |

Reject note (excerpt):

```text
... homolog trap: AS_alt hits homolog H1 (0 mismatches);
AS_alt hits homolog H2 (1 mismatch); ... COM hits homolog H3 (0 mismatches)
```

Base `warn` came from the existing `COM Tm >= AS Tm; not evaluated: AS 3'
mismatch base pair` criterion, not from the trap gate.

## Tests

`tests/testthat/test-competitive-homologs.R`, 37 assertions:

1. `homolog_set` class, three homologs, target excluded, required columns,
   `build`, `source`, identity and sequence length, `target`/`method`
   attributes.
2. `min_identity = 0.999` returns zero rows; `max_homologs = 2` returns two.
3. `homolog_trap_hits()`: a primer with one mutated base has zero hits at
   `trap_max_mismatch = 0`, hits at 1; a negative value errors.
4. Policy unit tests: reject -> `fail` + `n_fail + 1`; penalise `pass` ->
   `warn`; report keeps the verdict; zero hits change nothing.
5. A primer landing on a homolog trap fails the locus with
   `note` matching "homolog trap" and `n_fail >= 1`.
6. An empty trap set reproduces the base `verdict`, `note`, `strand`,
   `amplicon` and `n_fail`.
7. External engines (when `minimap2`/`blastn` exist) return `Chr2`, `Chr3`,
   `Chr4`, identity > 0.99, build `TEST1`, 600 bp sequences.

Run:

```sh
Rscript dev/test.R competitive
# 37 pass, 0 fail, 76.7 s
```

Cost: three design calls dominate (~22–28 s each); the homolog search itself is
sub-second on a 600 bp genome.

## Verification

- `Rscript -e 'roxygen2::roxygenise()'` — `NAMESPACE` exports
  `competitive_homologs`; `man/competitive_homologs.Rd` written;
  `design_kasp_markers.Rd` has `traps`, `trap_policy`, `trap_max_mismatch`.
- `Rscript dev/check.R` — all checks passed on 2026-12-07 (documentation
  sync, styler, lintr, ledgers, user API, docs/artifacts, examples, figures,
  install smoke).
- The roxygen example returns one homolog, `ChrB`, identity 0.975,
  `source = "kmer"`, `build = "demo"`.

## Limits

- `kmer` is collinear and ungapped: it misses rearranged or indel-rich
  homeologs. Production polyploid runs should use `minimap2` or `blast`.
- External engines report aligned identity; `kmer` reports ungapped identity
  over a same-length window, so the three are not numerically identical.
- Trap hits are reported per primer and per homolog; the note is deliberately
  short and groups duplicate primer/homolog pairs at the lowest mismatch count.
- The gate inspects sequence, not methylation or 3D structure, and it cannot
  tell a homeolog from a recently duplicated paralog once the sequence matches.

## Files

- `R/marker_homologs.R` — `competitive_homologs()` and internal engines/trap
  scanner.
- `R/marker_object.R` — `design_kasp_markers()` args and verdict integration.
- `tests/testthat/test-competitive-homologs.R` — tests above.
- `NAMESPACE`, `man/competitive_homologs.Rd`, `man/design_kasp_markers.Rd`,
  family cross-links in `man/*.Rd`.
- `NEWS.md`, `ROADMAP.md`.
