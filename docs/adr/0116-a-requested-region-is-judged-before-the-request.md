# ADR 0116 — A requested region is judged before the request

- Status: accepted
- Date: 2026-11-29
- Builds on: ADR 0071 (a region bound is a coordinate before the cast),
  ADR 0083 (the Ensembl record is judged before the cast),
  ADR 0113 (a variant-row chromosome is one name)

## Context

`ensembl_variants(chrom, start, end)` is exported and is the variant side of the
Ensembl bridge. Its **response** was already a trust boundary: ADR 0083 added
`bad_position()` over every record's `start`, because a proxied response with
`268901.9` would otherwise place the variant at another locus.

Its **arguments** were not judged at all. The three values were interpolated
into a REST path and a cache file name before anything else happened:

```r
region <- glue::glue("{sub('^Chr', '', chrom)}:{start}-{end}")
path <- fs::path(cache, glue::glue("{species}_var_{region}.json"))
```

Measured on the committed helper (no network needed for the first three):

- `start = 268901.9` asked for `4:268901.9-271503`; Ensembl answers HTTP 400,
  and the caller sees a server message that names neither argument.
- `start = "268901.9"` did the same, because the spelling reached the URL.
- `start = 271503, end = 268901` asked for an inverted region — again a 400, not
  a refusal that says which bound is wrong.
- `chrom = NA` built the path `NA:268901-271503` and would have cached the
  answer under that name.
- A fractional bound also minted its own cache key, so a later whole-bound call
  never shares the entry: the same region is fetched twice under two names.

The sibling accessors already follow the rule: `genome_seq()` refuses an
inverted pair (ADR 0071), `normalise_region()` judges both bounds by spelling
and then orders them, and `read_variants_vcf()` does the same for its window.
`ensembl_variants()` was the one region reader that asked a remote server to do
the judging.

## Decision

- `chrom` passes `check_chrom_name()`, the one definition ZV158 introduced; an
  absent `chrom` is refused rather than spelled `NA` into a URL.
- `start` and `end` pass `check_coord()` — one positive whole number, judged by
  its spelling, before the cast (ADR 0045/0068).
- `start > end` refuses with both bounds named, before `dir_create()` and before
  any cache lookup.
- The guards run first: a refused region performs no request and leaves the
  cache directory untouched.

## Alternatives rejected

- **Let the server refuse.** The server's 400 names neither argument, and the
  request has already been sent (and rate-limited) for a value the caller can
  fix locally.
- **`as.integer()` the bounds.** That is the defect ADR 0045 exists for:
  `268901.9` would become `268901` and silently move the region.
- **Normalise only in the cache name.** The URL and the key would disagree about
  the same call, and the answer would still be fetched for a malformed region.

## Consequences

- A malformed region is refused locally, with the argument named, and costs no
  request.
- The cache key is minted only from whole, ordered bounds, so one region has one
  entry.
- `chrom` is judged by the same rule as every other chromosome selector
  (ADR 0113); the result's `ath_chrom()` normalisation is unchanged.

## Verification

- `tests/testthat/test-target.R`: "ensembl_variants judges its own region before
  the request" — fractional, spelled-fractional, fractional `end`, inverted
  pair, a two-element `start` and an `NA` chromosome are each refused, and the
  cache directory stays empty.
- `Rscript dev/test.R target` — 55 pass / 0 fail.
