# 0221 — Cached genome fetch and targeted local phasing

- Status: accepted
- Date: 2026-11-29
- Supersedes: none
- Builds on: [ADR 0010](0010-index-strategy-at-scale.md) (indexed
  specificity), [ADR 0220](0220-marker-crate-contract.md) (the marker crate)

## Context

Two limits kept the soybean crate from being a whole-genome claim. The
specificity scan answered only the supplied locus slices, and the haplotypes
that carried the LD context were unphased. Both are environment problems before
they are algorithm problems: a repeatable answer needs a pinned genome, a
verified download, and a phaser whose version travels with the result.

The package already caches TAIR10 for Arabidopsis through `ath_genome()`. That
path is species-specific. The crate needs the same guarantees for any crop:
source registry, checksum, atomic download, offline replay, and an index wrapper.

## Decision

### 1. A source registry, not a hard-coded URL

`marker_genome_source()` returns one row per registered build with `crop`,
`build`, `assembly`, `url`, `sha256`, `size`, `licence` and `provider`.
`marker_genome_fetch()` writes to
`~/.cache/tidymarkers/genomes/<crop>/<build>/` and records the same fields plus
`fetched_at` and `verified` in `manifest.json` (`tidymarkers/genome@1`).

The registry starts with three builds:

| crop | build | assembly | provider |
| --- | --- | --- | --- |
| soybean | Wm82.a2.v1 | Gmax_275_v2.0 | Ensembl Plants release 63 |
| soybean | Wm82.a4.v1 | Gmax_508_v4.0 | SoyBase / Legume Information System |
| arabidopsis | TAIR10 | TAIR10 | Ensembl Plants release 63 |

Ensembl Plants does not host `Wm82.a4.v1`; the a4 row therefore points at
SoyBase and says so. Both soybean files are gzip-compressed FASTA, so the
registry hash is the hash of the compressed download, not of the decompressed
sequence. That is the only stable object the providers publish.

Download is atomic: bytes go to `<file>.part`, `Range` resumes an interrupted
part, a finished part is hashed and only then moved onto the final name. A
checksum mismatch deletes the part and aborts. A corrupt cached file is
refetched once. `verify = FALSE` is an explicit escape hatch, not the default.
`marker_genome_index()` composes fetch, `marker_genome()` and `genome_index()`
so a caller does not repeat the chromosome map.

### 2. Whole-genome specificity is the recorded scope

The crate's `specificity_scope` is now explicit. A real soybean run passes
`"whole_genome"` and a `specificity-report.json` with the fetch size, index
strategy, build time, scan time, peak RSS and cache disk. The report is listed
in the crate record and the RO-Crate. A per-chromosome shard set is the fallback
when a monolithic index exceeds `BOWTIE_MONOLITH_LIMIT`; the record says which
was used.

### 3. Targeted phasing, not whole-genome phasing

`marker_phase_locus(vcf, locus, flank = 100000, window = 2000)` slices the VCF
around the lead, phases the slice with Beagle 5.5, and returns haplotypes only
over the primer window. The artifact records `phaser`, `version`, `flank`,
`window`, `n_samples`, `maf`, `r2`, the jar SHA-256 and the number of variants.
The VCF is indexed on first use; the index is a cache, not a shipped file.

The phaser jar is cached under `~/.cache/tidymarkers/tools/beagle/` with the
same atomic fetch and SHA-256 verification as a genome. If Beagle is absent or
fails, `fallback = TRUE` returns no haplotypes and a `phasing` record with
`fallback = "ld_tags"` and an explicit loss statement. It never invents
haplotypes. The limitation is local: no whole-genome phasing, no genetic map,
biallelic SNPs only, and the input GmHapMap calls are unphased.

### 4. Patent claims carry the linked-target fact

The lead variant is not always the variant an assay targets. When a linked
candidate is selected, the patent table records `original_index_snp`,
`assayed_snp`, `target_source` (`lead` or `linked`), `linked_from`,
`linkage_r2`, `distance_bp`, `search_ring_bp` and `linked_reason`. The claim text
names the linked marker, its r², its distance and the lead it replaces; a lead
row carries no linkage fields. `marker_patent_markers()` emits the table,
`marker_patent_validate()` checks it (lead rows must be empty, linked rows must
be complete and consistent), and the crate writes `patent-markers.csv` and adds
the same fields to `dossier.csv`. `allow_linked_targets = TRUE` is opt-in: the
crate retries the next-ranked candidate only after the lead is not usable, and
records the failure reason.

## Measurements

Measured on 2026-11-29, R 4.6.1, 32 cores, no GPU.

| Measurement | Value |
| --- | --- |
| `Wm82.a2.v1` download | 287,383,451 bytes (274 MiB), SHA-256 `2bd3a0f7…8c54` |
| `Wm82.a4.v1` download | 286,256,354 bytes (273 MiB), SHA-256 `c271571d…f980` |
| TAIR10 download | 36,462,703 bytes (35 MiB), SHA-256 `80a13166…f8e2` |
| Decompressed a2 FASTA | ~1.5 GB |
| Bowtie index, monolithic | 1,032,765,385 bytes (~985 MiB), 8 threads, about 8 minutes |
| Bowtie hit cap | 1000 alignments per primer; a count at the cap is a lower bound, already past every specificity threshold |
| Genome size | 978,491,270 bases across 20 chromosomes |
| Whole-genome scan | 2 designed loci (6 primers) in 1.28 s once the index was loaded; 2 of the 4 loci had no assay to scan |
| Crate design, 4 loci | 2387 s (39.8 minutes) with linked retries, each candidate designed against the full genome |
| Peak RSS, design + scan | 775 MB in the design process; about 1.35 GB while loading the 1.0 GB index and scanning |
| GmHapMap VCF | 1,871,567,412 bytes (1.74 GiB), 1007 samples |
| VCF index (`bcftools index -t`) | ~1 minute, `.tbi` 851,964 bytes |
| Beagle jar | 316,844 bytes, version 5.5 (27Feb25.75f) |
| Per-locus phasing | 66.6, 24.3, 26.6, 31.4 s (Beagle, 1007 samples, flank 100 kb, window 10 kb) |
| Cache growth | `~/.cache/tidymarkers` 4,183,736,365 bytes (~3.9 GiB): diversity 1.8 GB, genomes 2.2 GB (gz + FASTA + bowtie index), tools 320 KB |

The exact run numbers are in `/tmp/opencode/soy-phased/phasing-report.json`
and its crate copy `/tmp/opencode/soy-phased/crate/specificity-report.json` for
this working session; the crate copies both reports next to the record.

## Benchmark: KASP design yield

`dev/bench-kasp-success.R` samples 60 random biallelic GmHapMap SNPs
(MAF >= 0.05) and designs each on a 10 kb slice of Wm82.a2.v1.  The slice keeps
the design local; it measures primer yield, not whole-genome specificity.

| setting | pass | fail | success |
|---|---:|---:|---:|
| package defaults | 7 | 53 | 11.7% |
| `tm_range 53–60` | 9 | 51 | 15.0% |
| `tm_range 53–60`, `com_gaps 10:150` | 12 | 48 | 20.0% |
| the same, `min_disc 0.4` | 12 | 48 | 20.0% |
| `flank 500`, `tm_range 50–65`, `com_gaps 10:200`, `min_disc 0.3` | 5 | 55 | 8.3% |
| `flank 1000`, `tm_range 50–65`, `com_gaps 10:250`, `min_disc 0.3` | 5 | 55 | 8.3% |
| `flank 500`, `tm_range 53–62`, `com_gaps 18:150`, `min_disc 0.3` | 6 | 54 | 10.0% |

The dominant failure is `No AS primer passed the GC/Tm filter.` (20 of 53
failures at the defaults), followed by `No common primer passed the filters.`
(8) and `No candidate assay survived even the relaxed constraints.` (7).
Widening the Tm window and the common-primer gaps did not raise the yield.
The 80–90% target is **not** reached, and reaching it by lowering GC/Tm or
specificity thresholds would change the claim, so it is not done.  Linked
targets are not exercised here: a random SNP has no candidate table, and
`allow_linked_targets` only helps when a known linked variant exists.

## Consequences

- A crate can be rebuilt offline from the cache; a clean host needs the network
  once per build.
- The registry is data, not code: a new crop means a new row plus its SHA-256.
- A whole-genome index is large but fits soybean; the shard path remains for
  larger genomes and is recorded rather than hidden.
- Phasing is deliberately local. A crate that needs whole-genome haplotypes
  must say so and is out of scope for this decision.
- A linked claim is auditable: the original lead, the assayed variant, the
  linkage and the reason are all in the table and the text.
- A crate may still be honestly incomplete. `verdict = "incomplete"` names the
  target and the failed criterion; it is never upgraded to `"pass"`.

## Alternatives considered

- **Fetch from SoyBase for both soybean builds.** Rejected for a2: Ensembl
  Plants publishes a stable release URL and SHA-256-checkable file; SoyBase is
  the only source for a4, so the registry has to mix providers and say which.
- **Phase the whole chromosome.** Rejected: Beagle on 1007 accessions and a
  chromosome is minutes to hours per locus, and the crate only needs the primer
  window. The local slice is also easier to validate.
- **Synthesize haplotypes from LD when Beagle is missing.** Rejected: an LD tag
  is not a haplotype. The fallback records the loss instead.
- **Weaken the discrimination threshold to make every lead pass.** Rejected:
  the threshold is a chemistry property; a failing lead is retried on a linked
  candidate or reported incomplete.
