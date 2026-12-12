# ADR 0229 — A marker system is one entry over alleles, chemistries, context and traps

- Status: proposed
- Date: 2026-12-12
- Builds on: ADR 0209 (a plan is a list of layers), ADR 0224 (traps are plan
  layers), ADR 0225 (the public API is the plan grammar, at most eight
  arguments), ADR 0226 (traps are target-scoped), ADR 0228 (discrimination is a
  contrast over an avoid set)
- Related: `marker_plan()`, `marker_targets()`, `marker_context()`,
  `marker_tech()`, `marker_traps()`, `marker_trap_policy()`, `marker_solve()`,
  `marker_schemes_for()`, `assemble_primer_assay()`, `primer_set_compatibility()`,
  `in_silico_pcr()`, `marker_design_checks()`
- Amended by: ADR 0230 (a system searches every declared range and every
  chromosome it names)

## Context

The programme needs one decision, not four: given the alleles at a locus, the
chemistries the lab can run, the context around the locus and the homologs that
must not be touched, return a *marker system* that tells every allele apart.
The task file names the candidate shape:

```r
design_system(alleles = <table>, chemistries = <chr>, context = <plan>,
              traps = <homolog_set>, policy = ...)
```

Every part exists, but only as a separate verb:

- `marker_targets()` carries one REF/ALT pair per row; a three-allele locus is
  three unrelated targets.
- `marker_solve()` returns one marker per target and stops at the first
  chemistry that designs each one; nothing reconciles the choices.
- `marker_tubes()` screens pairs of *solved* markers, not the arms of one
  locus.
- `primer_set_compatibility()` screens a named pool of oligos.
- `in_silico_pcr()` screens one primer pair against a genome.
- `assemble_primer_assay()` assembles explicit primers, but only the biallelic
  shape: `AS_ref` and `AS_alt` of equal length differing at exactly the 3′
  base, plus one `COM`.
- `marker_design_checks()` grades one assay; a system has no single assay to
  grade.

So a caller who wants "B1a/B1b/B1e/B1p in one tube" has to write the expansion,
the shared-`COM` reconciliation, the allele × arm matrix and the uncovered
report by hand, and the four partial answers can disagree silently.

The zygosity filter is also half-wired. `marker_schemes_for(task)` reads the
registry word (not the substring) and answers `any` / `codominant` /
`dominant`; the MCP tool `design_chemistries` already filters with it. But
`marker_tech()` takes `schemes`, `costs`, `preset`, `exclude`, `priors` and no
`task`; `plan_schemes()` orders the allowed set by cost without reading
`zygosity`; `marker_technologies()` takes no argument at all and returns seven
columns with no `zygosity`. A codominant question can therefore walk a ladder
that ends in a dominant-only chemistry, and the report does not say why.

## Decision

### 1. `design_system()` is a composition over the plan grammar

It is not a new design engine, not a new chemistry and not a new gate. It builds
the same layer stack a user would, then reconciles the per-arm results.

```r
design_system(alleles, chemistries = NULL, context = NULL, traps = NULL,
              policy = c("reject", "penalise", "report"),
              task = c("any", "codominant", "dominant"), ...)
```

Six formals, so ADR 0225's eight-argument rule holds.

- `alleles` is a table with one row per allele: `allele`, `chrom`, `pos`,
  `ref`, `alt`, and optional `role` / `frequency` / `label`.
  `ref` is the locus reference and is the same on every row. `role` is
  `"ref"`, `"alt"` or `"avoid"`; it defaults to `"ref"` when `alt == ref` and
  `"alt"` otherwise. Exactly one `ref` row and at least one `alt` row are
  required. An `avoid` row is an allele the system must not amplify but does
  not have to call.
- `context` is a `marker_plan` carrying the genome and the context layers. The
  system reads `context$genome`, `context$variants`, `context$haplotypes`,
  `context$depth` and `context$avoid`, and refuses a plan that already carries
  targets, tech or traps: one source of truth per layer.
- `chemistries` is the allow-list `marker_tech(schemes =)` already takes;
  `task` narrows it.
- `traps` and `policy` are the shapes `marker_traps()` and
  `marker_trap_policy()` already accept.
- `...` is passed to `marker_solve()` (`flank`, `cores`, `BPPARAM`,
  `run_blast`).

The plan it builds is one expression:

```r
marker_plan(genome) +
  marker_targets(targets) +
  marker_context(variants = , haplotypes = , depth = , avoid = ) +
  marker_tech(schemes = chemistries, task = task) +
  marker_traps(traps) +
  marker_trap_policy(policy) |>
  marker_solve(...)
```

### 2. Expansion, then reconciliation

1. Normalise `alleles`; require exactly one `ref` row and at least one `alt`
   row; each row carries its own `chrom`/`pos`/`ref`/`alt`, so a homoeolog set
   on several chromosomes is one system (ADR 0230).
2. Expand every `alt` row into one biallelic target: the locus `ref` against
   that allele. The off set for that target is every other non-`ref` row,
   including the `avoid` rows. This is ADR 0228's objective, expressed with the
   tables the package already normalises.
3. Solve the plan. Each target gets its own marker, its own checks and its own
   trap verdict.
4. Build the **allele × arm** matrix by running `in_silico_pcr()` for every
   (arm pair, allele template) combination: the shared REF arm plus `COM` must
   product on every allele, and each ALT arm must product on its own allele
   only.
5. Build the **dimer matrix** by pooling every oligo the system uses — the REF
   AS primer, every ALT AS primer and `COM` — through
   `primer_set_compatibility()`.
6. Report the **uncovered** alleles: an allele is covered only if at least one
   arm products on it and no arm products on an allele it must avoid.

The result is a list, not a new class:

```r
list(
  system      = <one row per allele: allele, scheme, ok, verdict, marker, checks>,
  arms        = <one row per primer: allele, role, sequence, tm, gc>,
  allele_arm  = <one row per allele x arm: product, width, pass>,
  dimers      = <primer_set_compatibility()>,
  uncovered   = <character()>,
  shared_com  = <logical; one COM for every arm?>,
  com         = <character; the shared COM when shared_com is TRUE>,
  solved      = <marker_solved>,
  plan        = <marker_plan>
)
```

### 3. A shared COM is reported, never assumed

`marker_solve()` designs each target independently, so the KASP builder may
choose a different `COM` per arm. The system reports `shared_com = TRUE` only
when every chosen arm carries the same `COM` sequence. When it does not, it
returns `shared_com = FALSE` and the per-arm `COM`, and names the missing seam:
an internal `assemble_primer_system()` that re-assembles each arm on one fixed
`COM` through `assemble_primer_assay()` and re-grades it. That function is
*not* part of this ADR's code gate; the system must not claim a shared tube
before it exists.

This matters because `assemble_primer_assay()` accepts explicit primers and is
the only existing path that can hold `COM` fixed across arms. It also has two
limits the system must state:

- it requires `AS_ref`/`AS_alt` of equal length differing at exactly the 3′
  base, which is the biallelic shape, not an arbitrary n-arm shape;
- it has no `avoid` argument, so a re-assembled arm is graded by
  `marker_design_checks()` on its own pair, and the other alleles are caught
  only by the system's allele × arm matrix.

### 4. The zygosity filter enters at the tech layer

- `marker_tech()` gains `task = c("any", "codominant", "dominant")` as its
  sixth formal and stores it as `plan$task`; `marker_plan()` initialises
  `task = "any"`.
- `plan_schemes()` intersects the allowed set with
  `marker_schemes_for(plan$task)$scheme` **before** it orders by cost. With
  `task = "any"` the ordered vector is byte-identical to today's.
- An explicit `schemes=` id that the task excludes is **refused**, naming the
  id and the task (ADR 0125: a value outside the allowed set is refused, not
  mapped to one of it). A `preset` is a bundle, not a claim about one id, so a
  preset is intersected silently.
- `marker_technologies(task =)` filters the session's composed technologies by
  their `base` scheme's zygosity: a composition inherits its base's readout.
  The returned table gains a `zygosity` column (the base row's) so a filtered
  technology has a visible reason rather than an unexplained absence.
- There is **no `"recessive"` task**. The vocabulary is `any` / `codominant` /
  `dominant`, and no scheme's `zygosity` string contains "recessive". A
  recessive *question* is a presence/absence call of the mutant allele, which
  is the dominant readout (a heterozygote bands too); distinguishing the
  homozygote mutant from the heterozygote needs `codominant`. A caller who
  passes `task = "recessive"` keeps the existing `match.arg` refusal, not a new
  mapping.

### 5. The MCP tool is `design_system`, with this inputSchema

The runtime validator reads only `type`, `enum`, `minimum`, `maximum`,
`pattern`, `required`, `properties`, `additionalProperties` and `items`; there
is no `oneOf`/`anyOf`/`default`, so defaults are described and applied by the
handler. The tool mirrors the R arguments and returns a summary, not the marker
objects (the same rule as `design_marker`).

| field | type | required | meaning |
| --- | --- | --- | --- |
| `genome_path` | string | yes | FASTA file, plain or gzipped |
| `blast_db` | string | no | optional BLAST database prefix |
| `fm_index` | string | no | optional FM-index prefix |
| `chrom_map` | object | no | optional defline → name map |
| `alleles` | array of objects | yes | one row per allele; each requires `allele`, `chrom`, `pos` (integer ≥ 1), `ref`, `alt`; optional `role` (`ref`/`alt`/`avoid`) and `frequency` |
| `chemistries` | array of strings | no | scheme ids; enum is `mcp_scheme_ids(design = TRUE)`; default is the per-locus ladder |
| `task` | string | no | enum `any` / `codominant` / `dominant`; default `any` |
| `context` | object | no | `variants_path`, `haplotypes_path`, `depth_path`, `avoid` (array of `{chrom, pos, ref, alt}`), `min_depth` (integer ≥ 1), `min_weight` (number in `[0, 1]`) |
| `traps` | array of objects | no | `{target_id?, sequence}`; `sequence` is required; a row without `target_id` is plan-scoped (`"*"`) |
| `policy` | string | no | enum `reject` / `penalise` / `report`; default `reject` |
| `flank` | integer | no | template half-width in bp (≥ 1); passed to `marker_solve()` |

`required` is `["genome_path", "alleles"]`. The handler builds the plan in
§1, calls `design_system()`, and returns `system`, `arms`, `allele_arm`,
`dimers`, `uncovered`, `shared_com` and `tried`. Adding the tool updates
`inst/mcp/schema.json` through `dev/mcp-schema.R --write`, and
`tests/testthat/test-mcp.R` plus `dev/check-mcp-parity.R` hold the registry and
the published schema together.

## Consequences

- One call composes existing verbs. No new chemistry, no new gate and no second
  definition of discrimination is introduced.
- With `task = "any"` every existing plan, verdict and MCP result is unchanged;
  the filter only removes chemistries the caller explicitly asked it to
  exclude.
- The system can say "these four alleles are not all covered" and name the
  allele, instead of returning four unrelated `pass` rows.
- A shared tube is a measured claim: `shared_com` is `FALSE` until one `COM`
  is actually reused across arms, so the report cannot imply a tube the package
  did not build.
- `design_system()` becomes a `user_facing = TRUE` row in
  `docs/user-api-surface.csv` when it is implemented; the ADR stays `proposed`
  until then.
- The cost is one expansion plus the existing screens: one `in_silico_pcr()`
  per (arm, allele) pair and one `primer_set_compatibility()` over the pooled
  oligos. On the BLAST path the allele screens are already batched.

## Named gaps this ADR rests on

1. **`marker_context(avoid =)` and `homolog_set`.** ADR 0228 §1 says `avoid`
   accepts a variant table or a `homolog_set`, and the `marker_context()`
   documentation says the same. `check_avoid()` today refuses anything that is
   not a data frame with `pos` and `alt`. The system therefore passes alleles
   as a variant table and homologs through `traps`; the avoid seam must be
   widened before a sequence-shaped `avoid` can enter the objective.
2. **`avoid` reaches only four schemes.** `solve_one()` forwards
   `plan$avoid` only when `scheme_base(sc)` is in `haplotype_schemes()` —
   `snp`, `indel`, `multi`, `lax`. A system that lands on CAPS, HRM or another
   chemistry is screened by traps and by the post-hoc allele × arm matrix, not
   by the objective.
3. **No n-arm assembler.** `assemble_primer_assay()` holds three primers
   (`AS_ref`, `AS_alt`, `COM`) and enforces the biallelic 3′ difference.
   A three-arm KASP is a set of shared-`AS_ref`/`COM` biallelic re-assemblies,
   not one object.
4. **`marker_design_checks()` grades one assay.** The system's verdict is a
   join over per-arm checks plus the allele × arm matrix; there is no
   system-level criterion row and this ADR does not add one.
5. **The ladder is per target.** `marker_solve()` walks each target
   independently, so a system may mix chemistries across alleles. The result
   reports the mix; a one-chemistry system is a caller's `chemistries` choice,
   not a solver guarantee.

### 7. Naming: prefix is the object, suffix is the verb

Four names currently describe one concept (`marker_tech()`, `marker_schemes()`,
`marker_schemes_for()`, the MCP tool `design_chemistries`).  The grammar keeps
one word per thing:

```
marker_*    one locus, one assay      marker_plan / marker_targets / marker_solve
system_*    every allele of one locus system_design / system_checks / system_graph / system_table
panel_*     several loci              panel_design / panel_tubes
*_design    build                     *_checks   grade
*_table     read out                  *_graph    the decision structure
```

`marker_tech()` stays the layer; `marker_schemes_for(task)` becomes
`marker_technologies_for(task)` so the registry family shares `technologies`,
which `marker_technologies()` already uses.  MCP tool names are wire names and
do not have to match the R names; the parity gate checks the mapping, not the
spelling.

### 8. A system is returned complete, not summarised

`design_system()` returns a `marker_system` list carrying the entities that
entered it and the shapes a reader needs:

- `markers` the full marker objects, one per non-reference allele;
- `arms` a table (`primer`, `role`, `allele`, `tm`, `gc`, `strand`) so a tube
  recipe is readable without opening each marker;
- `system`, `allele_matrix`, `compatibility`, `uncovered` as today;
- `provenance` (schemes, limits, trap engine/method, avoid source).

Methods, as S3 methods and not exports: `print()` (the compact table plus the
uncovered set), `summary()` (checks per allele), `plot()` (allele x arm matrix
and one map per allele), `system_graph()` (the meta-level decision graph: nodes
are alleles, chemistries, the COM, gates and traps; edges are `targets`,
`shares COM`, `blocked by trap`, `uncovered`).  The graph reuses
`marker_decision_solver.R` and `plot_decision_tree()`, so it is a projection of
the tables above, not a second record of the design.

### 9. A settings object replaces a flag grid

A function that chooses a target, turns geometry knobs, launches engines and
grades the result is four functions in a coat.  The count is the symptom:

```
assemble_kasp_assay  34 formals   design_as_primers  18
design_*_marker      11-14 each   marker_design_panel 12   marker_locus_crate 13
```

The split is by intent, not by flag: `kasp_design(genome, snp, context,
options)` builds, `kasp_assemble(genome, snp, primers, options)` assembles a
given trio, and every knob lives in `kasp_options()`.  The same shape covers
`as_options()`, `panel_options()` and `crate_options()`.  The plan grammar
stays the only public design path; the split seams stay registered as seams
(ADR 0225) but stop taking thirty arguments.
