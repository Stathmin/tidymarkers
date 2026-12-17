# Architecture decisions

One file per decision that changes what this repository depends on, or how a
module is bounded. Numbered in the order they were accepted. `docs/` is
`.Rbuildignore`d, so nothing here ships in the package.

Status values used here: `proposed` (the decision is written, the code gate is
not met), `accepted`, `rejected` (the proposal was refused), `superseded`,
`accepted (amended)` (the decision stands and a dated amendment at the end of
the file records the measurement or event that re-tested it).

| ADR                                                                    | Decision                                                                    | Status   |
| ---------------------------------------------------------------------- | --------------------------------------------------------------------------- | -------- |
| [0001](0001-llm-mt-and-agent-tooling-out-of-scope.md)                  | LLM, MT and agent tooling is out of scope                                   | accepted |
| [0002](0002-targets-stays-dev-only.md)                                 | `targets` stays a dev-only freshness holder, not a package dependency       | accepted (amended) |
| [0003](0003-duckdb-deferred.md)                                        | DuckDB/`duckplyr` is deferred until an aggregation is measured              | accepted (amended) |
| [0004](0004-mcp-ci-and-cross-project-tooling.md)                       | The MCP server stays one R file; no Python client, no published JSON Schema | accepted (amended) |
| [0005](0005-index-backed-genome-access.md)                             | Genome access is an index-backed strategy with declared capabilities       | accepted |
| [0006](0006-panel-pipeline.md)                                         | The panel pipeline is an orchestrator with falsifiable seams                | accepted |
| [0007](0007-module-seams-and-mcp-contract.md)                          | Module seams (contracts, registries, splits) and the MCP runtime contract   | proposed |
| [0008](0008-user-scenarios-as-contract.md)                             | User scenarios J1–J7 are the executable contract                            | accepted |
| [0009](0009-panel-orchestrator-contract.md)                            | The panel orchestrator: GWAS, LD, haplotypes, chemistry, artefact           | accepted |
| [0010](0010-index-strategy-at-scale.md)                                | The index strategy at scale: shards, builds and a memory budget            | accepted |
| [0011](0011-release-artefact-and-mcp-contract.md)                      | The release artefact and the MCP contract are the product                   | proposed |
| [0012](0012-autonomy-and-self-repair.md)                               | Autonomy and self-repair: a blocker never stops the programme               | proposed |
| [0013](0013-metrics-gate-is-not-a-green-delta.md)                      | The metrics report is not a gate; a mixed-sample p95 is not a regression     | accepted |
| [0014](0014-benchmark-baseline-is-keyed-by-runner-class.md)            | A timing baseline is keyed by runner class, not by hostname                  | accepted |
| [0015](0015-a-record-resolves-only-its-own-directory.md)               | A record resolves only the paths inside its own directory                    | accepted |
| [0016](0016-one-vcf-admission-rule.md)                                 | One VCF admission rule, shared by both readers                               | accepted |
| [0017](0017-a-raw-identifier-is-admitted-before-normalisation.md)       | A raw identifier is admitted before a normaliser may rename it               | accepted |
| [0018](0018-one-allele-and-position-rule-for-three-vcf-readers.md)      | One allele and `POS` rule for all three VCF readers                          | accepted |
| [0019](0019-an-absent-allele-is-not-a-base.md)                         | An absent allele is absent before it is normalised                           | accepted |
| [0020](0020-a-gt-that-names-a-missing-allele-is-not-a-call.md)          | A GT that names a missing allele is not a call                               | accepted |
| [0021](0021-one-path-and-one-header-rule-for-three-vcf-readers.md)      | One path and one header rule for three VCF readers                           | accepted |
| [0022](0022-a-fasta-base-outside-the-alphabet-is-refused-by-every-reader.md) | A FASTA base outside the alphabet is refused by every reader                 | accepted |
| [0023](0023-a-refusal-that-a-retry-cannot-fix-carries-a-class.md)       | A refusal that a retry cannot fix carries a class                            | accepted |
| [0024](0024-a-replay-compares-only-the-records-own-verdicts.md)        | A replay compares only the record's own verdicts                            | accepted |
| [0025](0025-a-record-member-is-resolved-not-only-named.md)             | A record's member is resolved, not only named                               | accepted |
| [0026](0026-an-artefacts-id-is-the-hash-of-what-it-stores.md)          | An artefact's id is the hash of what it stores                              | accepted |
| [0027](0027-a-record-directory-holds-one-design.md)                    | A record directory holds one design                                          | accepted |
| [0028](0028-a-vcf-writer-emits-only-records-its-readers-admit.md)      | A VCF writer emits only records its readers admit                            | accepted |
| [0029](0029-an-output-writer-creates-its-files-not-writes-through-a-link.md) | An output writer creates its files, not writes through a link          | accepted |
| [0030](0030-a-derived-path-component-is-a-declared-name.md)             | A derived path component is a declared name                                 | accepted |
| [0031](0031-a-named-root-is-normalised-before-a-sibling-is-derived.md)  | A named root is normalised before a sibling is derived from it              | accepted |
| [0032](0032-the-corpus-exclusion-check-reads-the-resolved-directory.md) | The corpus-exclusion check reads the resolved directory                     | accepted |
| [0033](0033-a-cache-and-a-rendered-file-are-declared-names.md) | A cache entry and a rendered file are declared names too | accepted (amended) |
| [0034](0034-an-index-build-declares-every-file-it-writes.md) | A genome index declares every file its build writes | accepted |
| [0035](0035-a-guard-refuses-a-name-a-hit-test-only-reports-one.md) | A guard refuses a name; a hit test only reports one | accepted (amended) |
| [0036](0036-a-nested-closure-is-a-writer-of-its-own.md) | A nested closure is a writer of its own | accepted |
| [0037](0037-the-write-vocabulary-names-every-primitive.md) | The write vocabulary names every primitive that creates a file | accepted |
| [0038](0038-a-depth-the-writer-refuses-is-not-a-depth-the-reader-reports.md) | A depth the writer refuses is not a depth the reader reports | accepted |
| [0039](0039-a-negative-depth-carries-no-confidence.md) | A negative depth carries no confidence, not negative confidence | accepted |
| [0040](0040-a-validator-enforces-the-unit-the-contract-names.md) | A validator enforces the unit the contract names | accepted |
| [0041](0041-a-genotype-is-its-allele-multiset.md) | A genotype is its allele multiset, not its spelling | accepted |
| [0042](0042-a-threshold-is-a-count-not-a-number-to-truncate.md) | A threshold is a count, not a number to truncate | accepted |
| [0043](0043-a-panel-gives-one-call-per-line-and-target.md) | A panel gives one call per line and target | accepted |
| [0044](0044-a-count-has-one-definition.md) | A count has one definition | accepted |
| [0045](0045-a-position-is-a-whole-number-before-the-cast.md) | A position is a whole number before the cast | accepted |
| [0046](0046-a-design-key-names-every-input-the-design-reads.md) | A design key names every input the design reads | accepted |
| [0047](0047-a-search-radius-is-a-whole-number-before-the-cast.md) | A search radius is a whole number before the cast | accepted |
| [0048](0048-a-base-pair-threshold-is-a-whole-number-before-the-cast.md) | A base-pair threshold is a whole number before the cast | accepted |
| [0049](0049-a-worker-count-is-a-whole-number-before-the-cast.md) | A worker count is a positive whole number before the cast | accepted |
| [0050](0050-a-genomic-interval-is-whole-before-the-read.md) | A genomic interval is whole before the read | accepted |
| [0051](0051-a-nucleotide-length-is-whole-before-the-design-grid.md) | A nucleotide length is whole before the design grid | accepted |
| [0052](0052-a-palindrome-count-is-whole-before-the-scan.md) | A palindrome's counts are whole before `findPalindromes()` | accepted |
| [0053](0053-a-sample-selector-names-a-row-it-does-not-round.md) | A sample selector names a row, it does not round | accepted |
| [0054](0054-a-stabilising-mismatch-is-a-whole-distance-inside-the-primer.md) | A stabilising mismatch is a whole distance inside the primer | accepted |
| [0055](0055-a-common-primer-search-names-whole-lengths-gaps-and-anchor.md) | A common-primer search names whole lengths, gaps and anchor | accepted |
| [0056](0056-the-shared-primer-grid-names-whole-lengths.md) | The shared primer grid names whole lengths | accepted |
| [0057](0057-a-lamp-length-is-checked-before-the-swallowed-grid.md) | A LAMP length is checked before the swallowed grid | accepted |
| [0058](0058-a-repeat-scan-names-whole-units-and-copies.md) | A repeat scan names whole units and copies | accepted |
| [0059](0059-an-as-primer-anchor-is-whole-before-the-window.md) | An AS-primer anchor and linked offset are whole before the window | accepted |
| [0060](0060-a-target-window-names-its-whole-locus.md) | A target window names its whole locus before the cut | accepted |
| [0061](0061-a-target-pick-names-its-whole-tuning-counts.md) | A target pick names its whole tuning counts before the scan | accepted |
| [0062](0062-a-target-screen-names-its-whole-window-and-budget.md) | A target screen names its whole window and budget before the grid | accepted |
| [0063](0063-a-palindrome-scan-names-the-same-counts-as-its-fast-sibling.md) | A palindrome scan names the same counts as its fast sibling | accepted |
| [0064](0064-a-terminal-window-is-whole-before-it-is-cut.md) | A terminal window is whole before it is cut | accepted |
| [0065](0065-two-pool-limits-are-whole-base-pair-counts.md) | Two pool limits are whole base-pair counts before the verdict | accepted |
| [0066](0066-an-off-target-seed-length-is-whole-before-it-becomes-an-index.md) | An off-target seed length is whole before it becomes an index | accepted |
| [0067](0067-a-frame-rate-is-positive-and-a-hold-is-whole.md) | A frame rate is positive and finite, a hold is a whole count | accepted |
| [0068](0068-a-position-column-is-whole-in-its-spelling.md) | A position column is whole in its own spelling, and a selector keeps it whole | accepted |
| [0069](0069-a-genbank-location-is-read-whole-or-refused.md) | A GenBank location is read whole or refused | accepted |
| [0070](0070-a-selector-is-resolved-outside-the-data-mask.md) | A selector is resolved outside the data mask | accepted |
| [0071](0071-a-region-bound-is-a-coordinate-before-the-cast.md) | A region bound is a coordinate before the cast | accepted |
| [0072](0072-a-feature-chromosome-is-one-name.md) | A feature chromosome is one name | accepted |
| [0073](0073-a-diagnostic-mask-position-is-whole-in-its-spelling.md) | A diagnostic mask position is whole in its spelling | accepted |
| [0074](0074-a-gt-allele-index-is-whole-in-its-spelling.md) | A GT allele index is whole in its spelling | accepted |
| [0075](0075-a-fixed-input-position-is-whole-before-the-cast.md) | A fixed-input position is whole before the cast | accepted |
| [0076](0076-a-panel-variant-table-position-is-whole-in-its-spelling.md) | A panel variant table position is whole in its spelling | accepted |

## Triage of the 2026-11-26 tool list

Twenty-five tools were proposed for adoption. The verdicts are below; "no call
site" means the repository has nothing that would run it, which is the condition
`CONTRIBUTING.md` refuses (a dependency is accepted when existing code reaches a
caller).

| #  | Tool                        | Verdict         | Reason                                                                                       |
| -- | --------------------------- | --------------- | -------------------------------------------------------------------------------------------- |
| 1  | DSPy                        | Reject          | No prompt anywhere; rubric optimisation has no object to optimise (ADR 0001).                |
| 2  | vLLM / sglang               | Reject          | No model is served; the package runs no inference (ADR 0001).                                |
| 3  | Instructor / Outlines       | Reject          | Nothing is decoded; MCP input is validated against a JSON Schema in R (ADR 0001).            |
| 4  | promptfoo                   | Reject          | No prompts to regress; the gate is `dev/check.R`.                                            |
| 5  | OpenTelemetry + Phoenix     | Reject          | `Rprof` is the profiling standard here (`AGENTS.md`); there is no request or span to trace.  |
| 6  | `targets`                   | Already in use  | `dev/targets/_targets.R` holds artifact freshness; stays dev-only (ADR 0002).                |
| 7  | Letta                       | Reject          | No agent runtime; there are no sessions to persist.                                          |
| 8  | DeepPavlov                  | Reject          | No Russian text; the package processes DNA.                                                   |
| 9  | NLLB-200                    | Reject          | No translation surface.                                                                      |
| 10 | ragas / DeepEval            | Reject          | No RAG and no LLM output to score.                                                            |
| 11 | mcp-use / mcp-hub / FastMCP | Reject          | The server is R; `tests/testthat/test-mcp.R` is its conformance suite (ADR 0004).            |
| 12 | Shared Pydantic registry    | Reject          | The canonical schemas are R: `marker_trace_schema()`, `mcp_tool_specs()` (ADR 0004).         |
| 13 | uv workspaces               | Reject          | No Python runtime, only a dev cross-check script (ADR 0004).                                 |
| 14 | nektos/act                  | Reject          | `dev/check.R` and CI already run the same gate (ADR 0004).                                   |
| 15 | lm-eval-harness             | Reject          | No model to evaluate.                                                                        |
| 16 | COMET-Kiwi                  | Reject          | No translation output.                                                                        |
| 17 | xCOMET                      | Reject          | No translation output.                                                                        |
| 18 | inspect                     | Reject          | No trajectories; there is no agent.                                                           |
| 19 | OpenHands                   | Reject          | Editor-side tool, not a repository dependency.                                                |
| 20 | aider                       | Reject          | Same: the git workflow belongs to the operator, not to the package.                           |
| 21 | AgentOps                    | Reject          | No agents to observe.                                                                         |
| 22 | duckplyr / DuckDB           | Defer           | Dev-only analytics; measured 2026-11-26, `dplyr` wins (ADR 0003).                                        |
| 23 | Quarto                      | Already in use  | `_quarto.yml`, `dev/lecture/`; no change.                                                    |
| 24 | Apertium                    | Reject          | No translation surface.                                                                      |
| 25 | LibreTranslate              | Reject          | No translation surface.                                                                      |

The tools in rows 1–5, 7–10 and 15–21 are not wrong tools. They belong to the
consumer of this package: a pipeline that drives these MCP tools with a model
can optimise its prompts or constrain its decoding there, against the tool
schemas published here. This repository owes that consumer a stable, tested
contract — `tests/testthat/test-mcp.R` — not a copy of the consumer's stack.

## Amendments (2026-11-26)

The three deferred follow-ups from the triage were executed; none changed its
decision, so each ADR keeps `accepted` with a dated amendment at the end:

- [0002](0002-targets-stays-dev-only.md#amendment-2026-11-26-the-trigger-was-measured-and-it-was-not-met) —
  step cost measured; no step nears ten minutes, so `targets` is not widened.
- [0003](0003-duckdb-deferred.md#amendment-2026-11-26-the-ladder-was-run-dplyr-wins-at-every-scale) —
  aggregation ladder run; `dplyr` wins at every scale.
- [0004](0004-mcp-ci-and-cross-project-tooling.md#amendment-2026-11-26-the-schema-is-published-by-operator-decision) —
  `inst/mcp/schema.json` published by operator decision plus a drift test.
| [0077](0077-a-locus-row-and-its-range-bridge-are-whole-in-their-spelling.md) | A locus row and its range bridge are whole in their spelling | accepted |
| [0078](0078-a-plotted-feature-interval-is-whole-in-its-spelling.md) | A plotted feature interval is whole in its spelling | accepted |
| [0079](0079-the-cast-gate-judges-an-interval-too.md) | The cast gate judges an interval, not only a point | accepted |
| [0080](0080-the-gate-checks-the-days-run-metrics.md) | The gate checks the day's run metrics | accepted |
| [0081](0081-a-threshold-is-whole-in-its-spelling-before-the-cast.md) | A threshold is whole in its spelling before the cast | accepted |
| [0082](0082-a-guard-covers-the-cast-it-names.md) | A guard covers the cast it names, not the whole function | accepted |
| [0083](0083-an-external-record-is-judged-before-its-cast.md) | An external record is judged before its cast | accepted |
| [0084](0084-annotation-is-asked-about-the-rows-the-caller-named.md) | Annotation is asked about the rows and bases the caller named | accepted |
| [0085](0085-the-geometry-helpers-judge-their-numbers.md) | The geometry helpers judge the numbers they are built from | accepted |
| [0086](0086-a-frequency-is-a-proportion-before-it-weighs-anything.md) | A frequency weighs nothing until it is a proportion | accepted |
| [0087](0087-a-frequency-ranks-nothing-until-it-is-a-proportion.md) | A frequency ranks nothing until it is a proportion | accepted |
| [0088](0088-a-window-is-judged-before-it-filters.md) | A window is judged before it filters | accepted |
| [0089](0089-a-ranking-target-is-one-number-before-it-ranks.md) | A ranking target is one number before it ranks | accepted |
| [0090](0090-a-strand-is-one-of-two-names-before-it-places-a-primer.md) | A strand is one of two names before it places a primer | accepted |
| [0091](0091-an-amplicon-window-is-a-window-before-it-filters.md) | An amplicon window is a window before it filters | accepted |
| [0092](0092-a-band-gap-threshold-is-a-count-of-base-pairs-before-it-filters.md) | A band-gap threshold is a count of base pairs before it filters | accepted |
| [0093](0093-a-fold-window-is-judged-before-the-amplicon-is-folded.md) | A fold window is judged before the amplicon is folded | accepted |
| [0094](0094-a-recipe-amount-is-judged-before-the-arithmetic.md) | A recipe amount is judged before the arithmetic | accepted |
| [0095](0095-both-dg-adapters-judge-salt-and-temperature.md) | Both dG adapters judge the salt and temperature the same way | accepted |
| [0096](0096-an-impossible-read-count-carries-no-confidence.md) | A read count that cannot be true carries no confidence | accepted |
| [0097](0097-a-recombination-rate-is-one-number-before-it-ranks.md) | A recombination rate is one number before it ranks | accepted |
| [0098](0098-a-temperature-is-above-absolute-zero.md) | A temperature is above absolute zero before either dG engine runs | accepted |
| [0099](0099-a-salt-concentration-is-not-negative.md) | A salt concentration is non-negative before either dG engine runs | accepted |
| [0100](0100-an-annealing-temperature-is-one-number.md) | An annealing temperature is one number before the efficiency is computed | accepted |
| [0101](0101-a-cap-is-a-count-or-inf.md) | A cap is a count or the explicit `Inf`, not a missing value | accepted |
| [0102](0102-a-limit-is-a-two-number-window.md) | An acceptance limit is a two-number window before the design reads it | accepted |
| [0103](0103-a-haplotype-window-is-one-whole-width.md) | A haplotype window is a positive whole width before the template signature | accepted |
| [0104](0104-an-fm-mismatch-budget-is-judged-before-the-mapper.md) | An FM mismatch budget is judged before the mapper | accepted |
| [0105](0105-an-artefact-names-the-scenario-its-caller-states.md) | An artefact names the scenario its caller states | accepted |
| [0106](0106-an-argument-never-read-is-not-an-api.md) | An argument that is never read is not an API | accepted |
| [0107](0107-the-unread-formal-rule-is-a-checked-ledger.md) | The unread-formal rule is a checked ledger | accepted |
| [0108](0108-a-drawn-nonce-leaves-the-callers-stream-alone.md) | A drawn nonce leaves the caller's stream where it found it | accepted |
| [0109](0109-the-rng-roster-names-every-primitive.md) | The RNG roster names every primitive, not a sample of them | accepted |
| [0110](0110-a-dossier-position-is-whole-before-it-is-compared.md) | A dossier position is whole before the record compares it | accepted |
| [0111](0111-the-cast-gate-names-bp.md) | The cast gate names `bp`, a position's third spelling | accepted |
| [0112](0112-a-dossier-chromosome-is-compared-with-its-association.md) | The record's chromosome is compared, not only its base | accepted |
| [0113](0113-a-variant-row-chromosome-is-one-name.md) | A variant-row chromosome selector is one name | accepted |
| [0114](0114-a-chunk-window-is-a-position-before-it-slices.md) | A chunk window is a position before it slices | accepted |
| [0115](0115-a-feature-interval-is-ordered-before-the-table-keeps-it.md) | A feature interval is ordered before the table keeps it | accepted |
| [0116](0116-a-requested-region-is-judged-before-the-request.md) | A requested region is judged before the request | accepted |
| [0117](0117-a-site-class-judges-the-reference-allele.md) | A site class judges the reference allele | accepted |
| [0118](0118-an-allele-roster-is-compared-without-case.md) | An allele roster is compared without case | accepted |
| [0119](0119-a-dead-code-audit-counts-calls-not-words.md) | A dead-code audit counts calls, not words | accepted |
| [0120](0120-an-enzyme-cut-offset-is-whole-in-its-spelling.md) | An enzyme cut offset is whole in its spelling | accepted |
| [0121](0121-a-chromosome-name-that-was-not-given-is-not-a-chromosome.md) | A chromosome name that was not given is not a chromosome | accepted |
| [0122](0122-a-lower-case-sequence-is-the-same-sequence.md) | A lower-case sequence is the same sequence | accepted |
| [0123](0123-a-target-that-names-no-allele-is-refused.md) | A target that names no allele is refused, not dropped | accepted |
| [0124](0124-a-lower-case-oligo-melts-at-the-same-temperature.md) | A lower-case oligo melts at the same temperature | accepted (amended) |
| [0125](0125-a-value-outside-the-allowed-set-is-refused.md) | A value outside the allowed set is refused, not mapped to one of it | accepted |
| [0126](0126-a-target-strand-outside-the-set-is-refused.md) | A target strand outside the set is refused before the orientation is chosen | accepted |
| [0127](0127-a-registered-scheme-is-resolved-in-the-registry.md) | A registered scheme is resolved in the registry, not a static table | accepted |
| [0128](0128-a-character-outside-the-tm-alphabet-is-refused.md) | A character outside the Tm alphabet is refused, not dropped | accepted (amended) |
| [0129](0129-a-haplotype-frequency-is-a-proportion-in-its-spelling.md) | A haplotype frequency is a proportion in its own spelling | accepted |
| [0130](0130-a-coverage-ratio-needs-every-weight.md) | A coverage ratio needs every weight | accepted |
| [0131](0131-a-partial-sum-is-not-a-total.md) | A partial sum is not a total | accepted |
| [0132](0132-an-unknown-frequency-is-answered-not-crashed.md) | An unknown frequency is answered, not crashed | accepted |
| [0133](0133-a-tm-gap-needs-every-measurement.md) | A Tm gap needs every measurement | accepted |
| [0134](0134-a-value-that-was-not-given-is-refused.md) | A value that was not given is refused, not written as `NA` | accepted |
| [0135](0135-an-unknown-base-in-the-anchor-window-is-not-a-match.md) | An unknown base in the anchor window is not a match | accepted |
| [0136](0136-a-file-with-no-records-still-has-its-columns.md) | A file with no records still has its columns | accepted |
| [0137](0137-a-file-that-names-no-record-is-refused.md) | A file that names no record is refused, not read as empty | accepted |
| [0138](0138-a-build-that-wrote-no-files-is-not-a-built-index.md) | A build that wrote no files is not a built index | accepted |
| [0139](0139-a-path-that-does-not-exist-is-not-the-directory-above-it.md) | A path that does not exist is not the directory above it | accepted |
| [0140](0140-a-scan-with-no-hit-still-has-its-columns.md) | A scan with no hit still has its columns | accepted |
| [0141](0141-a-pool-with-no-primer-still-has-its-columns.md) | A pool with no primer still has the columns of a pool | accepted |
| [0142](0142-a-lower-case-oligo-is-the-same-oligo-to-the-run-screen.md) | A lower-case oligo is the same oligo to the run screen | accepted |
| [0143](0143-a-pool-entry-that-was-not-given-is-refused-by-its-name.md) | A pool entry that was not given is refused by its name | accepted |
| [0144](0144-a-pool-entry-the-engine-cannot-read-is-refused-by-its-name.md) | A pool entry the engine cannot read is refused by its name | accepted |
| [0145](0145-a-manifest-that-holds-no-record-is-refused-by-its-path.md) | A manifest that holds no record is refused by its path | accepted |
| [0146](0146-a-crates-metadata-document-is-refused-by-its-path-too.md) | A crate's metadata document is refused by its path too | accepted |
| [0147](0147-every-reader-of-a-written-json-record-names-its-path.md) | Every reader of a written JSON record names its path | accepted |
| [0148](0148-a-feature-table-that-names-no-feature-line-is-refused-by-its-path.md) | A feature table that names no feature line is refused by its path | accepted |
| [0149](0149-a-parallel-backend-that-is-not-one-is-refused-by-its-argument-name.md) | A parallel backend that is not one is refused by its argument name | accepted |
| [0150](0150-a-record-that-is-not-one-is-refused-by-its-argument-name.md) | A record that is not one is refused by its argument name | accepted |
| [0151](0151-a-checks-input-that-is-not-an-assay-is-refused-by-its-argument-name.md) | A checks input that is not an assay is refused by its argument name | accepted |
| [0152](0152-an-empty-dropout-table-keeps-its-documented-columns.md) | An empty dropout table keeps its documented columns | accepted |
| [0153](0153-a-screen-that-keeps-no-row-still-answers-its-columns.md) | A screen that keeps no row still answers its columns | accepted (amended) |
| [0154](0154-a-wobble-guard-is-defeated-by-the-test-it-feeds.md) | A wobble guard is defeated by the test it feeds | accepted |
| [0155](0155-a-weak-terminal-flag-that-cannot-name-its-class.md) | A weak-terminal flag that cannot name its class | accepted |
| [0156](0156-a-template-the-tm-boundary-cannot-read-is-not-a-candidate-primer.md) | A template the Tm boundary cannot read is not a candidate primer | accepted |
| [0157](0157-a-run-is-counted-in-any-case-and-an-unknown-anchor-is-not-zero.md) | A 3' run is counted in the case the template spells, and an unknown anchor is not zero | accepted |
| [0158](0158-a-lower-case-primer-is-measured-not-filtered-out.md) | A lower-case primer is the same primer in the criterion table too | accepted |
| [0159](0159-a-homopolymer-run-is-counted-in-any-case.md) | A homopolymer run is counted in any case, and nothing to count is unknown | accepted |
| [0160](0160-a-drawn-base-is-read-in-the-case-it-was-written-in.md) | A drawn base is read in the case it was written in | accepted |
| [0161](0161-a-lower-case-pair-still-gets-its-near-pass.md) | A lower-case pair still gets its near pass, and the base predicates are a checked roster | accepted |
| [0162](0162-a-base-set-is-a-set-whatever-it-is-called.md) | A base set is a set whatever it is called, and an allele is folded before it becomes a primer base | accepted |
| [0163](0163-a-chunk-variant-is-judged-by-the-reference-it-names.md) | A chunk variant is judged by the reference it names | accepted |
| [0164](0164-a-claim-about-the-build-is-measured.md) | A claim about the build is measured, not remembered | accepted |
| [0165](0165-a-helper-no-body-names-is-removed-or-registered.md) | A helper no body names is removed or registered | accepted |
| [0166](0166-an-engine-availability-question-has-one-answer.md) | An engine availability question has one answer | accepted |
| [0167](0167-an-index-of-records-is-checked-in-both-directions.md) | An index of records is checked in both directions | accepted |
| [0168](0168-a-log-the-days-numbers-come-from-is-read-whole-or-refused.md) | A log the day's numbers come from is read whole or refused | accepted |
| [0169](0169-a-dated-report-counts-the-log-as-of-its-own-day.md) | A dated report counts the log as of its own day | accepted |
| [0170](0170-a-writer-with-no-records-writes-no-record.md) | A writer with no records writes no record | accepted |
| [0171](0171-a-gate-that-matches-a-spelling-matches-its-whitespace.md) | A gate that matches a spelling matches its whitespace | accepted |
| [0172](0172-a-comment-is-not-a-call-site.md) | A comment is not a call site | accepted |
| [0173](0173-an-identical-body-is-a-declared-pair.md) | An identical body is a declared pair, not a rule written twice | accepted |
| [0174](0174-a-check-script-is-run-by-the-gate.md) | A file named `check-` is run by the gate, or it is not a check | accepted |
| [0175](0175-an-unspecified-base-has-no-dg.md) | An unspecified base has no dG | accepted |
| [0176](0176-a-crate-states-the-target-it-designed.md) | A crate states the target it designed, and converts a window before it designs | accepted |
| [0177](0177-a-base-set-predicate-is-read-as-a-call.md) | A base-set predicate is read as a call, not as one spelling of it | accepted |
| [0178](0178-a-position-is-whole-before-every-cast.md) | A position is whole before every cast, not only the one spelled `as.integer()` | accepted |
| [0179](0179-a-writer-that-grows-a-reports-data-rerenders-the-report.md) | A writer that grows a report's data rerenders the report | accepted |
| [0180](0180-a-flag-is-read-as-a-value-not-as-the-text-true.md) | A flag is read as a value, not as the text `TRUE` | accepted |
| [0181](0181-a-bind-of-nothing-is-the-other-spelling-of-a-0x0-answer.md) | A bind of nothing is the other spelling of a 0x0 answer | accepted |
| [0182](0182-a-gate-that-counts-the-days-blockers-asks-for-the-days-row.md) | A gate that counts the day's blockers asks for the day's row | accepted |
| [0183](0183-a-gate-that-cites-a-test-reads-every-spelling-of-the-name.md) | A gate that cites a test reads every spelling of the name | accepted |
| [0184](0184-a-journal-hour-names-its-offset-or-it-is-not-an-instant.md) | A journal hour names its offset, or it is not an instant | accepted |
| [0185](0185-a-name-filter-refuses-a-name-it-does-not-know.md) | A name filter refuses a name it does not know | accepted |
| [0186](0186-a-legend-colour-that-means-failure-is-the-failure-colour.md) | A legend colour that means failure is the failure colour | accepted |
| [0187](0187-a-style-palette-owns-every-colour-the-figure-prints.md) | A style palette owns every colour the figure prints | accepted |
| [0188](0188-an-unknown-scheme-id-is-a-typo-not-a-design-failure.md) | An unknown scheme id is a typo, not a design failure | accepted |
| [0189](0189-an-unknown-exclusion-is-a-typo-too.md) | An unknown exclusion is a typo too | accepted |
| [0190](0190-a-template-carries-code-the-gates-cannot-see.md) | A template carries code the gates cannot see | accepted |
| [0191](0191-a-ledger-entry-must-still-be-about-something.md) | A ledger entry must still be about something | accepted |
| [0192](0192-a-write-is-a-call-with-a-destination.md) | A write is a call with a destination | accepted |
| [0193](0193-a-default-argument-is-a-draw-site.md) | A default argument is a draw site | accepted |
| [0194](0194-a-default-argument-is-code-the-gates-read.md) | A default argument is code the gates read | accepted |
| [0195](0195-a-bare-tibble-is-a-call-not-the-text-of-a-comment.md) | A bare tibble is a call, not the text of a comment | accepted |
| [0196](0196-an-engine-the-path-still-finds-is-not-hidden.md) | An engine the PATH still finds is not hidden | accepted |
| [0197](0197-a-gate-that-reads-a-registry-parses-its-directives.md) | A gate that reads a registry parses its directives, not their spelling | accepted |
| [0198](0198-a-journal-day-is-the-utc-day-of-its-instant.md) | A journal day is the UTC day of the instant it names | accepted |
| [0199](0199-a-green-gate-names-the-artifact-it-read.md) | A green gate names the artifact it read, not the day it looked at | accepted |
| [0200](0200-a-gate-that-judges-a-unit-uses-the-shared-registry.md) | A gate that judges a unit uses the shared registry, not its own copy | accepted |
| [0201](0201-a-tolerated-exception-is-a-roster.md) | A tolerated exception is a roster and is checked in both directions | accepted |
| [0202](0202-an-unevaluated-check-is-not-a-failure.md) | A check that was not evaluated is not a failure | accepted |
| [0203](0203-a-lower-case-pattern-is-looked-up-in-its-own-case.md) | A pattern is looked up in the case it was written in | accepted |
| [0204](0204-a-gate-that-read-none-of-its-subject-is-not-green.md) | A gate that read none of its subject is not green | accepted |
| [0205](0205-a-summary-of-an-evaluation-reads-the-row-status.md) | A summary of an evaluation reads the row status, not the pass column | accepted |
| [0206](0206-a-warning-names-a-failure-not-an-unevaluated-check.md) | A warning names a failure, not an unevaluated check | accepted |
| [0207](0207-an-explanation-reads-the-row-status.md) | An explanation reads the row status, and names a column it did not get | accepted |
| [0208](0208-a-shift-is-named-by-its-verb-not-by-its-scope.md) | A shift is named by its verb, not by its scope | accepted |
| [0209](0209-a-journal-cell-names-a-commit-whatever-markdown-wraps-it.md) | A journal cell names a commit, whatever markdown wraps it | accepted |
| [0210](0210-a-commit-is-named-by-an-abbreviation-of-its-id.md) | A commit is named by an abbreviation of its id | accepted |
| [0211](0211-a-character-default-names-an-argument-only-where-an-accessor-reads-it.md) | A character default names an argument only where an accessor reads it | accepted |
| [0212](0212-the-hand-roll-ledger-reads-the-shared-unit-names.md) | The hand-roll ledger reads the shared unit names | accepted |
| [0213](0213-a-constant-set-is-named-by-the-name-the-assignment-binds.md) | A constant set is named by the name the assignment binds | accepted |
| [0214](0214-a-gate-that-judges-a-unit-reads-the-shared-registry.md) | A gate that judges a unit reads the shared registry | accepted |
| [0215](0215-a-dead-code-ledger-reads-definitions-from-the-registry.md) | A dead-code ledger reads definitions from the registry, callers from text | accepted |
| [0216](0216-a-declared-roster-of-reductions-is-judged-in-both-directions.md) | A declared roster of reductions is judged in both directions | accepted |
| [0217](0217-a-gate-that-cannot-read-its-subject-fails.md) | A gate that cannot read its subject fails; it does not skip | accepted |
| [0218](0218-a-negative-control-runs-on-a-copy.md) | A negative control runs on a copy, and the fix is read back from HEAD | accepted |
| [0219](0219-a-writer-roster-names-the-whole-family-and-judges-outsiders.md) | A writer roster names the whole family, and a writer outside it is a finding | accepted |
| [0220](0220-marker-crate-contract.md) | The marker crate: GWAS loci and a dossier become one reproducible crate | accepted |
| [0221](0221-genome-fetch-and-targeted-phasing.md) | Cached genome fetch and targeted local phasing | accepted |
| [0222](0222-a-degenerate-oligo-melts-at-the-mean-of-its-members.md) | A degenerate oligo melts at the mean of its members | accepted |
| [0223](0223-the-as-stage-gates-its-own-primers-self-complementarity.md) | The AS stage gates its own primer's self-complementarity | accepted (amended) |
| [0224](0224-trap-layers-in-the-plan-grammar.md) | Homolog traps are two layers of the plan grammar | accepted |
| [0225](0225-public-api-is-the-plan-grammar.md) | The public API is the plan grammar; every public export has at most eight arguments | accepted |
| [0226](0226-target-scoped-traps-and-linkage.md) | Traps are target-scoped; the linkage fallback checks the linked target's own traps | accepted |
| [0227](0227-rpa-anchor-score-stays-read-only.md) | The RPA anchor score stays a separate read-only output, never a gate | accepted |
| [0228](0228-discrimination-is-a-contrast-over-an-avoid-set.md) | Discrimination is a contrast over an avoid set | accepted |
| [0229](0229-design-system.md) | A marker system is one entry over alleles, chemistries, context and traps | proposed |
| [0230](0230-a-system-searches-every-declared-range.md) | A system searches every declared range and every chromosome it names | accepted |
| [0231](0231-literature-cases-are-a-validation-contour.md) | A published marker is a case, and a case is a validation contour | proposed |
| [0232](0232-primer-is-a-value-gates-are-the-plan.md) | A primer is a value, a gate is the plan's, and BLAST runs once | accepted |
| [0233](0233-delete-instead-of-deprecate.md) | Delete instead of deprecate | accepted |
| [0234](0234-every-chemistry-reads-the-layer.md) | Every chemistry reads the avoid set, the traps and the haplotypes | accepted |
| [0235](0235-a-range-read-answers-the-whole-genome.md) | A range read answers the whole genome the same way at any chunk size | accepted |
| [0236](0236-eleven-layers-one-direction.md) | Eleven layers, one direction, and every input provably consumed | proposed |
| [0237](0237-sequence-features-constraints-palette.md) | Sequence features are classes, constraints are the grammar, the lab palette is an input | proposed |
| [0238](0238-worked-examples-marker-figures-real-arabidopsis-data.md) | Worked examples and marker figures rest on real cached Arabidopsis data and honest tests | proposed |
| [0239](0239-layered-kasp-3prime-mismatch-evidence.md) | A layered 3'-terminal mismatch evidence model beside Kwok's class | accepted |
