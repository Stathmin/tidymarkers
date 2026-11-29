# 0166 — An engine availability question has one answer

- Status: accepted
- Date: 2026-11-29
- Found by: night shift, ZV227
- Builds on: ADR 0134 (a value that was not given is refused), ADR 0161 (a
  lower-case pair still gets its near pass), ADR 0165 (a helper no body names is
  removed or registered)

## Context

Two decisions in this tree already turned on the same mechanism: the same
question answered in more than one body drifts, and the drift is silent until a
reader disagrees with a writer. ZV225 found it for `has_bowtie()` (a probe no
body called), ZV226 for the bowtie *flag* (`specificity_backend()` asked the
`PATH` binary while `capabilities()` asked the package). Both were fixed by
routing readers through one probe.

The bowtie pair was the visible member, not the only one. After ZV226 three
other availability answers were still written twice:

| question | copy 1 | copy 2 |
|---|---|---|
| is the indexed scan usable? | `R/marker_core.R` — `requireNamespace("rBLAST") && has_blast()` | `R/marker_specificity_policy.R` — `has_blast() && isTRUE(requireNamespace("rBLAST"))` |
| is a BWA scan usable? | index branch of `specificity_backend()` — `nzchar(Sys.which("bwa"))` | fallback branch of the same call — `nzchar(Sys.which("bwa"))` |

The BWA pair is the sharp case: both copies sit in one function, so a future
edit to one branch (say, a PATH-aware resolver, when a wrapper lands) makes two
capability tables from the same call disagree about the same machine. The blast
pair is the same rule written in two files, which is how the bowtie pair started.

## Decision

A capability flag is computed by one probe and read, never restated.

- `blast_available()` in `R/marker_scan.R` is that probe for the indexed scan:
  the binary through `has_blast()` *and* the wrapper through `requireNamespace()`.
  `marker_engines()$specificity$capabilities$blast` and both branches of
  `specificity_backend()` read it.
- `bwa_available` is not a name: BWA has no wrapper in this package, so the flag
  is the binary on `PATH`, asked once per `specificity_backend()` call and reused
  by both branches. A helper is not warranted while one call asks it twice.
- The probe stays internal (`@noRd`): the exported answer is the capability
  table, not the mechanism that fills it.

The regression test asserts the identity, not the value: both backend branches
and the registry flag must be identical to `blast_available()` and to
`nzchar(Sys.which("bwa"))` on whatever host runs the suite. A host with BLAST+
installed and rBLAST missing therefore reddens the test if any reader answers
`TRUE`.

## Consequences

- A verifier asking the registry and a caller reading the backend can no longer
  get different answers about one engine on one machine.
- The probe is the place where a renamed package, a version floor or a
  `PATH`-aware resolver lands. Every reader follows it in the same commit.
- The flag still answers a *machine* question, not a *genome* question: a bowtie
  index reports `blast = TRUE` when BLAST+ is installed, because that table
  describes what the package can run, not what this index carries. The declared
  strategy is the genome-level answer (`specificity_backend()$engine`), and the
  two are documented apart.

## What this does not decide

- It does not make engine availability a gate. A missing engine is still a
  reported `FALSE`, never a refusal, except where a stage cannot run without it
  and says so by name.
- It does not fold `has_blast()` into `blast_available()`: the binary and the
  wrapper are separate questions and `marker_blast_index()` needs the first to
  give its install hint.
- It does not cover engine *versions* (`marker_engine_versions()` has its own
  memo and one resolver, `blast_bin()`).
