# ADR 0196 — An engine the PATH still finds is not hidden

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0172, ADR 0181, ZV232, ZV261, ZV262

## Context

`dev/check-examples-noengine.R` exists for the one CI leg this host cannot
emulate: the macOS runner installs BLAST+ only, so OligoArrayAux is absent there
and an Rd example that reaches the engine stops `R CMD check`. The gate's
promise, in its own header, is "an example that reaches the engine is a
failure". It delivered that promise by hiding the resolver:

```r
assignInNamespace("oligoarrayaux_paths", function() NULL, ns = "tidymarkers")
```

That is not the same thing as removing the engine. The dG helper in
`R/marker_core.R` reads

```r
exe <- if (is.null(paths)) Sys.which(bin) else fs::path(paths$bin, nm)
```

so a resolver that answers `NULL` sends it to `Sys.which()`, and the documented
local environment puts `.tools/bin` on `PATH`. Measured on `main` at `9d2ef6ba~1`
with the gate's own setup (`pkgload::load_all(".", helpers = FALSE)`, resolver
hidden, documented `PATH`/`UNAFOLDDAT` exported):

| measurement | answer |
|---|---|
| `Sys.which("hybrid-min")` | `/root/development/tidymarkers/.tools/bin/hybrid-min` |
| `oligo_dg()` on a 20-mer pair | `0.414` (a real dG) |
| the same gate run with one probe Rd whose example calls `oligo_dg()` | `ok all 213 examples run without OligoArrayAux` |

The probe example printed `0.414` and the gate passed it: on this host the gate
ran every example **with** the engine while claiming to run them without it.
The macOS leg had no such luck, which is why the gate exists.

There is a second half. Once the engine directory is genuinely off `PATH`, an
engine-reaching call does not error — it warns once per session
(`session_once("oaa_missing_<bin>")`) and answers `NA`. A gate that only counts
errors therefore still passes a probe that reached the engine, and because the
warning is once per session, only the alphabetically first offending example
would ever be named. Measured after taking `.tools/bin` off `PATH`:

| probe state | gate answer |
|---|---|
| resolver hidden, engine on `PATH` | `ok all 213 examples` (probe printed `0.414`) |
| resolver hidden, engine off `PATH`, errors only | `ok all 212 examples` (probe printed `NA`) |
| engine off `PATH`, warning counted, hints reset per example | `Error: 1 of 213 … zz-probe-noengine: reaches the engine` |

## Decision

The gate removes the engine instead of disguising it:

1. It resolves the engine once, then drops that directory from `PATH` for the
   length of the run (restored on exit), and only then hides the resolver.
2. An example fails if it errors **or** if it emits the `OligoArrayAux` warning:
   the warning is the only signal that a call reached the engine and answered
   `NA`.
3. The gate clears the `oaa_*` keys of `.marker_state$hints` before each
   example, so the once-per-session warning names every offending example, not
   the first one.
4. Six examples whose **only** call is the documented design/QC function reach
   the engine and tolerate its absence that way (`assemble_primer_assay`,
   `design_lamp_marker`, `design_rpa_marker`, `design_snapshot_marker`,
   `marker_tubes`, `primer_set_compatibility`). Wrapping that one call in
   `\dontrun{}` would delete the example, so they are named in the gate's
   `tolerated` table with that reason, and the gate reports their count. Whether
   each should gain an engine-free path is ZV262.

## Consequences

- The gate can fail for the reason it was written for. A probe Rd that calls
  `oligo_dg()` is reported by name; deleting the probe returns the gate to
  green with `(6 reached it and answered NA: …)`.
- The gate's answer no longer depends on whether the operator's `PATH` happens
  to carry `.tools/bin`, which every documented command does.
- The `tolerated` table is a hand-kept list, deliberately: it names examples
  whose documented subject is a call that needs the engine, and each entry is a
  decision (ZV262), not an exemption from a rule.
- An example that reaches the engine through a path neither the resolver nor
  `PATH` knows about is still invisible to this gate; the warning criterion
  covers every route the package actually uses.
