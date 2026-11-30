# ADR 0217 — A gate that cannot read its subject fails; it does not skip

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0172, ADR 0173, ADR 0191, ADR 0204, ADR 0214, ZV286

## Context

Ten ledger gates under `dev/` open with the same guard:

```r
if (!requireNamespace("yaml", quietly = TRUE)) {
  message("skip (yaml not installed)")
  quit(status = 0L)
}
```

Each of those gates judges a roster read from a YAML ledger (`dev/case.yml`,
`dev/casts.yml`, `dev/dead.yml`, `dev/empty-schema.yml`, `dev/formals.yml`,
`dev/handrolled.yml`, `dev/missing.yml`, `dev/rng.yml`, `dev/unused.yml`,
`dev/writers.yml`). Without `yaml` they judged nothing and reported success, so
`dev/check.R` counted ten green steps over an unread ledger.

`yaml` is not named in `DESCRIPTION` at all; on this machine it arrives inside
the R site library as somebody else's dependency. R does not need it to run the
package, and a contributor whose library lacks it gets a green gate.

Measured: with a stub `requireNamespace()` answering `FALSE`,
`dev/check-missing.R` printed `skip (yaml not installed)` and exited **0** —
the gate's own success status — and `dev/check.R` carried on. After the change
the same probe exits `1` with `yaml is not installed: the ledger gate would
judge nothing`.

## Decision

A gate that cannot read its subject stops. The skip path becomes:

```r
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("yaml is not installed: the ledger gate would judge nothing")
}
```

`dev/check.R` also refuses a script that carries a skip message at all, in its
"gate script ledger" step: the textual `message("skip` is the tell, and a gate
may not reintroduce one. The self-test plants a skip line and a `stop()` line,
so a scanner that stopped matching fails.

## Consequences

- A missing ledger dependency is now a red gate with a reason, not a quiet pass.
- The same applies to future gates: "cannot judge" is not a passing state, and
  the ledger step enforces it without naming each file.
- The dev dependency stays undeclared in `DESCRIPTION`: it is a tools-only
  requirement, and the gate now states the requirement when it is unmet.
  `dev/install-deps.R` is the place a contributor installs it from, and it now
  names `yaml` among the dev tools it installs.
