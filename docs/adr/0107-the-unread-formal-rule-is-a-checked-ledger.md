# 0107 — The unread-formal rule is a checked ledger

- Status: accepted
- Date: 2026-11-28
- Supersedes: none
- Builds on: [ADR 0106](0106-an-argument-never-read-is-not-an-api.md) (an
  argument that is never read is not an API), [ADR 0035](0035-a-guard-refuses-a-name-a-hit-test-only-reports-one.md)
  (a roster is a checked ledger, not a memory)

## Context

ADR 0106 removed four formals that no body read: `in_silico_pcr(pam)`,
`marker_replay(tolerance)`, `lamp_paired_set(fip)` and `warn_near_pool(rev)`.
Each was found by a one-off scan of `formals()` against `deparse(body())`. The
scan lived in `/tmp/opencode/` and was never committed, so the next function
that accepts an argument and reads nothing is invisible again.

The rule is not obvious to a scanner. The first pass over `R/` reported 150
"unread" formals, and almost all were read — just not as symbols:

- `abort_msg("`{arg}` must be one or two increasing numbers")` reads `arg`
  through a cli/glue template; the body contains the name only inside a string.
- `UseMethod("capabilities")` reads the object through dispatch, so a generic's
  body may never mention it and it is still read.
- `vec_ptype2()`/`vec_cast()` methods must declare `x`, `y` and `to` for vctrs
  to dispatch, even when the method returns a constant.
- `marker_map_*(scheme)` exists so `marker_map_spec()` can forward one argument
  list to every scheme method; the class picks the method, so a leaf reads only
  the geometry its own scheme needs.
- `design_duplex_marker()` is a documented no-op adapter for the scheme
  registry: it accepts the design signature and returns `NULL` by contract.

A gate that ignored these shapes would either be red on every run or would have
to disable itself for most of `R/`. A gate that silently accepts them would
miss the class it exists for.

## Decision

`dev/check-formals.R` scans every top-level function in `R/` and fails when a
formal is not read. A formal counts as read when the body names it as a symbol
(including a default that reads it) or interpolates it in a cli/glue template
(`{name}`, `{.pkg {name}}`). The script skips `...`, S3 units whose body calls
`UseMethod()`/`NextMethod()`, and `x`/`y`/`to` in `vec_*` methods, because the
language owns those arguments.

The remaining unread formals are registered in `dev/formals.yml` with a reason:
the interface arguments of `marker_map_*`, the three default methods that name
an object they do not read, and the duplex no-op adapter. An entry may use an
exact `symbol` or a `pattern` over unit names; an entry that no longer matches
an unread formal fails as stale, so the ledger cannot outlive the reason.

The gate runs as step `2b3b` in `dev/check.R`, next to the writer and cast
rosters, and carries a built-in self-test on every run: a scanner that stopped
matching a symbol, a template, a default or a vctrs protocol would fail its own
fixture before it judged `R/`.

## Consequences

- A new exported or internal formal that nobody reads fails the gate with its
  `unit|formal` key and the instruction to remove it or justify it. The fix is
  a removal or a one-line ledger entry, never a weakened check.
- The ledger is five entries for 22 formals, because the mapper interface is one
  pattern, not fifteen copies. A new mapper method needs no new entry; a mapper
  method that reads `scheme` makes the pattern entry stale and is reported.
- The scan is deliberately a heuristic: a name that appears only as a named
  argument (`foo(x = 1)`) counts as read, and a formal shadowed by a local
  assignment counts as read. Those are false negatives; the class this gate
  closes is "the body never mentions the value at all".
- `dev/formals.yml` is not generated: each entry names a deliberate interface,
  which is a decision a script cannot derive.

## Rejected alternatives

- **Keep the one-off script.** It found the four cases, but nothing repeats it;
  ADR 0035 already rejected a roster that is remembered rather than checked.
- **Global name allowlist (`x`, `to`, `engine`, `scheme`).** It would hide a real
  dead `engine` in any non-generic function and still miss the next novel name.
  The exemptions are keyed to the construct (`vec_*`, `UseMethod`) or registered
  per unit.
- **Remove `scheme` from every `marker_map_*` method.** True (the method does not
  read it) but it breaks the one-signature-forwarding contract of
  `marker_map_spec()` and touches fifteen files for no behavioural gain. The
  ledger states the interface instead.
- **Runtime tracing of formals (`trace()`/promises).** It would need every path
  exercised by the test suite, so an untested branch would look dead, and a
  never-called function would pass by never running.
