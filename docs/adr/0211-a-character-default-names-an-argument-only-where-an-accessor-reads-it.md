# ADR 0211 — A character default names an argument only where an accessor reads it

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0011, ADR 0194, ADR 0200, ZV280

## Context

`dev/check-mcp-parity.R` is the user-facing MCP contract: every tool's schema
must agree with what its handler reads. It read that "what the handler reads"
with a private walker, and the walker had three spellings of the same mistake —
it judged the code by its own reading of the code:

1. **A helper was its body.** `helpers[[nm]][[3L]]` skipped the formals, so an
   accessor call written in a default argument was never followed, although a
   default runs before the body on every call (ADR 0194).
2. **A definition was a bare symbol.** The top-level walker required
   `is.symbol(e[[2L]])`, so a helper bound with a quoted name was invisible —
   the same defect ZV264 fixed in `dev/template-code.R`.
3. **A character default was an argument name.** The walker added every
   `is.character` default to the read set:
   `defaults <- unlist(formals[vapply(formals, is.character, logical(1))], ...)`.
   That is right for exactly one shape, `mcp_primers(args, name = "primers")`,
   where the formal is handed to an accessor as its key:
   `mcp_named_chr(args, name)`. It is wrong for a constant default used for
   anything else: `function(args, kind = "primer")` would be reported as
   reading an argument called `primer`, and the gate would demand `primer` in
   the schema.

The live tree hides the third mistake because no current helper has a literal
character default, and it hides the first because every accessor call in a
helper today sits in a body. Removing the shortcut alone regresses the ledger:
`primer_set_compatibility` drops from 3 typed arguments to 2 and `dimer_thermo`
from 1 to 0, both with "required argument never read by the handler: primers".
So the shortcut was load-bearing, and the rule it stood in for had to be
written down.

## Decision

1. The gate sources `dev/template-code.R` and deletes its private reader. A
   helper is a unit: `handler_helpers()` runs `collect_units()` over
   `inst/mcp/tools.R`, so a quoted binding is named like any other, and a
   handler closure is converted to its definition call before `unit_code()`.
2. `collect_calls()` follows a helper through `unit_code()`, which reads the
   defaults before the body, so an accessor in a default is read.
3. A character default counts only when its formal is used as the key symbol —
   the third argument — of an accessor call (`mcp_arg`, `mcp_int`, `mcp_chr`,
   `mcp_named_chr`, `mcp_num`) somewhere in the helper's code:
   `accessor_key_symbols()` finds the keys, `helper_key_defaults()` keeps the
   defaults whose formal is one.
4. The gate's self-test plants one probe per reading: an accessor in a default
   (`"from_default"`), a quoted helper (`"quoted_arg"`), a helper key default
   (`named(args, key = "primers")` → `"primers"`), and a constant default that
   is not a key (`kind = "primer"`, which must not be read).

## Consequences

- The live answer is unchanged: 39 `ok` lines, every per-tool typed-argument
  count identical to the pre-change run (`/tmp/opencode/mcp-parity-0.log`
  against `-1.log`).
- A literal default can no longer invent an argument name, and an accessor in a
  default can no longer be missed; the self-test fails if either reading
  regresses.
- The gate still has no opinion on a key assembled at run time
  (`paste0("primers", "")`); that is a static limit, not a spelling.
- Cost: one extra parse of `inst/mcp/tools.R` through the registry, the same
  parse the private walker did.
