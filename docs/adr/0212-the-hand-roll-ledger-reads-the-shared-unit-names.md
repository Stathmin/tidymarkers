# ADR 0212 — The hand-roll ledger reads the shared unit names

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0194, ADR 0197, ADR 0200, ZV264, ZV281

## Context

`dev/check-handrolled.R` asks two questions in both directions: is every
heuristic hand-roll registered, and does every registry row still name a
function in `R/`. ADR 0200 settled the rule for the first question — a gate that
judges a unit uses `dev/template-code.R`, not its own copy — and ZV264 made the
shared registry name a quoted binding (`"+.probe" <- function`) as the binding,
not `<anonymous>`.

This gate was named in ADR 0200 as one of the gates that *sources* the shared
registry, and it did: `hits` and `bodies` came from it. The private copy
survived one level below, in the function that produced both:

```r
if (!is.name(expr[[2]]) || !is.call(expr[[3]])) next
if (!identical(expr[[3]][[1]], as.name("function"))) next
out[[as.character(expr[[2]])]] <- paste(deparse(expr[[3]]), collapse = "\n")
```

A probe over a synthetic file with four definitions —

```r
"+.probe" <- function(a, b) chartr("ACGT", "TGCA", a)
probe_null <- function(p) NULL
probe_default <- function(x = chartr("ACGT", "TGCA", x)) x
probe_plain <- function(a) chartr("ACGT", "TGCA", a)
```

— answered:

```text
private reader: probe_null, probe_default, probe_plain   (misses +.probe)
private hits:   probe_default, probe_plain
shared units:   +.probe, probe_null, probe_default, probe_plain
```

Two answers follow from the missed name, both wrong in the same direction:

- a hand-roll written in a quoted binding is `names(hits)`-invisible, so
  `unregistered <- setdiff(names(hits), symbols)` cannot fire on it;
- a `justified` row naming `"+.probe"` is `absent` from `names(bodies)`, so a
  correct ledger entry is reported as "names no function" — loud, but
  unfixable by name.

The live tree has neither case, which is exactly why the private reader
survived: the numbers agree until the day a method hand-rolls something.

## Decision

1. The gate sources `dev/template-code.R` and deletes `is.name()`-shaped reading;
   `r_functions()` becomes the shared `r_definitions()` with the gate's own
   scope filter (top-level units only, `parent/child` and `<anonymous>`
   dropped), deparsed whole.
2. It deparses the whole definition, not `[[3L]]`, so a default argument — code
   that runs — is still scanned (ADR 0194).
3. The self-test writes a temporary file with a quoted binding and asserts the
   reader names it and the scanner hits it; a reader that went back to bare
   symbols fails on every run instead of answering "all registered".

## Consequences

- Live answer unchanged: `ok   7 registered hand-roll(s); 7 heuristic hit(s)
  all registered`, and the unit names match the shared registry's.
- A quoted binding's hand-roll now reaches the ledger and can be registered; a
  correct `justified` row on such a name is no longer called absent.
- `grep -rn "is.name(expr\\[\\[2\\]\\])" dev/` no longer finds a unit reader.
- Cost: the parse is the one `r_definitions()` already does per gate; the
  `deparse` is per definition, as before.
