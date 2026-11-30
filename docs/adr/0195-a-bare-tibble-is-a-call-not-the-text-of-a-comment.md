# ADR 0195 — A bare tibble is a call, not the text of a comment

- Status: accepted
- Date: 2026-11-29
- Related: ADR 0171, ADR 0172, ADR 0181, ADR 0190, ZV232, ZV241, ZV260

## Context

`dev/check-empty-schema.R` judges two things: a function that answers a bare
`tibble::tibble()` (a 0x0 table with no columns) and a function that keeps a
`NULL` fallback on what `list_rbind()`/`bind_rows()`/`map_dfr()` produced. The
second rule reads the syntax tree. The first read the **text** of each block: it
split `R/*.R` into `name <- function` blocks by line and ran
`grepl("tibble::tibble\\(\\s*\\)", block_text)`.

ADR 0172 set the rule for the rest of `dev/` one gate down: "a comment is not a
call site". `check-dead` counts calls after comments are stripped, and nobody
revisited this gate. Measured on `main` at `828b78c5~1` with one probe file in
`R/`:

| probe | what it holds | gate answer |
|---|---|---|
| `probe_comment_site` | a body comment `# this used to answer tibble::tibble()` and a `tibble(a = x)` | `fail undeclared 0x0 answer: probe_comment_site()` |
| `probe_string_site` | a message `"a bare tibble::tibble() would lose the columns"` and a `tibble(a = x)` | `fail undeclared 0x0 answer: probe_string_site()` |
| `probe_real_empty` | `function(x) tibble::tibble()` | `fail` (correct) |
| `probe_default_empty` | `function(x, out = tibble::tibble()) out` | not reported (the tree was not read) |

The first two are false alarms: the gate demanded a ledger row, with a reason,
for a sentence. The fourth is the mirror case — a default argument is evaluated
on every call (ADR 0194), so its 0x0 answer is exactly what the rule is about,
and the line split never parsed it.

The cost is the wrong direction for a gate: a writer of a comment has to invent a
justification, and the roster stops describing the code.

## Decision

`empty_sites()` reads the parsed block, not its text. `answers_empty()` walks the
tree for a zero-argument call named `tibble()` — the namespaced and the bare
spelling are the same call — and walks each formal's default before the body, so
a default answer is a site. A comment and a string constant carry no call, so
they are not sites.

The block splitter stays line-based: it only decides **which function** a site
belongs to, and a definition the splitter does not see is a separate question
(ADR 0171 handled the whitespace spellings of the call itself).

The self-test now names each spelling: `empty_answer`, `space_spelling` and
`newline_spelling` (the ZV232 spellings), `default_answer` (a default argument),
and `commented`/`messaged` (prose that is not a site).

## Consequences

- A comment or a message that names the 0x0 answer no longer needs a ledger row;
  the roster lists code again.
- A default argument that answers a bare `tibble()` is judged, like every other
  default-argument rule in `dev/` since ADR 0194.
- The bare `tibble()` spelling is judged too. `R/` has none, so the live count is
  unchanged (5 sites, 5 registered).
- Cost: a block whose text does not parse is not read. The tree scan answers
  `FALSE` for it, as `dead_fallbacks()` already did; a file that does not parse
  fails the package build first, and the gate says nothing about that file.
- The gate no longer reads a template: `glue("... {tibble::tibble()} ...")`
  evaluates the call but its text is a string constant. No site in `R/` is
  written that way; a template reader is ADR 0190's subject, and this gate does
  not yet ask for one.
