# ADR 0237 — Sequence features are classes, constraints are the grammar, the lab palette is an input

- Status: proposed
- Date: 2026-12-14
- Builds on: ADR 0225 (the grammar is the public API), 0232 (a primer is a
  value, gates belong to the plan, one screen), 0233 (delete, do not
  deprecate), 0234 (every chemistry reads the layer), 0236 (eleven layers, one
  direction, every input provably consumed)
- Related: `marker_tech()`, `design_knobs_for()`, `scheme_designer()`,
  `marker_scheme_gates()`, `pattern_hits_batch()`, `pattern_hits_scan()`,
  `restriction_enzymes()`, `haplotype_cover()`, `haplotype_hits()`,
  `binds_footprint()`, `layer_screen()`, `dev/check-formals.R`,
  `docs/user-api-surface.csv`

## Context

Every chemistry already searches a *kind of sequence element*: KASP searches a
primer footprint whose 3' base reads the allele, CAPS searches a restriction
site, CRISPR searches a PAM plus a spacer, TaqMan searches a probe site, SSR
searches a repeat, dPCR/castPCR search a blocking or partition-defining site.
Each designer implements its own search, its own allowance and its own refusal,
so the same idea is written eleven times with eleven vocabularies.

Three defects this produced, all observed on the wheat Rht-B1 system on
2026-12-14:

- a CAPS design was accepted for a site that does not separate the alleles, and
  the system refused it later with `ok = FALSE` and an *empty* evaluation — the
  refusal had no reason and no numbers;
- the matrix drew a column for a design the system had rejected, so a refused
  design looked equal to an accepted one;
- the design scanned the genome per candidate pair (`in_silico_pcr` inside
  `caps_marker()$confirm()`), 45% of a 45-minute run in `Rsamtools::scanFa`,
  while the system screen scanned the same genome once.

And a laboratory fact that changes the semantics of "not found": the enzyme
palette is finite and owned by the bench, often two to ten enzymes, and it will
not grow to REBASE. A refusal that says "no enzyme separates the REF and ALT
amplicons" collapses three different answers into one:

1. a site exists in the catalogue but not in the palette — buy or borrow it;
2. no site exists in the catalogue — this class cannot do it;
3. a site exists and would work, but the pair is not amplifiable — change the
   class.

Only the first is an acquisition decision, and today it is indistinguishable
from the second.

## Decision

### 1. A feature class is a value, not a code path

```
feature_class(id, kind, source, allowance, state, strand)
  kind        primer_footprint | restriction_site | pam | probe_site |
              motif | repeat | site_pair
  source      literal/IUPAC | a row of a catalogue (REBASE, PAM table, probe
              candidates) | a generator over a window
  allowance   exact | <=1 mismatch | footprint-equal (binds_footprint())
  state       derived from `kind`, not a free field: presence (site, PAM, probe),
              length (repeat, amplicon, indel), interval (read window).  A kind
              that cannot observe a state does not offer it
```

A class answers one question: *does this sequence carry this element, within
this allowance?* It never decides, never orders gates and never scans. A set of
classes (`feature_set`) is the same value repeated: LAMP needs five elements at
once, TaqMan a probe and two primers, and that is a list, not a new type.

### 2. Constraints are the grammar

```
require(feature, over = G)                 cover      every member of G carries it
require(feature, against = T)              exclude    no member of T carries it
require(feature, between = G)              separate   `state` differs between members
require(feature_set, over = G)             joint      a set (LAMP/RPA): all of it at once
```

`G` is a group (alleles, haplotypes, accessions); `T` is the adverse set
(traps, homoeologs, off-target sequences) that ADR 0236 already defines. The
answer is per member, never a boolean:

```
member, feature, present, allowance, state, pass, reason
```

so a refusal names the member and the number: `4D carries the site`, `B1e has
no product at 149 bp`, `cover 3/4`.

`separate` is the existing `system_suite_choose()` criterion expressed over a
class instead of over an amplicon width; `cover` is the existing
`haplotype_cover()` set cover expressed at plan level.

### 3. The palette is an input layer, per class

```
marker_palette(
  restriction_site = c("BamGI", "AlwNI", "BdiSI"),   # isoschizomers folded
  pam              = c("cas12a"),                    # the effector actually owned
  channels         = 2L,                             # fluorescence/tubes
  probe_chem       = "taqman"
)
```

The palette narrows `source`. Three consequences:

- a refusal distinguishes `palette_miss` (a working element exists outside the
  palette, named) from `catalogue_miss` (none exists) from `impossible`
  (element exists, delivery does not);
- the palette travels in the chain and the artefact, because the same site with
  a different palette is a different decision;
- selection gains a sharing axis: one enzyme used by three markers is cheaper
  than three enzymes, exactly like a shared COM primer today.

### 4. The seam is the one that already exists

No new mechanism passes inputs into a scheme. Four existing mechanisms carry
this, and each is a gate, not a convention:

- **designer formals are the contract.** A designer that searches a class takes
  the palette and the class as named arguments; `design_knobs_for()` filters
  caller knobs by those formals and returns the rest as `unsupported`, which
  `marker_solve()` records in `attempts$unsupported` — named, never dropped.
  ADR 0106 with `dev/check-formals.R` forbids an unread formal outright;
- **the registry declares what a scheme can answer.** Positive constraints are
  *routing* capabilities, not post-hoc filters: a scheme whose designer cannot
  honour `cover` must say so in its registry row (`supports = c("separate")`),
  in exactly the shape `GENOME_INDEX_CAPABILITIES` (ADR 0005) uses for
  backends. Routing a `cover` target to a scheme that does not declare it is a
  refusal before the design, never "design it and reject it afterwards". This
  asymmetry is the whole point: **negative** constraints (`avoid`, traps) may
  be read after the design because any candidate can be tested against them;
  **positive** ones decide whether a candidate may exist at all, so only the
  designer can honour them, and lying about it is the crutch this ADR forbids;
- **gates come from the registry, not from the designer.** `cover`, `exclude`
  and `separate` are plan-level gate records with an H/P/S class and a cost,
  beside the shared gates ADR 0232 introduced (`gate_shared()`), so they run
  cheapest-first with the rest;
- **outputs are registered, not free-form.** The member table is a new chain
  entry: `CHAIN_ENTRIES`-registered, represented by every terminal that draws
  it, and `TERMINAL_REPRESENTS` / `dev/terminals.yml` must name a terminal that
  cannot. A field nobody registers fails `dev/check-no-ghost.R` and the chain
  gate, which is how provenance stopped being optional;
- **the typed surface is declared.** `docs/user-api-surface.csv` gains a row per
  class entry point (inputs, output, output_class), and `check-user-api` +
  `check-formals` + `check-mcp-parity` prove the registry matches the code.

The rule that keeps the seam honest, stated once: an input a designer cannot
honour is refused at routing; an input that only constrains the result is read
by the layer screen; nothing is passed twice and nothing is filtered silently.

### 5. One scan, hits cached, verdicts keyed by the palette

`pattern_hits_batch()` already answers any IUPAC pattern set in one pass, and
the screen already de-duplicates and caches per pattern. The palette changes
the *pattern set*, never the number of passes.

- cache key of a hit: `(pattern, subject signature, allowance)` — the palette
  does not enter, because the scan does not depend on it;
- cache key of a verdict: `(hit, palette id)` — the same site with a smaller
  palette is a different answer;
- a design never scans: the deferral of ADR 0236 covers every chemistry, and
  `design_screens == 0` is the invariant that proves it.

### 6. Selection gains two axes, not a rewrite

`system_suite_choose()` already reads a signal vector per candidate and
maximises separation. It gains:

- **coverage**: worst-case over `G` (`cover` is a hard constraint, its shortfall
  is a gate failure, not a penalty);
- **sharing/capacity**: distinct enzymes, channels, tubes — a cost term, the
  same shape as the shared-COM bonus.

No stochastic search, no per-combination screening (ADR 0236 non-goals).

### 7. The report answers the bench's question

Per marker: the class, the element found, the members covered, the traps hit,
the palette used and the misses. When nothing works:

```
no candidate: palette_miss  restriction_site BdiSI separates B1a/B1b, not in palette
no candidate: catalogue_miss restriction_site — no enzyme separates this pair
no candidate: impossible    the amplicon does not form on B1e within 1 mismatch
```

## Does this hold for every chemistry?

| chemistry | class | state compared | constraint that matters | strain |
|---|---|---|---|---|
| KASP | primer_footprint (3' base) | present/absent per allele | separate | none — today's `binds_footprint()` |
| CAPS/dCAPS | restriction_site | site present/absent, fragment width | cover + exclude | dCAPS introduces the site: allowance must subtract the introduced base |
| ARMS | primer_footprint (2 primers) | both arms | joint | two features, one decision |
| HRM | primer_footprint + amplicon | melt difference, not sequence state | separate | the class cannot express "different Tm" alone; the signal owns it |
| TaqMan | probe_site | probe match, single genomic site | cover + exclude | probe and primers are a set |
| dPCR/castPCR | primer_footprint + blocking site | presence, partitions | cover | partition count is a capacity, not a class |
| CRISPR | pam + spacer | cut / no cut | cover + exclude | a guide conserved across alleles is a *region* decision, not a variant one |
| LAMP/RPA | primer_set (F3/B3/FIP/BIP/loop) | all elements at once | joint | needs `feature_set`, not one feature |
| Sanger | read window | read covers the variant | cover | state is "readable", not "present" |
| SNaPshot/duplex | extension primer + channel | peak per channel | cover + capacity | channels are a selection input |
| SSR | repeat | length | separate | `state = length`, not presence |
| InDel-size | amplicon | width | separate | width is already the signal |

Two generalizations are therefore required and are inside this decision, not
outside it: a feature may be a **set** (LAMP, TaqMan, ARMS) and `state` may be a
**length or interval** (SSR, indels, amplicons). Capacity (channels, tubes,
distinct enzymes) belongs to selection, never to the class.

## Non-goals

- no new engines; the scan is `pattern_hits_batch()`, the delivery is the
  existing designers;
- no unified allowance: a restriction site with one mismatch does not cut, a
  PAM tolerates some, a primer footprint is approximate — the class carries its
  own, and mixing them is a defect;
- no automatic acquisition advice beyond naming the palette miss;
- no per-combination genome pass, no caps, no stochastic search;
- no replacement of `avoid`/`traps`: they remain the adverse set; `exclude` is
  the same set read as a positive constraint on a class;
- no public API for classes before one class works end to end.

## Enforcement

- one class end to end first: `restriction_site` + `marker_palette()` +
  `cover/exclude`, because REBASE, `pattern_hits_batch()` and the trap layer
  already exist;
- routing: a `cover`-constrained target sent to a scheme whose registry row
  lacks `supports = "cover"` is refused *before* the design, with the scheme
  and the missing capability named; a test mutates the registry row and the
  routing changes;
- registration: the member table is a registered chain entry, and a terminal
  that cannot draw it must name itself in `dev/terminals.yml` or fail;
- every constraint has a falsifiable test: remove it and the chosen element
  changes; keep it and a member that violates it refuses with its name;
- palette: chosen element ∈ palette; adding an enzyme changes the choice; a
  design that only works outside the palette refuses with `palette_miss`;
- `design_screens == 0` stays true for every chemistry (ADR 0236);
- `dev/check-formals.R`: a class argument a designer never reads is a failure,
  not a promise;
- `docs/user-api-surface.csv` gains the class and palette entries with typed
  inputs and outputs, and `check-user-api` proves the registry matches the code.

## Consequences

- refusals become actionable: a lab decision (buy one enzyme) is separated from
  a design decision (change class);
- the eleven searches share one vocabulary, so a new chemistry adds a class
  mapping and a signal, not a search;
- the risk is scope: the classes are cheap only because the scanner, the cache
  and the trap layer already exist. Building the grammar before the first class
  works would be architecture without a test.
