# A warn names its reason: the Omsk 42 warns classified

Task: **T-VERDICT-REASON** (sprint 2026-11-30), branch
`t-verdict-reason-2026-12-09`, base `7265cd18`. Date: 2026-12-09.

## The defect

The Omsk KASP report for commit `284364b` (Discussion #2,
`kasp_pass_warn_report.html`) has **42 `warn` rows of 49 markers**, and **12 of
those 42 have `n_fail = 0` and `n_unknown = 0`**. The summary table cannot say
why: the cause lived only in the free-form `note`, which the report does not
print. In `R/marker_object.R` any assembly warning raised `pass` to `warn` and
appended its text to `note`, but left `n_fail = 0`. A build warning therefore
looked exactly like a pass in the machine columns, and a report could not tell
it apart from a failed check, an unevaluated check or a trap hit.

## The contract

`design_kasp_markers()` appends two columns to the per-locus report:
`reason` (one sentence) and `reason_kind`, a closed vocabulary:

| `reason_kind` | Means | Invariant |
|---|---|---|
| `checks` | a real acceptance check failed | `n_fail > 0` |
| `offtarget` | every failed check is an off-target one | `n_fail > 0` |
| `build_warning` | the assembly warned, no check failed | `n_fail = 0`; warning text in `reason` |
| `unevaluated` | a check could not run | `n_unknown > 0` |
| `trap` | a homolog trap moved the verdict | `homolog trap` in `reason` |

and the global invariant `verdict != "pass"` implies a non-empty `reason`; a
`pass` carries `NA` in both columns. Precedence is the decisive cause: failed
checks beat unevaluated ones, and a trap that changed the verdict beats a build
warning. `marker_design_summary()` projects `marker`, `verdict`, `n_fail`,
`n_unknown`, `reason_kind`, `reason` so a report prints the cause instead of
guessing it.

`error` and doomed rows now report `n_fail = 0`, `n_unknown = 1`,
`reason_kind = "unevaluated"` (previously `NA`/`NA`) so the invariant holds on
every row: the design threw or produced no candidate, so one unit was not
evaluated, and nothing failed.

## Evidence 1: the 12 Omsk zero-zero warns

Source: the attached report of Discussion #2,
`https://github.com/user-attachments/files/36093731/kasp_pass_warn_report.html`
(commit `284364b`). The report lists 49 markers: 7 `pass`, 42 `warn`, no
`fail`/`unknown`/`error`. Re-reading each marker's `Проверки` (Checks) block:

- **30 warns** have `n_fail > 0`: a failed check, `reason_kind = "checks"`.
- **12 warns** have `n_fail = 0`, `n_unknown = 0`, and an assembly-warning
  bullet instead of a failed-check bullet. All 12 have `Попаданий 0`
  (trap hits 0), so none is a trap. They are `build_warning`.

| marker | assembly warning (first bullet) |
|---|---|
| `SPRING_1B_465340928_C_G` | returned the least-bad after relaxing some: COM Tm below the AS Tm |
| `SPRING_3B_702944779_A_G` | returned the least-bad after relaxing some: COM Tm below the AS Tm |
| `WINTER_2B_795238489_T_C` | AS primer overlaps 1 other variant; returned the least-bad: COM Tm below the AS Tm |
| `WINTER_2D_37541379_G_C` | returned the least-bad: amplicon outside the accepted length window; known variant under the COM footprint |
| `WINTER_3A_730850815_T_C` | top-ranked pairing failed genome-level checks; kept the next clean one (17 of 43 screened) |
| `WINTER_3B_43293045_A_G` | AS primer overlaps 2 other variants; returned the least-bad: COM Tm below the AS Tm |
| `WINTER_6D_495245164_A_G` | returned the least-bad after relaxing some: COM Tm below the AS Tm |
| `WINTER_7B_751194483_C_T` | returned the least-bad: COM Tm below the AS Tm; known variant under the COM footprint |
| `SPRING_7D_488602352_G_A` | returned the least-bad: COM Tm below the AS Tm; amplicon outside the accepted length window |
| `SPRING_7D_488602434_G_C` | top-ranked pairing failed genome-level checks; kept the next clean one (24 of 30 screened) |
| `SPRING_7D_488602662_C_G` | returned the least-bad after relaxing some: COM Tm below the AS Tm |
| `WINTER_6D_495353880_A_G` | returned the least-bad after relaxing some: COM Tm below the AS Tm |

Under the new contract all 12 become `reason_kind = "build_warning"` with
`n_fail = 0` and the warning text in `reason`; the other 30 become `"checks"`
with `n_fail > 0`. **42 of 42 warns are explained; 0 remain unclassified.**

The 7D/Dough cluster is untouched: the report has 10 `Dough_tenacity_mm` rows,
9 `warn` and 1 `pass`; 3 of the 9 (distinct loci at discrimination 0.633-0.634)
are among the zero-zero build warnings above, while the 6 with `n_fail > 0`
remain `checks`. No threshold or design class changed.

## Evidence 2: local deterministic fixtures

`Rscript dev/test.R 'verdict-reason|batch|scenario-j2'` (209 pass, 0 fail,
1 external-cross-check skip) plus the 15-fixture sweep on
`snp_fixture(600, seed)` shows the same three-way split without the 14.7 Gb
wheat genome:

| fixture | verdict | `n_fail` | `n_unknown` | `reason_kind` |
|---|---|---|---|---|
| seed 2, SNP at 300 | `warn` | 1 | 1 | `checks` (`COM Tm >= AS Tm`) |
| seed 8 | `warn` | 1 | 0 | `checks` (`inverted repeat (arms>=4, loop<=6)`) |
| seed 3, 7, 9, 11 | `warn` | 0 | 0 | `build_warning` (`No assay cleared every hard constraint; returned the least-bad...`) |
| seed 4, 5, 13-15 | `unknown` | 0 | 1 | `unevaluated` (`AS 3' mismatch base pair`) |
| seed 6, 10, 12 | `pass` | 0 | 0 | `NA` / `NA` |
| seed 6 + mutated COM trap, `trap_policy = "reject"` | `fail` | 1 | 0 | `trap` (`homolog trap: COM hits homolog H1`) |
| bad locus (`pos = 5`) | `error` | 0 | 1 | `unevaluated` (the `locus_row()` message) |

The tests cover the three required fixtures (build warning, failed check, trap
hit), the mixed batch (checks + unevaluated + error), the real `pass` (no
reason), `marker_design_summary()` shape/equivalence and its rejection of a
report without `reason`. The invariant helper runs on every row of every one of
those reports.

## What changed

- `R/marker_object.R`: `verdict_cause()` (one place for the precedence),
  `reason`/`reason_kind` in the row schema, the build-warning post-block, and
  `marker_design_summary()`.
- `tests/testthat/test-verdict-reason.R` (new), plus the schema and reason pins
  in `test-batch.R` and `test-scenario-j2.R`.
- `man/` regenerated (new `marker_design_summary.Rd`; the `design` family
  cross-references in the other design pages), `NAMESPACE` export.
- Public API inventory: 174 exports, 230 CSV rows, 175 graph nodes, 918 edges;
  counts updated in `ROADMAP.md`, `docs/plans/2026-11-27-integration-3day.md`,
  `docs/user-api-surface.md`.
- `NEWS.md`, `ROADMAP.md` completion note, `docs/INDEX.md` link.

The public numbers **213 (T4) and 216 (criteria)** are unchanged: no criterion,
threshold or design class was edited. The 7D cluster is not touched.

## Gate

`Rscript dev/check.R --full` on branch `t-verdict-reason-2026-12-09`
(`7265cd18` + this change), with the R 4.6.1 prefix from `AGENTS.md` and
`TMPDIR` on the workspace disk: exit status 0, **all checks passed**, and
`R CMD check` reports `Status: 3 NOTEs` that the gate classifies as clean.
The notes are environmental, not code: the check runs inside a git worktree, so
CRAN flags the hidden `.git` directory, and several examples take longer than
5 s. No ERROR, no WARNING, no test failure. `checking tests ... SKIPPED` is the
gate's own `--no-tests`: step 7 already ran `dev/test.R --full` against the same
tree, and the focused runs are recorded above. CI still runs the suite inside
`R CMD check`.
