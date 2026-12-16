# Deprecated archive (frozen, not API)

This directory holds the retired soybean/locus crate and legacy panel
orchestrator (`marker_locus_crate()`, `marker_locus_dossier()`,
`marker_design_panel()`, `marker_crate(gwas=...)`, legacy validation/benchmark
scripts and their tests).  They are kept only as historical records:

- not built, installed or exported (excluded by `.Rbuildignore`);
- not part of the API surface, MCP tools, docs or gates;
- not the accepted design entry point.  The current plan-native entry is
  `marker_plan()` + layers (`marker_targets()`, `marker_context()`,
  `marker_tech()`, `marker_screen_policy()`, `marker_traps()`,
  `marker_trap_policy()`) + `marker_solve()` / `marker_crate()` and, for the
  soybean GWASILIY handoff, `marker_handoff_accept()`.
- these scripts used the retired crate/bowtie path and must not be run as
  current gates or producers.
