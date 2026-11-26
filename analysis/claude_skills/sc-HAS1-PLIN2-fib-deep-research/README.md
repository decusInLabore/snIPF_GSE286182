# sc-HAS1-PLIN2-fib-deep-research

Skill module: can a rare state from a single-cell reference (here HAS1-high / PLIN2+ fibroblasts, GSE135893) be identified in single-nucleus data,
and what to annotate when it cannot. Read `SKILL.md` first.

| path | content |
|---|---|
| `SKILL.md` | procedure, thresholds, gotchas, Project 632 worked example |
| `params.yaml` | parameter template (project 632 values) |
| `requirements.md` | tested package versions and compute |
| `scripts/rare_state_core.py` | transferable functions (audit, null scores, enrichment, gate, programme labels, CIEDE2000 colours); `--demo` |
| `reference/HAS1_PLIN2_fib_markers.csv` | tiered marker table (73 rows) |
| `reference/HAS1_PLIN2_fib_signatures.yaml` | nucleus-aware and table-only signatures |
| `reference/HAS1_PLIN2_literature_table.csv`, `_references.csv` | literature claims (verbatim excerpts) and references |
| `reference/HAS1_PLIN2_programme_colors.csv` | colours of the programme states |
| `reference/decision_log.md` | decisions with dates and evidence |

Project 632 book: `analysis/06_has1_plin2_fibroblasts/` (sources `analysis/notebook_sources/06_has1_plin2_fibroblasts/`).
Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
