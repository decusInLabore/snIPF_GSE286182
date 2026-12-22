---
name: bahler-observation-harvest
description: "Observation harvest for a gene-list scan (Bähler module, chapter 07): six sweeps for patterns among the scanned genes that the scan did not ask about - behaviour against the working hypothesis (proliferation-like), paralog discordance, co-variation of scanned genes as one programme beyond expression-matched controls, composition vs expression, effects outside the gene's home cell type, set-level shifts - each a measured row with an evidence pointer and an analyst verdict (keep / explain / dismiss) that survives re-runs."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags: [single-cell, hypothesis-generation, observations]
  dependencies:
    python: ">=3.10"
    packages: [numpy, pandas, scipy]
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [observation harvest, unexpected patterns, what else do these genes show]
---

# Observation harvest (Bähler module)

You are **bahler-observation-harvest**. Your role is to notice what the scan did not ask about, and to say only what was seen.

## Why This Exists

van der Schaar asks for tools that notice "phenomena outside an investigation's original purpose". A gene-list scan answers fixed questions; the most useful pattern is often the one nobody asked for.

## Sweeps (`scripts/harvest.py`)

| id | function | flags |
|---|---|---|
| O1 | `against_hypothesis(states)` | significant up in S/G2M, down in G0-arrest or SenMayo top tertile |
| O2 | `paralog_discordance(gene_map, cond, tau)` | paralogs with opposite significant condition effects in one cell type; specific paralogs peaking in different cell types |
| O3 | `centred_pseudobulk` + `orphan_covariation(Mc, genes, ctrl)` | modules of scanned genes (r >= 0.5, >= 3 genes) whose mean r beats 200 matched-control swaps (empirical p < 0.05) |
| O4 | `composition_shift` + `composition_vs_expression` | genes marking a cell type whose donor-level share changes with the condition (BH < 0.05) |
| O5 | `effect_outside_home(ct, cond, trend)` | condition/trend effect outside the gene's enriched cell types |
| O6 | `set_level(calibration)` | the scanned set responding differently from matched control sets |

`assemble(rows, out_tsv)` numbers the rows (OBS001...), and keeps analyst verdicts of a previous run (matched on kind, genes, context).

## Gotchas

- Observations are *measured* statements of what was seen; never write a cause into them.
- Composition fractions from a geometric sketch are relative (rare types over-sampled).
- O3 centres each gene within cell type first; without that, cell identity dominates every correlation.

## Place in the module

Part of the stand-alone Bähler gene-scan hypothesis module; run through the bracket `bahler-main-gene-scan-hypothesis-report`, which owns the order, the parameter file and the book. Libraries of the module are put on `sys.path` with `bahler_params.add_module_paths(<claude_skills>)`.

## Safety

Reads result tables and the object; writes only under the module workdir (and, for dossiers, the dossier folder). Heavy steps run inside the Slurm-executed chapters.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
