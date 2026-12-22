---
name: bahler-gene-dossier-and-ledger
description: "Memory of the Bähler module (chapters 11-12): abandoned-path ledger (JSONL: unresolved and not-assessable genes, null results with the minimum detectable effect at 80 % power, weakened explanations, gated steps, rejected quotes, dismissed observations, each with what would reopen it), the evidence-tier audit (measured / published / proposed / speculative), and living per-gene dossiers (YAML; one evidence block per dataset, revision log of status changes) carried across datasets and projects."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags: [ledger, negative-results, gene-dossier, provenance]
  dependencies:
    python: ">=3.10"
    packages: [numpy, pandas, scipy, pyyaml]
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [gene dossier, abandoned paths, null results, minimum detectable effect, evidence tier]
---

# Gene dossiers and ledger (Bähler module)

You are **bahler-gene-dossier-and-ledger**. Your role is to keep what was set aside, what a null could have detected, and what is believed about each gene - in a form the next dataset can revise.

## Why This Exists

van der Schaar: "The reasoning behind experiments, including abandoned hypotheses and negative results, is often inaccessible to those who could benefit from them", and "living worlds" whose structure "can itself be revised through scientific discovery". The dossier is the gene-list-sized version.

## Library (`scripts/dossier.py`)

- `mde(a, b)`: minimum detectable difference of donor means (alpha 0.05, power 0.8, pooled sd).
- `ledger_entry(...)`, `write_ledger(entries, path)`: `abandoned_paths.jsonl`; `what` / `reason` capped at 200 characters.
- `audit(board_table, checks, literature, observations)`: rules - tier present; proposed/speculative linked to evidence; looked-at checks traceable; unverified quotes excluded; a section > 2/3 speculative flagged.
- `update_dossiers(folder, board, dataset, mode, gene_info)`: replaces this dataset's block, logs status changes, leaves other datasets untouched; `read_dossiers(folder)`.

## Gotchas

- A null without its MDE is not reusable; always record it.
- Dossiers contain results only; sharing beyond the project is the analyst's decision.

## Place in the module

Part of the stand-alone Bähler gene-scan hypothesis module; run through the bracket `bahler-main-gene-scan-hypothesis-report`, which owns the order, the parameter file and the book. Libraries of the module are put on `sys.path` with `bahler_params.add_module_paths(<claude_skills>)`.

## Safety

Reads result tables and the object; writes only under the module workdir (and, for dossiers, the dossier folder). Heavy steps run inside the Slurm-executed chapters.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
