---
name: bahler-discriminating-tests
description: "Discriminating tests for the Bähler module hypothesis board (chapters 09-10): tier-1 checks run in existing data (G0-arrest / SenMayo / cell-cycle / disease-axis state contrasts, fine-label composition replica, raw-count vs decontX DGE and ambient-corrected one-vs-rest, leave-one-donor-out and donor share, home-cell-type condition effect, co-expression theme, yeast phenotype), each one pre-specified test with nominal pass / fail / inconclusive / not testable; and tier-2 proposals of public datasets whose design separates the rivals still alive, with what each rival predicts there (proposals only; the analyst decides)."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags: [hypothesis-testing, single-cell, ambient-RNA, composition]
  dependencies:
    python: ">=3.10"
    packages: [numpy, pandas, scipy, pyyaml]
  openclaw:
    requires:
      bins: [python3]
    always: false
    os: [linux]
    trigger_keywords: [discriminating test, check explanations, ambient check, which dataset could decide]
---

# Discriminating tests (Bähler module)

You are **bahler-discriminating-tests**. Your role is to run every prediction the existing data can answer, and to name the data that could answer the rest. You propose; the analyst decides.

## Why This Exists

van der Schaar: "the most valuable experiment might be one that changes the direction of an investigation rather than resolves the original question", and "scientists will judge the biological importance of those tests and decide which are worth pursuing".

## Tier 1 (`scripts/tier1_checks.py`)

`run_checks(checks_table, ctx)` -> check_id, outcome, value, evidence. ctx holds the object's obs and columns, core pseudobulk engines on raw and ambient-corrected counts, the current and raw-count DGE tables, evidence, state results, gene map, PomBase themes, co-expression ORA and matched controls. Rule: pass = predicted direction with p < 0.05 (or condition holds); fail = opposite with p < 0.05 (or clearly violated); else inconclusive. Condition replica = difference of donor-mean log2 CPM with Mann-Whitney (a check, not a new DGE). LODO uses the condition replica only where the gene has a condition hit in that cell type, otherwise the paired one-vs-rest.

**Effect-present rule.** A check that asks whether an effect *persists* (fine label, leave-one-donor-out, raw vs decontX DGE) first requires the effect it tests to be present (replica p < 0.05, DGE padj < 0.05, paired Wilcoxon p < 0.05); otherwise it is *inconclusive: no effect to test*. A sign change of a null effect is not a failure. `no_condition_effect_home` (identity) passes only if the replica could have detected a 1-log2 difference (MDE, alpha 0.05, power 0.8) and saw less; absence of a significant row alone is inconclusive. `ambient_celltype_persists` applies only to a cell-type over-representation hit in that context and needs the empirical p as well. These rules came from the independent review of the first project-632 run, which found identity rows favoured on absence of evidence and persistence checks failing on null effects.

## Tier 2 (`scripts/test_design.py`, `data/public_datasets.yaml`)

`propose(board_table, catalogue, exclude_accession)`: for explanations still *alive*, datasets with the property that separates the rivals (whole-cell scRNA-seq vs ambient; fine annotation vs composition; many donors vs single donor; independent cohort otherwise) and `what_rivals_predict`. Nothing is downloaded.

## Gotchas

- Checks never replace the genome-wide calls; they only discriminate explanations.
- Confirm catalogue accessions before any download.

## Place in the module

Part of the stand-alone Bähler gene-scan hypothesis module; run through the bracket `bahler-main-gene-scan-hypothesis-report`, which owns the order, the parameter file and the book. Libraries of the module are put on `sys.path` with `bahler_params.add_module_paths(<claude_skills>)`.

## Safety

Reads result tables and the object; writes only under the module workdir (and, for dossiers, the dossier folder). Heavy steps run inside the Slurm-executed chapters.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
