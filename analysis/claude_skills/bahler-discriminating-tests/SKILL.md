---
name: bahler-discriminating-tests
description: "Discriminating tests for the Bähler module hypothesis board (chapters 09, 09b, 10): tier-1 checks run in existing data (G0-arrest / SenMayo / cell-cycle / disease-axis state contrasts, fine-label composition replica, raw-count vs decontX DGE and ambient-corrected one-vs-rest, leave-one-donor-out and donor share, home-cell-type condition effect, co-expression theme, yeast phenotype), each one pre-specified test with nominal pass / fail / inconclusive / not testable; tier-2 re-tests of open explanations in independent whole-cell cohorts held in a local reference h5ad (read only, md5-checked; pooled over cohorts with cohort as covariate); and tier-2 proposals of public datasets whose design separates the rivals still alive, with what each rival predicts there (proposals only; the analyst decides)."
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

## Tier 2a: re-tests in a local reference object (`scripts/tier2_checks.py`, chapter 09b)

When independent cohorts are already available as an h5ad (donor, condition, cell-type, cohort columns; raw counts, lognorm, optionally an ambient-corrected layer), the open and favoured explanations are re-tested there directly. Configure the `tier2_reference` block of the params file: object path, expected md5, columns, condition levels, layers and `celltype_map` (this dataset's cell type -> reference label, with a confidence exact / close / coarser / approximate that the analyst approves).

- **Read only.** `read_reference()` opens the file with h5py in read mode and reads only obs columns, var names and the named layers. `verify_md5()` runs before and after; a mismatch stops the chapter. Never copy or rewrite the reference unless the analyst asks.
- **Vocabulary** (`CHECKS2`, wired by `add_checks(board, mapping)`): `rep_condition_same_dir`, `rep_effect_present`, `rep_fine_label_persists`, `rep_celltype_enriched`, `rep_no_condition_home`, `rep_g0_tertile`, `rep_senmayo_tertile`, `rep_cycle_not_up`. Kinds get them through `DESIGN2`; gene-function explanations get the translation of their own tier-1 checks (`FROM_TIER1`; the disease-axis check becomes the direction of the IPF effect, a proxy when the reference has no fibrosis grades).
- **Statistics.** Donor key = cohort:donor. Between donors: OLS on donor log2 CPM, y ~ condition + cohort (per cohort: Mann-Whitney). Within donors: pooled donor differences, Wilcoxon (tertiles formed within cohort x cell type). Empirical p against 100 matched controls re-drawn in the reference (reported only).
- **Rule.** pass = pooled p < 0.05 in the predicted direction and no cohort significant the other way; fail = pooled p < 0.05 the opposite way, or for `rep_effect_present` absent although the detectable difference (2.8 x SE) is <= 1 log2; else inconclusive. `rep_effect_present` is not testable unless the effect was significant in this dataset.
- **Board classes** (in `board.py`): `replication` decides biological explanations, `replication_artefact` (effect present, cell-type enrichment, fine-label persistence) decides technical rivals. Chapter 09 saves `board_tier1.yaml`; chapter 09b always starts from it, so re-runs are idempotent.
- State scores: `score_genes()` reimplements the scanpy algorithm on a CSR layer (same gene sets as chapter 03).
- **Quiescence vs senescence** (`tier1_checks.joint_state_coefs`, checks `g0_adjusted` / `senmayo_adjusted` and `rep_*`): within each donor (>= 20 cells of the cell type), OLS of expression on both z-scored programme scores; the mean donor coefficient of one score is its effect with the other held fixed. Condition is constant within a donor, so it cannot confound. pass = Wilcoxon p and empirical p < 0.05 AND |coefficient| >= `joint_min_coef` (default 0.1 log expression per SD; added 2026-12-22 because on the full object coefficients of 0.005 became significant). Separates correlated programmes (tested on simulated data).
- **Composition within sub-states** (`rep_fine_label_persists`, needs `columns.finer_label`, e.g. reference Leiden clusters): per sub-state y ~ condition + cohort (>= 3 donors per group), inverse-variance combined. Persists -> contradicts composition and supports regulation; equivalence within ±0.585 log2 -> fail (the whole-type effect was a mix shift). Without a finer partition: not testable.
- **Revised rules after the independent review (2026-12-22):** empirical-p gate on state and enrichment checks; "absent" = equivalence (95 % interval within ±0.585 log2, no cohort significant); effect-present = significant IPF-vs-Control effect here; persistence checks on the ambient-corrected layer; translated checks never gain a deciding class (`lodo_stable` not translated, disease axis -> non-deciding `rep_condition_proxy`).

## Tier 2b: proposals (`scripts/test_design.py`, `data/public_datasets.yaml`)

`propose(board_table, catalogue, exclude_accession, tested)`: datasets already re-tested in 2a (`tested`) are not proposed again. for explanations still *alive*, datasets with the property that separates the rivals (whole-cell scRNA-seq vs ambient; fine annotation vs composition; many donors vs single donor; independent cohort otherwise) and `what_rivals_predict`. Nothing is downloaded.

## Gotchas

- Checks never replace the genome-wide calls; they only discriminate explanations.
- Confirm catalogue accessions before any download.
- Check which cohorts a local reference object really holds before naming datasets (project 632: the catalogue listed GSE122960, but the 578 object holds GSE128033).
- The reference must be read in place and never modified; it may belong to another project.

## Place in the module

Part of the stand-alone Bähler gene-scan hypothesis module; run through the bracket `bahler-main-gene-scan-hypothesis-report`, which owns the order, the parameter file and the book. Libraries of the module are put on `sys.path` with `bahler_params.add_module_paths(<claude_skills>)`.

## Safety

Reads result tables and the object; writes only under the module workdir (and, for dossiers, the dossier folder). Heavy steps run inside the Slurm-executed chapters.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- van der Schaar M (2026) How I'm using AI to help biologists reinvent discovery. *Nature* 660:643-645.
