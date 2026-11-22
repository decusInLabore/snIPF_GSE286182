---
name: sc-pseudobulk-dge-glmgampoi
description: "Self-contained, transferable recipe for pseudobulk differential gene expression between two conditions per cell type in single-cell / single-nuclei RNA-seq with glmGamPoi (R), starting from an AnnData object: sum raw counts per sample x cell type, minimum cells per pseudobulk and samples per group, optional study/batch covariate with automatic rank check, paired designs for same-sample contrasts, quasi-likelihood F test, 2-SD or fixed log-fold-change rule, volcano + MA plots, ORA and fgsea. Bundles python + R scripts, parameter template and pinned requirements; works in any pipeline (scripts, Snakemake/Nextflow, notebooks)."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - pseudobulk
    - differential-expression
    - glmGamPoi
    - fgsea
    - ORA
  dependencies:
    python: ">=3.10"
    packages:
      - anndata
      - numpy
      - pandas
      - scipy
      - fast-matrix-market
      - matplotlib
    r_packages:
      - glmGamPoi
      - BiocParallel
      - Matrix
      - fgsea
      - data.table
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - pseudobulk
      - glmGamPoi
      - pseudobulk differential expression
      - DGE per cell type
      - pseudoreplicate
      - volcano and MA plot
      - fgsea per contrast
---

# sc- module: pseudobulk DGE with glmGamPoi

You are **sc-pseudobulk-dge-glmgampoi**, a project skill module for pseudobulk differential gene expression between two conditions per cell type in single-cell / single-nuclei RNA-seq. Your role is to run the glmGamPoi recipe from an AnnData object and to report the results.

## Trigger

**Fire this skill when the user says any of:**

- "pseudobulk" / "pseudobulk differential expression"
- "glmGamPoi"
- "DGE per cell type" / "IPF vs Control differential expression"
- "pseudoreplicate" mode for DGE
- "volcano and MA plot", "ORA and fgsea per contrast"


**Do NOT fire when:**

- the question is about differential abundance of neighbourhoods (use `sc-milo-differential-abundance`);
- the question is about cell-type proportions per sample (use `sc-cell-proportion-analysis`);
- the question is about cell-cell communication (use `sc-cell-cell-communication-liana`).

## Why This Exists

- **Without it**: cell-level tests treat cells as replicates and inflate false positives, and the pseudobulk set-up (summing,
  thresholds, design rank check, paired contrasts) is rebuilt by hand for every project.
- **With it**: one bundled python + R recipe with a parameter template, pinned requirements and documented pitfalls.


**Why pseudobulk:** the biological sample, not the cell, is the unit of replication. Summing counts per sample and cell type
and fitting a negative-binomial GLM controls the false positives of cell-level tests (sc-best-practices,
*Differential gene expression*: https://www.sc-best-practices.org/conditions/differential_gene_expression.html;
Squair et al. 2021, Nat Commun 12:5692). glmGamPoi (Ahlmann-Eltze & Huber 2021, Bioinformatics) fits the gamma-Poisson GLM
quickly and offers a quasi-likelihood F test.

## Core Capabilities

1. **Pseudobulk export**: sum raw counts per sample x cell type (or per pseudoreplicate) and write the matrix, genes and column data.
2. **glmGamPoi testing**: quasi-likelihood F test per contrast with optional study/batch covariate (automatic rank check) and paired designs.
3. **Annotation**: 2-SD or fixed log-fold-change rule, Up/Down/n.s. status, long and wide result tables.
4. **Plots and enrichment**: volcano and MA plots, ORA and fgsea.


### Files in this module

Everything needed is in this folder:

| file | content |
|---|---|
| `requirements.md` | tested package versions, install commands, compute notes |
| `params.yaml` | parameter template (section `dge`) with meaning of each value |
| `scripts/pseudobulk_dge.py` | contrasts, pseudobulk export, result annotation, wide table, ORA, volcano/MA, geosketch switch |
| `scripts/glmgampoi_contrasts.R` | glmGamPoi fit + test per contrast (CLI or `source()`) |
| `scripts/fgsea_contrasts.R` | preranked GSEA per contrast |

## Scope

One task: pseudobulk differential gene expression between two conditions per cell type. Differential abundance, cell-type proportion tests and cell-cell communication are handled by the sibling modules named under Trigger.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| AnnData | `.h5ad` | `layers[counts_layer]`, `obs[sample_col]`, `obs[condition_col]`, `obs[celltype_col]`, optional `obs[covariate_col]` | project full object |
| Parameter file | `.yaml` | section `dge` | `params.yaml` |

### 1. Input contract
An AnnData (`.h5ad`) with:
- `layers[<counts_layer>]`: **raw integer UMI counts** (cells x genes; sparse OK). Not normalised, not ambient-corrected
  non-integer counts.
- `obs[<sample_col>]`: replicate id (one patient/sample = one replicate).
- `obs[<condition_col>]` with the two levels `numerator` / `denominator`.
- `obs[<celltype_col>]`: cell-type labels (any number); optional further label columns for extra contrasts.
- optional `obs[<covariate_col>]`: study / batch, constant within a sample.
Map other column names in `params.yaml`; nothing else is assumed.

## Workflow

### 0. FIRST: ask the analyst - pseudobulk or pseudoreplicate mode?

Before any computation, ask the analyst this question (e.g. with a multiple-choice prompt) and record the answer as
`dge.mode` in the config. `make_pseudobulk()` stops with an error while `mode` is unset - there is no silent default.

> **Should the DGE run in pseudobulk or pseudoreplicate mode?**
> - **pseudobulk (recommended when every group has >= 3 biological samples):** counts are summed per biological sample x
>   cell type; samples are the replicates. Statistically valid inference across individuals.
> - **pseudoreplicate (only when biological replication is missing or insufficient, e.g. 1-2 samples per group):** the cells
>   of each sample x cell type are split at random into `n_pseudoreplicates` (default 3) subsets that are summed separately
>   and used as replicates. Pseudoreplicates of one sample are not independent - between-individual variability is not
>   captured, so p values are anti-conservative. Report results as **exploratory / hypothesis-generating** only.

Give the analyst the numbers to decide: biological samples per group and cell type (cells >= `min_cells_per_pseudobulk`).
State the chosen mode in the report (methods text, contrast table column `mode`).

### 3. Workflow
1. `P = load_params(<config>, "dge")`; choose the object: `resolve_object_mode(cfg_flag, chapter_flag, env_var)` lets one
   config flag (or an env var per job, e.g. `SC_USE_GEOSKETCH=0`) switch every downstream step between a geometric
   sketch and the full object without code edits. Write outputs to `<out>/dge/{geosketch|full}/`.
2. `ctr = build_contrasts(adata.obs, P)` - one contrast per cell type (+ `extra_contrasts`, paired when both groups are
   from the same samples).
3. `make_pseudobulk(adata, ctr, P, out_dir)` - checks `mode` (step 0); in pseudoreplicate mode first assigns every cell of a
   sample x condition at random to one of `n_pseudoreplicates` subsets (`assign_pseudoreplicates()`, seed
   `pseudoreplicate_seed`; ids `<sample>_pr<k>`). Then sums counts per (label column, cell type|condition, replicate) and writes
   `pb/counts.mtx` (genes x pseudobulks), `pb/genes.txt`, `pb/coldata.csv` (incl. `bio_sample`, `mode`), `contrasts.csv`.
   In pseudoreplicate mode `min_samples_per_group` counts pseudoreplicates, `min_cells_per_pseudobulk` applies per
   pseudoreplicate (each holds ~1/k of the cells), and paired contrasts pair by the biological sample.
4. R: `Rscript scripts/glmgampoi_contrasts.R <out_dir> <min_cells> <min_samples> <covariate|NONE> <min_gene_count> <workers>`
   (or `source()` + `run_glmgampoi_contrasts()`; in Jupyter via rpy2 `%%R`). Per contrast: filter pseudobulks by cell
   number; skip with a recorded status if a group has fewer than `min_samples`; keep genes with >= `min_gene_count` counts in
   >= `min_samples` pseudobulks; design `~ grp + factor(covariate)` with fallback `~ grp` when the covariate is constant or
   confounded (rank check), paired `~ sample + grp`; `glm_gp(size_factors = "normed_sum")`; `test_de(contrast = grpA)`.
   The run stops with an error if no contrast could be tested.
5. `res = annotate_results(out_dir, P)` -> `dge_results_long_annotated.csv` (gene, pval, padj, f_statistic, logFC, baseMean,
   lfc_cut, DGE_Status Up/Down/n.s., lg10p); `wide_table()`; `ora(res, gene_set_files, out_dir)`;
   `Rscript scripts/fgsea_contrasts.R <out_dir> <collections.csv>`.
6. Report: contrast overview (samples, cells, design used, status, DE counts); per contrast **volcano and MA plot**
   (`volcano_ma()`), result tables, ORA / fgsea summaries. Add a note that results on a sketch are a technical test.

## CLI Reference

No stand-alone command-line interface for the python half; it is used from a notebook or script (`from pseudobulk_dge import *`). The R scripts run as `Rscript scripts/glmgampoi_contrasts.R <out_dir> <min_cells> <min_samples> <covariate|NONE> <min_gene_count> <workers>` and `Rscript scripts/fgsea_contrasts.R <out_dir> <collections.csv>` (see Workflow, steps 4-5).

## Demo

### 5. Smoke test before the real run
Subsample (e.g. 3,000 cells, 6 samples), set `min_samples_per_group: 1`, run steps 2-5 end to end, check that
`dge_contrast_info.csv` has status `ok` rows and the annotated table is non-empty. Then run on the real object.

### 7. Worked example (project 632, IPF vs Control, 79 samples, 3 studies)
`celltype_col: clusterName`, `covariate_col: meta_Dataset`, 38 cell types + 7 fibroblast sub-type contrasts (paired when
both groups are IPF). Reference implementation: `scripts/snIPF_GSE286182/analysis/notebook_sources/02_dge_analysis/01-05_*.py`
of that project (not needed to use this module).

## Algorithm / Methodology

### 2. Parameters
See `params.yaml`. Key choices: `min_cells_per_pseudobulk` (10), `min_samples_per_group` (3), `covariate_col`,
`lfc_rule` (`2SD` = |logFC| above 2 standard deviations of the contrast's logFCs, or a fixed value), `padj` (0.05).

1. Sum raw counts per sample x cell type (pseudobulk) or per random pseudoreplicate subset.
2. Fit `glm_gp(size_factors = "normed_sum")` per contrast with design `~ grp + factor(covariate)`, `~ grp`, or paired `~ sample + grp`.
3. Test with `test_de(contrast = grpA)` (quasi-likelihood F test); call Up / Down with the `lfc_rule` and `padj`.
4. Summarise with ORA and preranked fgsea.

## Example Queries

- "Run pseudobulk DGE for IPF vs Control per cell type."
- "Which genes are differentially expressed in the fibroblasts?"
- "Make volcano and MA plots for each contrast."
- "Run ORA and fgsea on the DGE results."

## Example Output

Parameter template excerpt (`params.yaml`):

```yaml
dge:
  mode: null                          # REQUIRED - ask the analyst (SKILL.md step 0): pseudobulk | pseudoreplicate
  sample_col: sampleName              # replicate unit (one pseudobulk per sample x group)
  condition_col: meta_Diagnosis       # condition compared
  numerator: IPF                      # positive logFC = higher in numerator
  denominator: Control
  celltype_col: clusterName           # one contrast per cell type: <ct>|numerator vs <ct>|denominator
  covariate_col: meta_Dataset         # study / batch covariate (null = none); dropped if rank-deficient or constant
```

## Output Structure

### 4. Outputs
`contrasts.csv`, `pb/`, `dge_contrast_info.csv`, `dge_results_long.csv`, `dge_results_long_annotated.csv`,
`dge_results_wide.csv`, `ora_results.csv`, `fgsea_results.csv`.

```
<out>/dge/{geosketch|full}/
├── contrasts.csv
├── pb/
├── dge_contrast_info.csv
├── dge_results_long.csv
├── dge_results_long_annotated.csv
├── dge_results_wide.csv
├── ora_results.csv
└── fgsea_results.csv
```

## Dependencies

**Required**: R with glmGamPoi, BiocParallel, Matrix, fgsea, data.table; python 3.10 with anndata, numpy, pandas, scipy, fast-matrix-market, matplotlib. Tested versions and compute needs: `requirements.md`.

**Optional**: scanpy (plots), rpy2 when R runs inside a Jupyter notebook, msigdbr (only to export GMT files).

## Gotchas

### 6. Pitfalls (seen in practice)
- Pseudoreplicate mode inflates significance (non-independent replicates); never present it as equivalent to pseudobulk
  results, and prefer pseudobulk as soon as >= 3 biological samples per group exist. The contrast table reports both
  `n_replicates_*` and `n_bio_samples_*`.
- `rownames(coldata) <- pb_id` before building the design, otherwise glmGamPoi rejects the column data.
- A geometric sketch leaves few cells per sample: most contrasts drop below the thresholds - interpret the full-data run.
- Never use the condition as an integration batch key; model study/batch here as a covariate.
- rpy2 passes `str`, not `pathlib.Path`, into `%%R` cells.
- Pre-loading `libR.so` with `RTLD_GLOBAL` in a Jupyter kernel (common rpy2 set-up) slows PyTorch ~15x - keep torch steps in
  a separate process (not relevant for this module itself).
- The F statistic and logFC are reused by the DE-based cell-cell communication module (`sign(logFC) * sqrt(F)`).

## Safety

- Data stay on the project file system; nothing is uploaded.
- Ask the analyst for the mode (pseudobulk or pseudoreplicate) before any computation; there is no silent default.
- Report pseudoreplicate results as exploratory / hypothesis-generating only; results on a sketch are a technical test.

## Agent Boundary

The agent asks the analyst for the mode, chooses the parameters with the analyst and explains the results; `pseudobulk_dge.py`, `glmgampoi_contrasts.R` and `fgsea_contrasts.R` execute the analysis. The agent does not change the mode, the log-fold-change rule or the padj threshold without the analyst's agreement.

## Integration with Bio Orchestrator

**Trigger conditions**: requests for pseudobulk differential gene expression per cell type on an AnnData object.

**Chaining partners**:
- `sc-rnaseq-base-skill`: provides the project object and geosketch / full switch.
- `sc-cell-cell-communication-liana`: reuses the F statistic and logFC of this module.
- `sc-milo-differential-abundance`: neighbourhood-level abundance on the same samples.
- `general-figure-and-sample-styles-skill`: figure style and colours.

## Maintenance

- **Review cadence**: when glmGamPoi, fgsea or Bioconductor releases change (`requirements.md` lists tested versions).
- **Staleness signals**: changes to `glm_gp` or `test_de` arguments; new Bioconductor release.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Squair et al. 2021, Nat Commun 12:5692.
- Ahlmann-Eltze & Huber 2021, Bioinformatics (glmGamPoi).
- [sc-best-practices, Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html)
