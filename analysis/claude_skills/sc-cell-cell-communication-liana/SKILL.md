---
name: sc-cell-cell-communication-liana
description: "Self-contained, transferable recipe for cell-cell communication (CCC) changes between two conditions in single-cell RNA-seq with LIANA+ (liana-py 1.10 on Python 3.10) and Tensor-cell2cell: (1) consensus ligand-receptor ranking per condition (rank_aggregate), (2) DE-based differential interactions from pseudobulk DE statistics (df_to_lr, stat = sign(logFC)*sqrt(F)), (3) per-sample scores decomposed with Tensor-cell2cell, rank by a robust elbow, factor loadings tested between conditions adjusting for study. Bundles a python script, parameter template, pinned requirements and known API pitfalls; works in any pipeline."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - cell-cell-communication
    - liana
    - tensor-cell2cell
    - ligand-receptor
  dependencies:
    python: ">=3.10"
    packages:
      - liana==1.10.0
      - cell2cell
      - tensorly
      - kneed
      - scanpy
      - anndata
      - numpy
      - pandas
      - scipy
      - statsmodels
      - plotnine
      - matplotlib
      - seaborn
  openclaw:
    requires:
      bins:
        - python3
    always: false
    os:
      - linux
    trigger_keywords:
      - cell-cell communication
      - LIANA
      - LIANA+
      - Tensor-cell2cell
      - ligand-receptor interactions
      - differential cell-cell communication
---

# sc- module: cell-cell communication with LIANA+ and Tensor-cell2cell

You are **sc-cell-cell-communication-liana**, a self-contained single-cell analysis recipe module. Your role is to infer cell-cell communication changes between two conditions with LIANA+ and Tensor-cell2cell from an AnnData object and to report the results.

## Trigger

**Fire this skill when the user says any of:**
- "cell-cell communication" / "CCC"
- "LIANA" / "LIANA+" / "Tensor-cell2cell"
- "ligand-receptor interactions between cell types"
- "differential cell-cell communication between conditions"

**Do NOT fire when:**
- the question is about differential gene expression itself (use `sc-pseudobulk-dge-glmgampoi`);
- the question is about multicellular factor analysis of pseudobulk profiles (use `sc-mofacell-multicellular-factors`);
- the question is about cell-type proportions per sample (use `sc-cell-proportion-analysis`).

## Why This Exists

- **Without it**: the LIANA+ and Tensor-cell2cell set-up (consensus ranking, DE-based interactions, tensor rank selection, factor tests) is rebuilt by hand for every project and runs into known API pitfalls.
- **With it**: one bundled python script with a parameter template, pinned requirements and documented pitfalls; works in any pipeline.

References: sc-best-practices, *Cell-cell communication* (https://www.sc-best-practices.org/mechanisms/cell_cell_communication.html);
Dimitrov et al. 2022 (LIANA, Nat Commun) and 2024 (LIANA+, Nat Cell Biol); Armingol et al. 2022 (Tensor-cell2cell, Nat Commun).
Inferred interactions are **expression-based hypotheses**, not proof of signalling.

## Core Capabilities

1. **Consensus ranking per condition**: ligand-receptor ranking with `rank_aggregate` for each condition.
2. **DE-based differential interactions**: interactions from pseudobulk DE statistics (`df_to_lr`, stat = sign(logFC)*sqrt(F)).
3. **Tensor-cell2cell**: per-sample scores decomposed with Tensor-cell2cell, rank by a robust elbow.
4. **Factor tests**: factor loadings tested between conditions adjusting for study.

### Files in this module

| file | content |
|---|---|
| `requirements.md` | tested versions (liana 1.10.0, cell2cell 0.9.0, ...), install, compute |
| `params.yaml` | parameters (section `ccc`) |
| `scripts/ccc_liana.py` | all steps as functions (consensus, comparison, DE-based CCC, tensor, rank selection, factor tests, geosketch switch) |

## Scope

One task: cell-cell communication changes between two conditions in single-cell RNA-seq with LIANA+ and Tensor-cell2cell. Differential gene expression, multicellular factor analysis and cell-type proportion tests are handled by the sibling modules named under Trigger.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| AnnData | `.h5ad` | log-normalised layer, `obs[groupby]`, `obs[sample_key]`, `obs[condition]`, optional `obs[tensor_covariate]` | project full object |
| DE table (step 2 only) | `.csv` | `gene, logFC, padj, f_statistic, <cell-type column>` | long table of `sc-pseudobulk-dge-glmgampoi` |
| Parameter file | `.yaml` | section `ccc` | `params.yaml` |

### 1. Input contract
- AnnData with a **log-normalised** expression layer (`layer`, or `X` if `layer: null`) and gene symbols as `var_names`
  matching the LIANA resource (human: `consensus`; mouse: `mouseconsensus`).
- `obs[groupby]` cell types, `obs[sample_key]` replicates, `obs[condition]` with the two levels in `conditions`
  ([reference, test]), optional `obs[tensor_covariate]` (study/batch).
- For step 2 only: a per-cell-type DE table (columns `gene, logFC, padj, f_statistic, <cell-type column>`), e.g. the
  long table of module `sc-pseudobulk-dge-glmgampoi` restricted to the condition contrasts, with the cell type parsed
  from the contrast. Any pseudobulk DE with a signed statistic works (replace `stat` accordingly).

## Workflow

### 2. Workflow (`import ccc_liana as cc`)
1. **Consensus per condition** - `lr = cc.consensus_by_condition(adata, P)`: subset per condition, groupby made categorical
   without unused levels, `li.mt.rank_aggregate(resource, expr_prop, min_cells, use_raw=False, layer, n_perms)`.
   Report: `cc.count_matrices()` heatmaps (sender x receiver, per condition and test minus reference); `li.pl.dotplot`
   (colour `magnitude_rank`, size `specificity_rank`, both inverted, `top_n=25`, labels from `cc.focus_labels(d, focus)`);
   `cc.condition_comparison()` table. Pooled rankings are descriptive (no replicate model).
2. **DE-based differential CCC** - `dea = cc.dea_from_de_table(...)`; `de_lr = cc.de_based_ccc(adata, dea, P)`
   (`li.multi.df_to_lr`, `complex_col="stat"`; `interaction_stat` = mean of ligand and receptor stat). Class
   **Up in test** = both stats > 0 and min(padj) < `de_padj`; **Down** analogous. Report count heatmaps of Up / Down per
   sender x receiver; `li.pl.tileplot(liana_res=d, fill="expr", label="padj", label_fun=lambda x: "*" if x < 0.05 else np.nan,
   top_n=20, orderby="interaction_stat", source_title="Ligand", target_title="Receptor")`; tables. Inherits replicate-awareness
   from the pseudobulk DE.
3. **Tensor-cell2cell** - `tensor, ctx, tct = cc.tensor_by_sample(adata, P, input_path)` (cell types restricted by
   `cc.tensor_celltypes()` to those with >= `min_cells` cells in >= `tensor_min_sample_frac` of samples - report which are
   excluded; per-sample scores cached in `tensor_by_sample_cache`; `rank_aggregate.by_sample`, `n_perms=None`,
   `return_all_lrs=True`; `to_tensor_c2c(score_key="magnitude_rank", how="outer_cells")`);
   `rank, err, rule = cc.select_rank(tensor, upper_rank)` (plot `err` with the chosen rank);
   `F = cc.factorise(tensor, rank, runs)`; `tests = cc.test_factors(F["samples"], ctx, P)` (Mann-Whitney + OLS with
   covariate, BH). Report: sample loadings by condition (box + points, label lm padj), sample x factor heatmap ordered by
   condition and covariate, per factor top LR pairs / senders / receivers, LR loading table.
4. Geosketch / full switch: `cc.resolve_object_mode(cfg_flag, None, env_var)`; outputs under `<out>/ccc/{geosketch|full}/`.

## CLI Reference

No stand-alone command-line interface; the module is used from a notebook or Quarto chapter via `import ccc_liana as cc` (see Workflow and `scripts/ccc_liana.py`).

## Demo

### 5. Smoke test
3,000 cells / 6 samples, `n_perms: 100`, `tensor_upper_rank: 6`, `tensor_runs: 1`: all three steps should finish in ~15 min.
Expect `select_rank` to fall back to maximum curvature on tiny data.

### 7. Worked example (project 632, IPF vs Control, 79 samples)
`groupby: clusterName`, `condition: meta_Diagnosis`, `conditions: [Control, IPF]`, `tensor_covariate: meta_Dataset`, DE
table from glmGamPoi (`~ group + dataset`). Reference implementation: `analysis/notebook_sources/02_dge_analysis/06-08_ccc_*.py`
of that project (not needed to use this module).

## Algorithm / Methodology

1. Consensus ligand-receptor ranking per condition (`rank_aggregate`); pooled rankings are descriptive.
2. DE-based differential interactions from pseudobulk DE statistics (`df_to_lr`), classes Up / Down in test.
3. Per-sample scores decomposed with Tensor-cell2cell; rank selected by a robust elbow (`select_rank`).
4. Factor loadings tested between conditions (Mann-Whitney + OLS with covariate, BH).

## Example Queries

- "Run LIANA cell-cell communication for IPF vs Control."
- "Which ligand-receptor interactions are up in IPF between fibroblasts and macrophages?"
- "Decompose cell-cell communication per sample with Tensor-cell2cell."
- "Test whether a communication factor differs between conditions adjusting for study."

## Example Output

Parameter template excerpt (`params.yaml`):

```yaml
ccc:
  groupby: clusterName
  sample_key: sampleName
  condition: meta_Diagnosis
  conditions: [Control, IPF]
  layer: lognorm
  resource: consensus
  n_perms: 1000
```

## Output Structure

### 3. Outputs (suggested names)
`liana_consensus_by_condition.csv.gz`, `liana_consensus_condition_comparison.csv.gz`, `liana_de_based_ccc.csv.gz`,
`liana_by_sample.csv.gz` (`adata.uns["liana_res"]` after step 3), `tensor_factors_{samples,lr,sender,receiver}.csv`,
`tensor_factor_tests.csv`.

## Dependencies

**Required**: python 3.10 with liana 1.10.0, cell2cell 0.9.0, tensorly, kneed, scanpy, anndata, numpy, pandas, scipy, statsmodels, plotnine, matplotlib, seaborn. No R needed. Tested versions and compute needs: `requirements.md`.

**Optional**: none.

### 4. Runtime (measured, project 632 geosketch: 50k cells, 79 samples, 38 cell types)
consensus per condition (1,000 perms) 9 min; DE-based 3 min; `by_sample` ~50 min (single-threaded) and a ~600 MB CSV;
rank selection on the full 79 x ~3,000 x 38 x 38 masked tensor did not finish ranks 1-15 within 4 h -> filter cell types
(`tensor_min_sample_frac`), `tensor_upper_rank: 10`, `tensor_runs: 3`, and cache the per-sample scores.

## Gotchas

### 6. Pitfalls (seen in practice)
- Masked non-negative CP (`how="outer_cells"` with many rare cell types) scales badly: restrict the tensor cell types.
- `li.pl.dotplot(source_labels/target_labels)` raises `ValueError: [...] not found in liana_res['source']` if a label is
  absent from that condition -> `cc.focus_labels()`.
- `c2c.analysis.run_tensor_cell2cell_pipeline(rank=None)` crashes with `int() argument ... NoneType` when the elbow curve
  has no knee -> use `cc.select_rank()`; it also suppresses cell2cell's misleading "rank at the elbow is: 1" print.
- liana >= 1.11 needs Python >= 3.11; pin 1.10.0 on 3.10.
- Few cells per sample (e.g. a geometric sketch) make per-sample scores noisy; interpret condition effects on full data.
- A factor that tracks the study covariate is batch, not biology - always report the covariate-adjusted test.

## Safety

- Data stay on the project file system; nothing is uploaded.
- Interpret condition effects on full data; the geosketch run is noisy per sample.

## Agent Boundary

The agent chooses the parameters with the analyst and explains the results; `ccc_liana.py` executes the analysis. The agent does not change the rank-selection or test rules without the analyst's agreement.

## Integration with Bio Orchestrator

**Trigger conditions**: requests for cell-cell communication analysis (LIANA+ / Tensor-cell2cell) on an AnnData object.

**Chaining partners**:
- `sc-rnaseq-base-skill`: provides the project object and geosketch / full switch.
- `sc-pseudobulk-dge-glmgampoi`: provides the per-cell-type DE table for the DE-based step.
- `general-figure-and-sample-styles-skill`: figure style and colours.

## Maintenance

- **Review cadence**: when liana, cell2cell or Python version support changes (`requirements.md` lists tested versions).
- **Staleness signals**: new liana-py release; changes to the Tensor-cell2cell API.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- [sc-best-practices, Cell-cell communication](https://www.sc-best-practices.org/mechanisms/cell_cell_communication.html)
- Dimitrov et al. 2022 (LIANA, Nat Commun) and 2024 (LIANA+, Nat Cell Biol).
- Armingol et al. 2022 (Tensor-cell2cell, Nat Commun).
