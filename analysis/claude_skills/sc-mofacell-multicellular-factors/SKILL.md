---
name: sc-mofacell-multicellular-factors
description: "Self-contained, transferable recipe for MOFAcell multicellular factor analysis of single-cell RNA-seq (Ramirez Flores et al. 2023) with liana-py, decoupler, muon/mofapy2 and edgeR: first a sample-covariate table, ComplexHeatmap and covariate-association (confounding) matrix; then pseudobulk views per cell type, filterByExpr, TMM + log2CPM, lowess-trend HVGs, removal of other cell types' markers, CLR composition view, identity-score masking, MOFA with ARD and seed stability; then variance explained, factor-covariate tests, scores, loadings and PROGENy / CollecTRI / Hallmark ulm enrichment. Bundles python + R scripts, parameter template and pinned requirements; works in any pipeline."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - MOFAcell
    - MOFA
    - multicellular-factors
    - pseudobulk
    - liana
    - decoupler
  dependencies:
    python: ">=3.10"
    packages:
      - muon
      - mofapy2
      - mudata
      - liana
      - decoupler
      - statsmodels
      - scanpy
      - anndata
      - numpy
      - pandas
      - scipy
      - h5py
      - matplotlib
      - seaborn
    r_packages:
      - edgeR
      - ComplexHeatmap
      - circlize
      - RColorBrewer
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - MOFAcell
      - MOFA
      - multicellular factors
      - multicellular programmes
      - pseudobulk views per cell type
      - factor covariate association
---

# sc- module: MOFAcell multicellular factor analysis

You are **sc-mofacell-multicellular-factors**, a project skill module for MOFAcell multicellular factor analysis of single-cell RNA-seq. Your role is to build the sample-covariate table, fit the MOFA model on per-cell-type pseudobulk views and interpret the resulting factors.

## Trigger

**Fire this skill when the user says any of:**
- "MOFAcell" / "MOFA" on single-cell data
- "multicellular factors" / "multicellular programmes"
- "pseudobulk views per cell type"
- "factor covariate association", "variance explained per view"

**Do NOT fire when:**
- Pseudobulk differential expression is requested (use `sc-pseudobulk-dge-glmgampoi`).
- Cell-cell communication is requested (use `sc-cell-cell-communication-liana`).
- Cell-type proportion testing is requested (use `sc-cell-proportion-analysis`).
- Neighbourhood differential abundance is requested (use `sc-milo-differential-abundance`).

## Why This Exists

**Without it:** multicellular factor analysis has to be rebuilt for each project, including covariate QC, view selection, marker removal and seed stability.

**With it:** a self-contained recipe bundles python and R scripts, a parameter template and pinned requirements, so the analysis runs in any pipeline.

## Core Capabilities

1. Sample-covariate table, ComplexHeatmap and covariate-association (confounding) matrix.
2. Pseudobulk views per cell type with filterByExpr, TMM + log2CPM and lowess-trend HVGs.
3. Removal of other cell types' markers, CLR composition view and identity-score masking.
4. MOFA with ARD and seed stability.
5. Variance explained, factor-covariate tests, scores and loadings.
6. PROGENy / CollecTRI / Hallmark ulm enrichment of the loadings.

## Scope

This module covers one task: MOFAcell multicellular factor analysis from an AnnData object with raw counts. Differential expression, cell-cell communication, proportion testing and differential abundance are handled by sibling modules (`sc-pseudobulk-dge-glmgampoi`, `sc-cell-cell-communication-liana`, `sc-cell-proportion-analysis`, `sc-milo-differential-abundance`).

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| AnnData | `.h5ad` | `layers[counts_layer]`, `obs[sample]`, `obs[celltype]` | `adata.h5ad` |
| Sample metadata table | `.csv` | index = sample; design, clinical and technical covariates | `samples_meta.csv` |
| Parameter template | `.yaml` | section `mofa` | `params.yaml` |

### 1. Input contract
- AnnData with `layers[counts_layer]` (raw integer counts), `obs[sample]`, `obs[celltype]` (+ optional colour column).
- Sample metadata table (index = sample) with design, clinical and technical covariates.
- For the covariate QC summaries: cell-level QC columns (`qc_columns`) of the **full** object.
- Internet on the compute node for decoupler networks (OmniPath), or pre-downloaded network tables.

## Workflow

### 2. Workflow (`import mofacell as mf`)
**A. Covariates (always first)**
1. `cov = mf.sample_covariates(full_obs, samples_meta, P)` (+ flags such as metadata vs inferred sex mismatch).
2. R `covariate_heatmap(cov_csv, fig_stem, groups = list(design = ..., clinical = ..., technical = ...), split_col = <condition>)`.
3. `A = mf.covariate_association(cov, cats, nums)` heatmap: values near 1 between technical covariates and condition / study
   are confounding that no model can separate. Save `sample_covariates.csv` (model input).

**B. Model**
4. `P = mf.effective_params(P, use_sketch)` (sketch-only relaxed thresholds, say so in the report);
   `views, summary, ncell = mf.select_views(adata.obs, P)` - bar plot of fraction of samples with a profile; stop if < 2 views.
5. Background markers: `pb_csv, meta_csv = mf.pseudobulk_all(adata, P, out_dir)`; R `edger_markers(pb_csv, meta_csv, marker_csv,
   fdr, lfc, method)` (`~ 0 + ct + sample`, each ct vs mean of the rest; `method = "voom"` (limma, default) or `"edgeR"` QL -
   edgeR did not finish within 2 h for 906 profiles x 112 coefficients); `markers = tab[tab.marker].groupby("clusterName").gene.apply(list).to_dict()`.
6. `mdata = mf.build_views(adata, views, P)`; `mask = mf.mask_identity(mdata, marker_table, P)`; `hvg = mf.normalise_hvg(mdata, markers)`.
7. `mdata = mf.add_composition(mdata, ncell, cov.set_index(sample))`; `stab, r2 = mf.fit_mofa(mdata, P, out_dir)`; write
   `mdata.write(<out>/mofacell_mdata.h5mu)` (convert object columns of `mdata.obs` to str first).

**C. Interpretation**
8. Active factors: `r2.sum(0) >= min_factor_r2`. R2 heatmap (views x factors) + total per view.
9. `Z, L = mf.factors_loadings(mdata)`; `assoc = mf.factor_covariate_tests(Z, cov.set_index(sample), P, active)` heatmap
   (-log10 p; `*` p < 0.05, `**` BH < 0.05).
10. Score plots by condition coloured by study (one per factor); top-10 gene loadings per cell type and factor (heatmap,
    grey = not an HVG); composition loadings (bars).
11. `enr = mf.ulm_enrichment(L, Z, P)` - heatmaps per resource and factor (`*` BH < 0.05 within cell type), table.
12. Geosketch / full switch via `mf.resolve_object_mode()`; outputs in `<out>/mofa/{geosketch|full}/`.

## CLI Reference

No command-line interface; the scripts are imported as `import mofacell as mf` (python) and sourced in R (`edger_markers()`, `covariate_heatmap()`).

| file | content |
|---|---|
| `requirements.md` | versions (muon 0.1.7, mofapy2 0.7.2, liana 1.10.0, decoupler 2.1.4, edgeR 4.8.2, ...), install, internet note |
| `params.yaml` | parameters (section `mofa`) |
| `scripts/mofacell.py` | covariates, association, view selection, pseudobulk, views, masking, TMM/HVG, composition, MOFA fit + seeds, tests, enrichment |
| `scripts/mofacell.R` | `edger_markers()` (background markers), `covariate_heatmap()` (ComplexHeatmap) |

## Demo

### 4. Smoke test
3,000 cells / 6 samples with `min_cells: 10`, `min_counts: 200`, `min_sample_frac: 0.5`, `n_seeds: 1`: ~5 min for A-C.

### 6. Worked example (project 632, IPF vs Control, 79 samples, 3 studies)
Covariates from GEO metadata (`meta_*`), inferred-sex mismatch flag, QC from the full object; `n_factors: 6`.
Reference implementation: `analysis/notebook_sources/02_dge_analysis/11-13_mofa_*.py` of that project.

## Algorithm / Methodology

Each cell type's pseudobulk expression is one view; factors are coordinated multicellular programmes varying across samples.

Parameters are set in `params.yaml` (section `mofa`); the factor model is MOFA with ARD (`n_factors`, `n_seeds`, `n_iterations`), and active factors are selected by `min_factor_r2`.

## Example Queries

- "Run MOFAcell on the IPF object with one view per cell type."
- "Build the sample-covariate table and check confounding between study and condition."
- "Which MOFA factors are associated with diagnosis, and are they driven by study?"
- "Run PROGENy and CollecTRI enrichment on the factor loadings."

## Example Output

```
sample_covariates.csv
covariate_association.csv
view_selection.csv
r2_per_view_factor.csv
factor_scores.csv
factor_covariate_association.csv
```

## Output Structure

### 3. Outputs
`sample_covariates.csv`, `covariate_association.csv`, `view_selection.csv`, `pseudobulk_all_*.csv*`, `celltype_markers.csv`,
`identity_score_masking.csv`, `view_genes_hvg.csv`, `mofacell_model_K<n>.hdf5`, `seed_runs/`, `factor_seed_stability.csv`,
`r2_per_view_factor.csv`, `mofacell_mdata.h5mu`, `factor_scores.csv`, `loadings_long.csv.gz`, `factor_covariate_association.csv`,
`top_loadings.csv`, `loading_enrichment.csv.gz`.

## Dependencies

**Required:** python 3.10 with muon, mofapy2, mudata, liana, decoupler, statsmodels, scanpy, anndata, numpy, pandas, scipy, h5py, matplotlib, seaborn; R with edgeR, ComplexHeatmap, circlize, RColorBrewer. Versions are pinned in `requirements.md`.

**Optional:** pre-downloaded network tables when the compute node has no internet access.

## Gotchas

### 5. Pitfalls (seen in practice)
- A factor associated with the study covariate reflects batch, not disease - always test condition and study.
- Pass counts (not log values) to `adata_to_views` / `dc.pp.pseudobulk` (set `X = layers[counts]`).
- `scipy.stats.kruskal` raises `ValueError: All numbers are identical` on tiny data - skip untestable pairs (done in
  `factor_covariate_tests`).
- Few cells per sample (e.g. a geometric sketch): article thresholds leave too few views (project 632 sketch, ~630 cells
  per sample: 1 view at 25 cells / 75% of samples, 6 views at 10 / 50%) -> `geosketch_overrides`; the composition view
  does not reflect the tissue.
- Install with pip constraints so the existing scanpy / numpy stack stays unchanged.
- `mdata.write()` fails on mixed-type object columns in `obs` - cast to str.

## Safety

- Data stays local; only the decoupler network resources (OmniPath) require internet, or pre-downloaded network tables.
- Treat covariates near 1 association between technical covariates and condition / study as confounding and report it.
- State in the report when sketch-only relaxed thresholds were used.

## Agent Boundary

The agent decides the covariate groups, the condition and study keys and whether the sketch overrides apply, and it interprets the factors. The scripts (`scripts/mofacell.py`, `scripts/mofacell.R`) execute covariates, view selection, pseudobulk, masking, MOFA fitting, tests and enrichment.

## Integration with Bio Orchestrator

Trigger conditions: a request for multicellular factor analysis of an annotated single-cell object with sample-level metadata. Chaining partners: `sc-rnaseq-base-skill` (preceding object), `sc-pseudobulk-dge-glmgampoi`, `sc-cell-proportion-analysis`, `sc-cell-cell-communication-liana`.

## Maintenance

- Review when the pinned versions in `requirements.md` change or when the decoupler / liana APIs change.
- Staleness signals: import errors for `li.multi.adata_to_views` or `dc.*` functions; changed network resources.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

References: Ramirez Flores et al. 2023, eLife 12:e93161 (MOFAcell); https://github.com/saezlab/MOFAcell; LIANA+ tutorial
https://liana-py.readthedocs.io/en/latest/notebooks/mofacellular.html; Argelaguet et al. 2020 (MOFA+, Genome Biol).
