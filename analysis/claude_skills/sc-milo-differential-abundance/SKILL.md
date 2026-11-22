---
name: sc-milo-differential-abundance
description: "Self-contained, transferable recipe for Milo neighbourhood differential abundance (miloR) between two conditions in single-cell RNA-seq from an AnnData: kNN graph on a batch-corrected embedding, refined neighbourhoods, edgeR QL testNhoods with study covariate (automatic rank check) and graph-overlap spatial FDR, majority cell-type annotation with a Mixed label, groupNhoods with fallback, python plots (neighbourhood graph on UMAP, beeswarm, volcano, MA). Bundles python + R scripts, parameter template, pinned requirements and pitfalls; works in any pipeline."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - differential-abundance
    - milo
    - miloR
    - neighbourhoods
  dependencies:
    python: ">=3.10"
    packages:
      - anndata
      - numpy
      - pandas
      - matplotlib
    r_packages:
      - miloR
      - SingleCellExperiment
      - BiocParallel
      - edgeR
      - data.table
      - Matrix
      - igraph
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - milo
      - miloR
      - neighbourhood differential abundance
      - differential abundance within cell types
      - DA neighbourhoods
      - beeswarm differential abundance
---

# sc- module: Milo neighbourhood differential abundance

You are **sc-milo-differential-abundance**, a self-contained single-cell analysis recipe module. Your role is to run
Milo neighbourhood differential abundance (miloR) between two conditions from an AnnData object and to report the results.

## Trigger

**Fire this skill when the user says any of:**
- "Milo" / "miloR"
- "neighbourhood differential abundance"
- "differential abundance within cell types" / "without cluster boundaries"
- "DA neighbourhoods", "beeswarm plot of differential abundance"

**Do NOT fire when:**
- the question is about cell-type proportions per sample (use `sc-cell-proportion-analysis`);
- the question is about differential gene expression (use `sc-pseudobulk-dge-glmgampoi`).

## Why This Exists

- **Without it**: abundance shifts are tested only per annotated cell type, so changes inside a cell type are missed,
  and the miloR set-up (graph, design rank, spatial FDR, annotation) is rebuilt by hand for every project.
- **With it**: one bundled python + R recipe with a parameter template, pinned requirements and documented pitfalls.

References: Dann et al. 2022, Nat Biotechnol 40:245 (Milo); https://github.com/MarioniLab/miloR; sc-best-practices,
*Compositional analysis* (https://www.sc-best-practices.org/conditions/compositional/). Milo tests abundance in
overlapping kNN neighbourhoods, so it finds shifts **within** cell types without cluster boundaries.

## Core Capabilities

1. **Inputs for miloR**: export cells, embedding and sample sheet from an AnnData object.
2. **Milo testing**: kNN graph on a batch-corrected embedding, refined neighbourhoods, edgeR QL `testNhoods` with study
   covariate (automatic rank check) and graph-overlap spatial FDR.
3. **Annotation and grouping**: majority cell-type annotation with a Mixed label, `groupNhoods` with fallback.
4. **Plots**: neighbourhood graph on UMAP, beeswarm, volcano, MA (python).

### Files in this module

| file | content |
|---|---|
| `requirements.md` | R / python versions, renv note, compute |
| `params.yaml` | parameters (section `milo`) |
| `scripts/milo_io.py` | input export, result import, plots, per-cell-type summary, geosketch switch |
| `scripts/milo_da.R` | `run_milo()`: graph, neighbourhoods, counts, design choice, testNhoods, annotation, grouping, exports |

## Scope

One task: Milo neighbourhood differential abundance between two conditions. Cell-type proportion tests and differential
gene expression are handled by the sibling modules named under Trigger.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| AnnData | `.h5ad` | `obsm[embedding]`, `obsm[umap]`, `obs[sample]`, `obs[celltype]`, `obs[factor]` | project full object |
| Parameter file | `.yaml` | section `milo` | `params.yaml` |

### 1. Input contract
AnnData with `obsm[embedding]` (batch-corrected latent space, e.g. scVI/scANVI/Harmony; the same one the UMAP is built
from), `obsm[umap]`, `obs[sample]`, `obs[celltype]`, `obs[factor]` (two levels), optional covariates constant per sample.
**Use the full object for interpretation** - a geometric sketch distorts cell density (fine as a smoke test).

## Workflow

### 2. Workflow
1. `d = mi.write_inputs(adata, P, out_dir)` (fails early if the embedding is missing).
2. R: `source("scripts/milo_da.R"); run_milo(out_dir, k, d, prop, numerator, denominator, covariates, alpha = spatial_fdr,
   mixed = mixed_frac, max_lfc_delta, n_cpu)`. Design = first full-rank of `~ 0 + group + covariates`, `~ 0 + group`;
   contrast `group<num> - group<den>`; `fdr.weighting = "graph-overlap"`; DA = up / down at SpatialFDR < alpha.
3. `da, edges = mi.read_results(out_dir, adata, P)`; `figs = mi.plots(da, edges, P, celltype_colors)`; `mi.per_celltype(da)`.
   Report: parameters table, neighbourhood size histogram (guide: mean size > 5 x number of samples), neighbourhood graph by
   cell type and by DA logFC, beeswarm per cell type, volcano / MA / P-value histogram, tables.
4. Geosketch / full switch via `mi.resolve_object_mode()`; outputs in `<out>/milo/{geosketch|full}/`.

## CLI Reference

No stand-alone command-line interface; the module is used from a notebook or Quarto chapter:

```python
import milo_io as mi
P = mi.load_params("design.yaml", "milo")
mi.write_inputs(adata, P, out_dir)
# R: source("milo_da.R"); run_milo(out_dir, k, d, prop, num, den, covariates, alpha, mixed, max_lfc, n_cpu)
da, edges = mi.read_results(out_dir, adata, P)
figs = mi.plots(da, edges, P, celltype_colors)
```

## Demo

### 4. Smoke test
3,000 cells / 6 samples, `k: 30`: ~2 min. Expect few or no DA neighbourhoods.

### 6. Worked example (project 632, IPF vs Control)
`embedding` = rep chosen by the integration benchmark (scANVI, 30 dims), `covariates: [meta_Dataset]`, `k: 50`, `prop: 0.05`.
Reference implementation: `analysis/notebook_sources/02_dge_analysis/10_da_milo.py` of that project.

## Algorithm / Methodology

1. Build the kNN graph on the batch-corrected embedding and sample refined neighbourhoods (`k`, `prop`).
2. Count cells per neighbourhood and sample; choose the first full-rank design of `~ 0 + group + covariates`, `~ 0 + group`.
3. Test with edgeR QL (`testNhoods`), graph-overlap spatial FDR; DA at SpatialFDR < `spatial_fdr`.
4. Annotate neighbourhoods by majority cell type (below `mixed_frac` -> Mixed); group neighbourhoods (`max_lfc_delta`).

**Key parameters** (from `params.yaml`): `k: 50`, `prop: 0.05`, `spatial_fdr: 0.1` (Dann et al. 2022), `mixed_frac: 0.7`,
`max_lfc_delta: 2`.

## Example Queries

- "Run Milo differential abundance for IPF vs Control."
- "Which neighbourhoods change in abundance within the fibroblasts?"
- "Make a beeswarm plot of Milo DA per cell type."
- "Test differential abundance without relying on cluster boundaries."

## Example Output

Parameter template excerpt (`params.yaml`):

```yaml
milo:
  embedding: X_scANVI
  k: 50
  prop: 0.05
  factor: meta_Diagnosis
  numerator: IPF
  denominator: Control
  covariates: [meta_Dataset]
  spatial_fdr: 0.1
```

## Output Structure

### 3. Outputs
`milo_input_*.csv`, `milo_da_results.csv`, `milo_nhood_graph_edges.csv`, `milo_parameters.csv` (+ per-cell-type table).

```
<out>/milo/{geosketch|full}/
├── milo_input_*.csv
├── milo_da_results.csv
├── milo_nhood_graph_edges.csv
└── milo_parameters.csv
```

## Dependencies

**Required**: R 4.5 with miloR, SingleCellExperiment, BiocParallel, edgeR, data.table, Matrix, igraph; python 3.10 with
anndata, numpy, pandas, matplotlib. Tested versions and compute needs: `requirements.md`.

**Optional**: rpy2 when R runs inside a notebook.

## Gotchas

### 5. Pitfalls (seen in practice)
- Barcodes containing `|` (e.g. `Sample|BARCODE`): reading the inputs without an explicit separator made
  `identical(rownames(emb), barcodes)` fail (most likely `data.table::fread` separator auto-detection picking `|`).
  `run_milo()` reads with `sep = ","` and character barcodes, which fixed it.
- miloR must be installed where the active R library is (renv projects ignore user libraries).
- A 1-row dummy assay keeps the SingleCellExperiment small - Milo only needs the embedding and the metadata.
- Large neighbourhood graphs: draw edges with one `LineCollection` (a per-edge plot loop is very slow).

## Safety

- Data stay on the project file system; nothing is uploaded.
- Interpret DA results on the full object; the geosketch run is a smoke test only.

## Agent Boundary

The agent chooses the parameters with the analyst and explains the results; `milo_io.py` and `milo_da.R` execute the
analysis. The agent does not change the spatial FDR threshold or the design rules without the analyst's agreement.

## Integration with Bio Orchestrator

**Trigger conditions**: requests for Milo or neighbourhood-level differential abundance on an AnnData object.

**Chaining partners**:
- `sc-rnaseq-base-skill`: provides the project object, embedding and geosketch / full switch.
- `sc-cell-proportion-analysis`: cell-type level composition tests on the same samples.
- `general-figure-and-sample-styles-skill`: figure style and colours.

## Maintenance

- **Review cadence**: when miloR, edgeR or Bioconductor releases change (`requirements.md` lists tested versions).
- **Staleness signals**: new miloR major release; changes to `testNhoods` or `groupNhoods` arguments.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Dann et al. 2022, Nat Biotechnol 40:245 (Milo).
- [miloR](https://github.com/MarioniLab/miloR)
- [sc-best-practices, Compositional analysis](https://www.sc-best-practices.org/conditions/compositional/)
