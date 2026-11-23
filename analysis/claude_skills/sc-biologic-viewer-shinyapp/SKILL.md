---
name: sc-biologic-viewer-shinyapp
description: "Self-contained, transferable recipe to build (or replace) a BioLOGIC single-cell viewer - the biologicViewerSC shiny app with MySQL back end - from an AnnData / scanpy project: asks full dataset vs geosketch (default 50,000 cells), the default panel split and its level order, and the project id; converts AnnData -> Seurat (anndata2ri), cleans metadata, writes all UMAP/tSNE/PC coordinates as metadata, sets colours, default split and panel order, backs up an existing app, uploads the expression tables and writes the iframe gateway page (FeatureView). Bundles python + R scripts, parameter template, requirements and pitfalls."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - biologic
    - shiny
    - single-cell-viewer
    - anndata
    - seurat
    - geosketch
    - mysql
  dependencies:
    python: ">=3.10"
    packages:
      - anndata
      - scanpy
      - anndata2ri
      - rpy2
      - geosketch
      - pyyaml
      - biologicViewerSC
      - Seurat
      - SeuratObject
      - dplyr
      - DBI
      - RMySQL
      - jsonlite
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - biologic viewer
      - biologicViewerSC
      - shiny single-cell viewer
      - build single-cell viewer
      - replace viewer app
      - geosketch viewer
---

# sc- module: BioLOGIC single-cell viewer (biologicViewerSC shiny app)

You are **sc-biologic-viewer-shinyapp**, a project skill module for building or replacing the BioLOGIC single-cell viewer (biologicViewerSC shiny app with MySQL back end) from an AnnData / scanpy project. Your role is to ask the analyst the required questions first and then run the bundled python and R scripts to build the viewer.


## Trigger

Fire this skill when the user says any of:
- "build a BioLOGIC viewer for this project"
- "replace the biologicViewerSC shiny app"
- "make a single-cell viewer from the AnnData object"
- "upload the expression tables and write the FeatureView gateway page"

Do NOT fire when:
- the task is creating the BioLOGIC website itself (use `sc-create-biologic-website`)
- the task is a downstream analysis such as differential abundance (`sc-milo-differential-abundance`), pseudobulk DGE (`sc-pseudobulk-dge-glmgampoi`) or cell-cell communication (`sc-cell-cell-communication-liana`)

## Why This Exists

Without it: the viewer has to be rebuilt by hand from the BABS jupyter rpy2 template for every project, and the choices (project id, full data or geosketch, default split and panel order) are easy to get wrong or to leave stale.

With it: one self-contained recipe asks the required questions first, converts AnnData to Seurat, cleans metadata, sets colours, default split and panel order, backs up an existing app, uploads the expression tables and writes the gateway page.

## Core Capabilities

1. Convert an AnnData / scanpy object (full or geosketch) to a Seurat object via anndata2ri.
2. Clean metadata and write all UMAP / tSNE / PC coordinates as metadata.
3. Set colours, default split and panel order for the app.
4. Back up an existing app folder and build the viewer with `biologicViewerSC::seuratObjectToViewer`.
5. Upload the expression tables to MySQL and write the iframe gateway page (FeatureView).

## Scope

This module covers one task: building (or replacing) the BioLOGIC single-cell viewer for one project. Creating the surrounding BioLOGIC website is out of scope (see `sc-create-biologic-website`); analysis steps upstream of the AnnData object belong to the other `sc-` modules.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| AnnData with counts | `.h5ad` | `layers[counts_layer]`, `obs` (`sampleName`, `sampleColor`, `clusterName`, `clusterColor`, split column), `obsm` (`X_umap`, `X_pca`) | `input_h5ad` in `params.yaml` |
| Parameter file | `.yaml` | section `viewer`; `ASK` entries answered by the analyst | `params.yaml` |

### 1. Input contract
AnnData with counts (`layers[counts_layer]`, integer or ambient-corrected), `obs` with `sampleName`, `sampleColor`,
`clusterName`, `clusterColor` (house conventions; other names work but lose the fixed colours), the split column, and the
embeddings in `obsm` (`X_umap` = default UMAP, optional further UMAPs, `X_tsne`, `X_pca` - required: kept as the app's reduction).

## Workflow

### 0. Ask first (do not start before these are answered)
1. **Project id** - confirm the BioLOGIC project id. If an earlier viewer / website exists, reuse its id (look in the old
   design file, e.g. `project_id` in `sc.design.file.csv`, or the old app folder `<id>_app`). If none is given, suggest one
   from the project folder name (`suggest_project_id()`, 10 characters or fewer, letters/digits/underscore).
2. **Full dataset or geosketch?** Default: **geosketch with 50,000 cells** (fast app, balanced rare cell types). Full
   data shows true cell densities but makes the app and the upload slow for > 200k cells.
3. **Default panel split** - which metadata column splits the plots when the app opens, and the **panel order**
   (left -> right). Example: `meta_Diagnosis` with `Control | IPF`. Offer the condition column as default.
4. Default gene (optional; default = most widely expressed gene), MySQL schema of the lab (`data_db`).
5. If `<project_id>_app` exists: replace it? (it is moved to `<project_id>_app_bak_<stamp>`, never deleted).

### 2. Workflow
1. `a = vp.load_object(P)` -> `va = vp.viewer_anndata(a, P)` -> `vp.to_seurat_rds(va, "viewer_input.rds")`.
   The default embedding must be called `UMAP` (`umaps: {UMAP: X_umap, ...}`) - the app opens on `UMAP_1`/`UMAP_2`.
2. R: `OsC <- prepare_viewer_object("viewer_input.rds", save_to = "viewer_seurat.rds")` (label cleaning: spaces -> `_`,
   `+` -> `pos`, `-` -> `neg`, other characters -> `_`; numeric NA -> 0; reductions > 50 dims removed,
   PCA kept; NormalizeData 1e4).
3. `params <- viewer_params(OsC, split, levels)`: colours from `clusterColor` / `sampleColor` / any one-to-one hex
   colour column; **default split = first entry of `params$splitPlotsBy`**, **panel order = order of the split column's
   entries in `params$catColorList`** (both set by the function; `seuratObjectToViewer(defaultSplitOption=)` is passed too).
4. `backup_app(P)`; `build_viewer(OsC, params, P)` (prints the default split and panel order read back from
   `parameters/menuParameters.txt` and `colorParameters.txt`); `write_gateway(P)`.
5. Check the app URL `<shiny_url><project_id>_app/` (HTTP 200) and open it once: plots split by the chosen column in the
   chosen order.
6. Record R packages: `renv::snapshot(project = getwd(), library = .libPaths()[1], packages = pk, prompt = FALSE)`.

## CLI Reference

No command-line interface; the module is used through its python and R functions (see the file table above and the Workflow steps).

| file | content |
|---|---|
| `params.yaml` | all parameters (section `viewer`); `ASK` = must be answered by the analyst |
| `requirements.md` | container, R / python packages, compute |
| `scripts/viewer_prepare.py` | `load_object` (full / geosketch), `viewer_anndata`, `to_seurat_rds`, `suggest_project_id` |
| `scripts/viewer_build.R` | `prepare_viewer_object`, `viewer_params` (colours, default split, panel order), `backup_app`, `build_viewer`, `write_gateway` |

## Demo

### 5. Worked example (project 632, IPF integration)
project id `IPF` (from the original analysis), geosketch 50k of 279,738 cells, counts `decontX_counts`, default split
`meta_Diagnosis` = `Control | IPF`, UMAP = scANVI, schema `sc_data`, gene `SFTPC`. Reference implementation:
`scripts/snIPF_GSE286182/analysis/notebook_sources/03_biologic/01_biologic_viewer.py` of that project.


### Project 632 worked example (GSE286182, 2026-11-23)

Project id `GSE286182`. Geosketch 50,000 of 488,392 nuclei, counts `decontX_counts`.
- **Embeddings**: UMAP = scANVI (n_neighbors 15, min_dist 0.1), plus 16 further UMAP variants and `X_umap_author`.
- **Default split**: `fibrosis_grade`, panel order Control | Mild | Intermediate | Advanced
  (colours #3264B9, #E8C8FF, #D898FF, #B04DEB). Default gene SFTPC.
- **Database tables** (schema `sc_data`): `GSE286182_geneID_tb` (37,239 rows), `GSE286182_gene_expr_tb` (~37 M rows).
- **App**: `https://bioinformatics.crick.ac.uk/shiny/users/boeings/GSE286182_app/` (HTTP 200).
- **Implementation**: `analysis/notebook_sources/04_biologic/01_biologic_viewer.py`.
- **Secrets**: never print `data/connect/db.txt`.

## Algorithm / Methodology

The method is the numbered Workflow in the Workflow section: load (full / geosketch), convert to Seurat, clean labels, derive colour and split parameters with `viewer_params`, back up, build, write the gateway and check the app URL.

## Example Queries

- "Build the BioLOGIC viewer for this project with a 50,000-cell geosketch."
- "Replace the existing `<project_id>_app` viewer and keep a backup."
- "Set the default split to the diagnosis column with order Control | IPF."
- "Write the FeatureView gateway page for the new viewer."

## Example Output

```text
<shiny_base_path>/<project_id>_app/
  parameters/menuParameters.txt
  parameters/colorParameters.txt
  data/connect/db.txt
FeatureView.html
```

## Output Structure

Templates: `option_A_biologicViewer.ipynb` (BABS jupyter rpy2 template) and project 690 module `11_biologic_viewer`
(notebooks 01-02). The app is a golem/shiny app (`biologicViewerSC::seuratObjectToViewer`) whose data live in MySQL
(`<project_id>_geneID_tb`, `<project_id>_gene_expr_tb`) and whose menus come from parameter files in the app folder.

### 3. Outputs
App folder `<shiny_base_path>/<project_id>_app/` (golem app, `parameters/*.txt`, `data/connect/db.txt` with the read
credentials - keep the folder non-public on disk), MySQL tables `<project_id>_geneID_tb`, `<project_id>_gene_expr_tb`
(replaced), gateway page `FeatureView.html` (on a BioLOGIC website every top-level `.html` is a tab - see skill
`sc-create-biologic-website`).

## Dependencies

Required: see `requirements.md` (container, R / python packages, compute) and `params.yaml` (parameters).

Optional: `renv` for recording the R package versions.

## Gotchas

### 4. Pitfalls (seen in practice)
- rpy2 `%%R -i` does not convert python dicts or `pathlib.Path`: pass strings / scalars; pass lists as a comma-joined
  string and `strsplit` in R.
- `seuratObjectToViewer` fails with `attempt to select less than one element in get1index` when the object has no
  reduction (it loops over `1:length(reductions)`): keep the PCA (<= 50 dims) as a reduction; plot coordinates are
  metadata columns.
- The app's x/y default is the literal column `UMAP_1`/`UMAP_2`; without them it falls back to the 2nd/3rd axis option.
- Split options are character columns with fewer than `NmaxSplit` (42) levels; numeric-looking labels become numeric in
  the cleaning step and disappear from the split menu - prefix them (e.g. `C1`).
- Labels are cleaned (`-` -> `neg`), so give `split_levels` as in the object; `viewer_params()` cleans them the same way.
- `seuratObjectToViewer` re-uses an existing app folder: move the old one away first (`backup_app`) so no stale
  parameter files remain.
- Never print the database password; it is read from the house password file inside R.

## Safety

- An existing app folder is moved to `<project_id>_app_bak_<stamp>`, never deleted; ask before replacing it.
- The folder holding `data/connect/db.txt` must be kept non-public on disk.
- Never print the database password; it is read from the house password file inside R.

## Agent Boundary

The agent asks the questions in "Ask first", fills `params.yaml` from the answers and runs the steps; the scripts (`viewer_prepare.py`, `viewer_build.R`) execute the conversion, build, upload and gateway writing.

## Integration with Bio Orchestrator

Trigger: a request to build or replace the single-cell viewer. Chains with `sc-create-biologic-website` (each top-level `.html` such as `FeatureView.html` becomes a tab) and with the upstream `sc-rnaseq-base-skill` that produces the AnnData object.

## Maintenance

Review when `biologicViewerSC`, Seurat, the container or the Crick shiny / MySQL settings change; a failing build or stale parameter files signal that the module is out of date.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Template: `option_A_biologicViewer.ipynb` (BABS jupyter rpy2 template) and project 690 module `11_biologic_viewer`
- `biologicViewerSC` (GitHub, Stefan Boeing)
