---
name: sc-rnaseq-base-skill
description: "General approach for single-cell / single-nuclei RNA-seq analyses (project 632 IPF integration and similar): sc-best-practices.org as reference, scanpy by default and Seurat only when needed (AnnData to Seurat one way; R results returned as CSV and merged into the AnnData object), latest objects always saved as project_full.h5ad and project_geosketch.h5ad (50k-cell geosketch), selected embedding copied to X_umap, obs columns sampleName/sampleColor/clusterName/clusterColor plus cta_ annotations, geosketch-first iteration with a full-data switch per section, and a YAML design file plus sample sheet created before the analysis. Loads and follows the project skill modules (report style, folder structure, environment, HPC, figure styles, nf-metro process map)."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - single-cell
    - single-nuclei
    - scanpy
    - seurat
    - geosketch
    - anndata
    - sc-best-practices
    - design-file
  dependencies:
    python: ">=3.10"
    packages:
      - scanpy
      - anndata
      - anndata2ri
      - rpy2
      - geosketch
      - numpy
      - pandas
      - matplotlib
      - pyyaml
    r_packages:
      - Seurat
      - SingleCellExperiment
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - single-cell analysis
      - single-nuclei analysis
      - scRNA-seq base approach
      - geosketch
      - design yaml
      - sample sheet
      - project_full.h5ad
      - scanpy or Seurat
---

# Single-cell / single-nuclei RNA-seq: base approach

You are **sc-rnaseq-base-skill**, a project skill module for single-cell / single-nuclei RNA-seq analyses (project 632 IPF integration and similar). Your role is to set the general approach: method choice, object handling, obs conventions, geosketch-first iteration and the design file, and to load and follow the other project skill modules.

## Trigger

**Fire this skill when the user says any of:**
- "single-cell analysis" / "single-nuclei analysis" / "scRNA-seq analysis" for this project or a similar one
- "geosketch" or "full-data switch"
- "design file" / "design yaml" / "sample sheet"
- "project_full.h5ad" / "project_geosketch.h5ad"
- "scanpy or Seurat", "AnnData to Seurat"

**Do NOT fire when:**
- the task is a specific analysis step covered by a recipe module: use `sc-pseudobulk-dge-glmgampoi`, `sc-cell-cell-communication-liana`, `sc-cell-proportion-analysis`, `sc-milo-differential-abundance` or `sc-mofacell-multicellular-factors` (this skill is still loaded alongside them)
- the task is the BioLOGIC viewer or website: use `sc-biologic-viewer-shinyapp` or `sc-create-biologic-website`
- the task is report design, project folders, environment, HPC, figure styles or the process map: use the matching `general-*` module listed in section 0

## Why This Exists

Without it: each single-cell analysis chooses its own tools, object names, obs columns and iteration scheme, R results and AnnData objects drift apart, and parameters are not recorded.

With it: one common approach applies to every analysis. Latest objects are always saved under fixed names, the selected embedding is always `X_umap`, obs columns follow fixed conventions, analyses iterate on the geosketch before the full data, and a design file plus sample sheet exists before the analysis starts.

## Core Capabilities

1. Method choice: sc-best-practices.org as reference, scanpy by default, Seurat only when needed.
2. One-way AnnData to Seurat conversion with R results returned as CSV and merged into the AnnData object.
3. Latest objects saved as `<project_id>_full.h5ad` and `<project_id>_geosketch.h5ad` with md5 and manifest row.
4. Default reduction copied to `obsm['X_umap']`.
5. obs conventions: `sampleName`, `sampleColor`, `clusterName`, `clusterColor` plus `cta_*` annotations.
6. Geosketch-first iteration with a full-data switch per section, and a QC option-scan section for the full-data report.
7. Design YAML file and sample sheet created before the analysis.
8. Loading and following the project skill modules and analysis recipe modules.

## Scope

One task: define the general approach and conventions for single-cell / single-nuclei RNA-seq analyses in a project.

Out of scope (sibling modules): the individual analysis recipes (`sc-pseudobulk-dge-glmgampoi`, `sc-cell-cell-communication-liana`, `sc-cell-proportion-analysis`, `sc-milo-differential-abundance`, `sc-mofacell-multicellular-factors`), the BioLOGIC viewer and website (`sc-biologic-viewer-shinyapp`, `sc-create-biologic-website`), and the `general-*` modules for reports, folders, environment, HPC, figures and the process map.

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Design file | `.design.yaml` | `project`, `documentation`, `objects`, `conventions`, `analysis` | `examples/IPF_legacy.design.yaml` |
| Sample sheet | `.samples.csv` | `sampleName`, `sample_group`, `limsID`, `meta_*`, input `type`/`path`/`gene.column` | `examples/IPF_legacy.samples.csv` |
| Legacy design file | `.csv` | wide, transposed, with section headers | `scripts/snIPF_GSE286182/design/sc.design.file.csv` |
| AnnData object | `.h5ad` | latest state with the obs conventions of the base approach | `<project_id>_geosketch.h5ad` |

### 7. Design file (create before the analysis starts)

- Location: `scripts/<repo>/design/<project_id>.design.yaml` + `<project_id>.samples.csv` (one row per sample), both in git.
  Template: `templates/design.yaml.template`, `templates/samples.csv.template`.
- Format: derived from the legacy CSV design file (`scripts/snIPF_GSE286182/design/sc.design.file.csv`, wide and transposed
  with section headers). `scripts/design_csv_to_yaml.py legacy.csv out_prefix` converts it (`examples/IPF_legacy.*`).
  Sections:
  - `project`: id, name, lab, LIMS id, experiment type, species, Ensembl release, GSE ids, analyst;
  - `documentation`: title, subtitle, abstract;
  - `objects`: dir, fixed names, sketch settings, `use_geosketch`;
  - `conventions`: column names and the colour sheet;
  - `analysis`: QC cut-offs, n_top_genes, n_pcs, regression variables, integration method/batch key, resolution, primary reduction;
  - `reference_gene_sets`, `cell_signatures`, `database`, `app_display` where used.
  The sample sheet has `sampleName`, `sample_group`, `limsID`, `meta_*` attributes, input `type`/`path`/`gene.column`, and optional per-sample QC overrides.
- Fill in what can be found (GEO, existing sample sheets, data folders). **Ask the analyst for anything missing**:
  `load_design()` lists every value still marked `ASK`.
- Improve the design file as the analysis goes on (new fields, decisions). Every analysis section records the parameters it actually used.
- Legacy example note: the sample `path` entries of the old IPF design point to another project (565 colitis cellranger
  outputs) and must be corrected. The old file also lists GSE135893 in addition to GSE136831 / GSE128033.


## Workflow

### 6. Iteration: geosketch first, full dataset after review

For **every new analysis section / chapter and every new analysis module**:
1. Each section has the switch **`USE_GEOSKETCH = True`** (template `templates/analysis_section.qmd.template`;
   default from design `objects.use_geosketch`).
2. Run the **whole module on the geosketch** first. Review rounds update **only** `<project_id>_geosketch.h5ad`; no extra
   intermediate files.
3. The analyst reviews and suggests changes. Iterate on the sketch.
4. **Only after the analyst approves**, set `USE_GEOSKETCH = False` (or the central switch, e.g. `SNIPF632_USE_GEOSKETCH=0`)
   and render the module on the **full** object. This updates `<project_id>_full.h5ad`. The geosketch object and all
   geosketch results are **kept** (results in mode sub-folders `.../<analysis>/{geosketch|full}/`); archive the rendered
   geosketch reports and executed notebooks (e.g. `html_local/<analysis>_geosketch/`, `workdir/<analysis>/notebooks_geosketch_<date>/`)
   before the full run overwrites them. Large full runs go to the HPC (`general-hpc-connection-skill`).
Report which object a figure was made from ("geosketch, 50,000 cells" in the legend).

### 6b. From the geosketch scouting run to the full analysis: QC option-scan section

Option scans done on the geosketch to **choose** settings are part of the record and stay in the full-data report.
When the analysis moves to the full data:

1. Create a report section **"QC: option scans (geosketch)"** (or similar) placed before the first chapter that uses
   the chosen settings, with **one chapter per scan**, e.g.
   - *QC: cell-cycle regression scan* - every regression type tested (none / partial `S - G2M` / full `S`, `G2M`) with
     PCA/UMAP per type, cell-cycle metrics (variance explained by the scores, phase silhouette within cell types,
     co-localisation of proliferating cells with their lineage), best scib total per type, and the decision rule + result;
   - *QC: integration method scan* - UMAPs of **every** method x cell-cycle type (coloured by phase, author/cell-type label,
     dataset), scib-metrics and graph-based metrics tables/heatmaps, training curves, run times, and the selection rule + result;
   - *QC: UMAP parameter sweep* (if one was done) - one UMAP per tested parameter set (`n_neighbors`, `min_dist`, `spread`,
     number of PCs / latent dims, metric), the chosen set marked, with the reason;
   - likewise any other scouting sweep (clustering resolutions, HVG numbers, QC thresholds) that set a parameter.
2. The scan chapters are **pinned to the geosketch** (e.g. `load_input(..., force="geosketch")`) regardless of the
   full-data switch, change **no object**, and reuse the scouting models (scVI/scANVI latents) instead of retraining;
   all other steps are recomputed with fixed seeds so the outputs equal the scouting run. Store their results (scores,
   UMAP coordinates of every option, decision json) in `workdir/<analysis>/<scan>_geosketch/`.
3. The full-data chapter then applies **only the selected option(s)** to all cells (no repeated benchmark unless the
   analyst asks), reads the decision from the scan's json, writes its own `..._full.json`, and shows a concordance check
   against the scouting run on the shared cells (e.g. transferred cell types: % identical, cross-tab heatmap).
4. Legends and the mode banner state that the QC scan chapters show the geosketch scouting run; all other chapters use
   all cells. The scan sections keep their own chapter numbers in the continuous figure/table numbering.

Worked example (project 632): `06a_qc_cell_cycle_scan` and `06b_qc_integration_scan` (geosketch, section
"QC: scouting runs (geosketch)"), then `06_integration` (scANVI, no cell-cycle regression, on all 279,738 cells;
`analysis/notebook_sources/01_main_analysis/` of that project).


## CLI Reference

Repo copy: `<project>/scripts/snIPF_GSE286182/analysis/claude_skills/sc-rnaseq-base-skill/`
(`<project>` = `/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182`).
Helpers: `scripts/sc_base.py`, `scripts/sc_base.R`, `scripts/design_csv_to_yaml.py`. Templates: `templates/`.

No command-line interface except `scripts/design_csv_to_yaml.py`:

```bash
python scripts/design_csv_to_yaml.py legacy.csv out_prefix
```

The other helpers are functions imported from `scripts/sc_base.py` and `scripts/sc_base.R`.

## Demo

`examples/IPF_legacy.design.yaml` and `examples/IPF_legacy.samples.csv` show the legacy IPF design file converted with `scripts/design_csv_to_yaml.py`. `templates/analysis_section.qmd.template` shows an analysis section with the `USE_GEOSKETCH` switch.

## Algorithm / Methodology

### 1. Method choice

- **Reference:** when unsure how to do a step, look first at the single-cell best-practices guide
  https://www.sc-best-practices.org/ and follow its recommendation (cite the chapter in the report).
- **Default: scanpy** (python; scverse tools such as scvi-tools, decoupler, celltypist, milopy/pertpy).
  **Pivot to Seurat (R)** only when the method needed exists only in R or is clearly better there.

### 2. scanpy -> Seurat: one way only

- Convert **AnnData -> Seurat** (`anndata_to_seurat_rds()`: anndata2ri + SingleCellExperiment -> `as.Seurat`, the
  route of the project's notebook template). **Never convert a Seurat object back to AnnData.**
- Run the R package on the Seurat object. **Export its results from `meta.data`** (`export_seurat_results()` in
  `sc_base.R`; embeddings: `export_seurat_reduction()`) to a **CSV keyed by cell id**, then **import them into the
  project AnnData** (`import_r_results()` / `import_r_embedding()`). The AnnData object stays the single source of truth.
- Keep the R results CSV next to the analysis outputs (`workdir/<section>/`), with the R package version in the report.

### 4. Default reduction

The selected best embedding (e.g. `X_umap_harmony`) is **copied to `obsm['X_umap']`** (`set_default_reduction()`),
with its source in `uns['default_reduction']` and a dated history. Plots and downstream tools use `X_umap` unless told
otherwise, so the best option is always obvious.


## Example Queries

- "Start a new single-cell analysis for this project: set up the design file and sample sheet."
- "Should this step run in scanpy or in Seurat?"
- "Run the new section on the geosketch first."
- "The analyst approved the section: render it on the full object."
- "Convert the legacy IPF design file to yaml."

## Example Output

Analysis section header from `templates/analysis_section.qmd.template`:

```python
USE_GEOSKETCH = True              # default; set to False only after the analyst approved this section
SECTION = "<nn>_<section_name>"   # used for output names and the object history
```

## Output Structure

### 3. Objects: always the latest under fixed names

- Two objects per project, in `<project>/data/anndata/` (design `objects.dir`):
  - **`<project_id>_full.h5ad`** (all cells),
  - **`<project_id>_geosketch.h5ad`** (geometric sketch, **50,000 cells** by default; python `geosketch` on `X_pca`).
- Both always hold the **latest, most advanced state**. Every save overwrites the file under the same name (atomic write),
  writes `<file>.md5`, and appends a row to `h5ad_md5_manifest.tsv` (date, md5, cells, genes, notebook, full/sketch).
  `uns['last_written_by']` and `uns['sections_run']` record which section produced the state.
- The sketch is a subset of the full object: all `obsm` embeddings, layers and obs columns are kept unchanged, and nothing is
  recomputed on the sketch. `obs['in_geosketch']` marks the sketch cells in the full object. After a full run the sketch is
  refreshed from the full object with the same cells (`sketch_from_full()`).

### 5. obs conventions

| column | content |
|---|---|
| `sampleName` | sample name (as in the sample sheet) |
| `sampleColor` | HEX colour per sample (from `scripts/<repo>/design/sample.name.and.group.colors.csv`, `general-figure-and-sample-styles-skill`) |
| `sample_group` (+ `groupColor`) | sample group and its base colour |
| `clusterName` | default cluster names |
| `clusterColor` | HEX colour per cluster (also written to `uns['clusterName_colors']` for scanpy) |
| `cta_*` | further cluster / cell-type annotations, e.g. `cta_celltypist_L2`, `cta_ref_transfer` |

`check_conventions()` must pass before every save. Carry these columns through every subset and the Seurat conversion.


## Dependencies

Required: python (scanpy, anndata, numpy, pandas, pyyaml; `geosketch` for the sketch; `anndata2ri` and `rpy2` for the Seurat conversion) as used in `scripts/sc_base.py` and `scripts/design_csv_to_yaml.py`; R with Seurat and SingleCellExperiment for `scripts/sc_base.R`.

Optional: R and the Seurat conversion only when a method exists only in R or is clearly better there; matplotlib for colour handling.

## Gotchas

- You will want to use the results of an R analysis in the AnnData object. Do not convert the Seurat object back to AnnData: convert AnnData -> Seurat only, export the R results from `meta.data` to a CSV keyed by cell id and import them into the project AnnData.
- You will want to run a new section on the full object straight away. Do not: run the whole module on the geosketch first, and set `USE_GEOSKETCH = False` only after the analyst approves.
- You will want to reuse the sample `path` entries of the legacy IPF design. Do not: they point to another project and must be corrected (see the legacy example note in the design file section).

## Safety

### 8. Checklist (every section)

- [ ] Modules of section 0 loaded and followed.
- [ ] Method checked against sc-best-practices when in doubt; scanpy unless R is needed.
- [ ] R only via AnnData -> Seurat; results back as CSV; no Seurat -> AnnData conversion.
- [ ] `USE_GEOSKETCH` switch present; geosketch first; full run only after approval.
- [ ] Full run: geosketch objects/results kept; option scans (cell-cycle regression, integration methods, UMAP sweeps) kept as a QC option-scan section (6b).
- [ ] Latest objects saved as `<project_id>_full.h5ad` / `<project_id>_geosketch.h5ad` with md5 + manifest row.
- [ ] `X_umap` = selected default embedding; `sampleName/sampleColor/clusterName/clusterColor` (+ `cta_*`) checked.
- [ ] Design yaml + sample sheet current; parameters used recorded in the report.

Every save overwrites the latest object atomically and writes an md5 and a manifest row; the geosketch object and geosketch results are kept when the full run is made.

## Agent Boundary

The agent decides the method (scanpy or Seurat), asks the analyst for missing design values, reports which object a figure was made from, and waits for analyst approval before the full run. The scripts (`scripts/sc_base.py`, `scripts/sc_base.R`, `scripts/design_csv_to_yaml.py`) execute loading, conversion, colour assignment, convention checks, saving and design conversion.

## Integration with Bio Orchestrator

Fire this skill at the start of every single-cell / single-nuclei analysis and keep it loaded alongside the module for the current step. Chaining partners are the modules below.

### 0. Skill modules to load and respect throughout every single-cell analysis

Load all of them at the start (`skill("<name>")`; repo copies under `analysis/claude_skills/`):

| module | repo path | governs |
|---|---|---|
| `general-html-report-style` | `analysis/claude_skills/general-html-report-style/` | HTML report design, `.html`/`.htm`, numbered legends with downloads, dynamic tables, JavaScript-free drop-downs, folded code, post-render check |
| `general-setup-folder-structure-and-project-directory` | `analysis/claude_skills/general-setup-folder-structure-and-project-directory/` | project folder, `envs/ workdir/ html_local/ data/ scripts/`, no large files in `scripts/` |
| `general-reproducible-analysis-environment` | `analysis/claude_skills/general-reproducible-analysis-environment/` | R 4.5 / python 3.10 container, Jupyter + rpy2 notebooks, renv per sub-analysis, venv, Quarto book, `envs/` record, nbstripout |
| `general-hpc-connection-skill` | `analysis/claude_skills/general-hpc-connection-skill/` | Slurm jobs on the Crick HPC |
| `general-figure-and-sample-styles-skill` | `analysis/claude_skills/general-figure-and-sample-styles-skill/` | figure style, Crick palette, sample shades + colour sheet, heatmaps, volcano + MA |
| `general-nf-metro-dokumentation-skill` | `analysis/claude_skills/general-nf-metro-dokumentation-skill/` | process map (first report chapter, rendered last) |

Precedence: explicit instructions from the analyst > this skill > the modules. Where modules disagree (e.g. two Quarto
book layouts, heatmap colours), follow `general-html-report-style` for reports and `general-figure-and-sample-styles-skill` for figures,
and say so.

### 0b. Analysis recipe modules (self-contained, transferable)

Each module bundles its own `requirements.md` (tested versions, install), `params.yaml` (design-file section), scripts and
pitfalls, and works outside this project. Load the one matching the analysis step:

| module | analysis | design-file section |
|---|---|---|
| `sc-pseudobulk-dge-glmgampoi` | condition DGE per cell type (glmGamPoi); **first asks the analyst: pseudobulk or pseudoreplicate mode** | `dge` |
| `sc-cell-cell-communication-liana` | LIANA+ consensus, DE-based differential CCC, Tensor-cell2cell | `ccc` |
| `sc-cell-proportion-analysis` | cell-type proportions: sccomp, propeller, scCODA + concordance | `da_proportions` |
| `sc-milo-differential-abundance` | Milo neighbourhood differential abundance (miloR) | `milo` |
| `sc-mofacell-multicellular-factors` | sample covariates, MOFAcell model, factor interpretation | `mofa` |
| `sc-biologic-viewer-shinyapp` | BioLOGIC single-cell viewer (biologicViewerSC shiny app); **asks full vs geosketch (default 50k) and the default panel split / order** | `biologic.viewer` |
| `sc-create-biologic-website` | BioLOGIC website: data object, gene/cell/category tables with DGE columns, volcano/MA links, flat web copy, slides, operational rows; **asks / confirms the project id** | `biologic.website` |

All follow the central geosketch / full switch (section 6) and write to `<analysis>/{geosketch|full}/`.


## Maintenance

- Review cadence: review when a project skill module or recipe module is added, renamed or changed, and when the design file format changes.
- Staleness signals: module table in section 0 or 0b out of date, helper functions in `scripts/sc_base.py` / `scripts/sc_base.R` no longer matching `README.md`, templates differing from the design-file sections.
- Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- https://www.sc-best-practices.org/ (single-cell best-practices guide, reference for method choice)
