---
name: snipf632-project-conventions
description: "Mandatory house rules for project 632 snIPF_GSE286182 (single-nuclei RNA-seq of microCT-graded IPF and control lung cores, GEO GSE286182, 54 cores / 19 subjects). Load at the START of EVERY conversation in this project, before any planning or code. Plan first and confirm with the analyst; scanpy first (Seurat one way, CSV back); SNIPF632_full.h5ad + SNIPF632_geosketch.h5ad (50k nuclei); geosketch-first with sweeps for cell-cycle regression, integration method and UMAP parameters; X_umap default; sampleName/sampleColor/clusterName/clusterColor (manuscript cell types + colours) and cta_NAME + cta_NAME_color columns; YAML design file; fibrosis-progression module; lists the skill modules to follow."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: single-cell transcriptomics
  tags:
    - project-conventions
    - single-cell
    - scanpy
    - seurat
    - geosketch
    - anndata
    - design-file
  dependencies:
    python: ">=3.10"
    packages:
      - anndata
      - numpy
      - pandas
      - matplotlib
      - pyyaml
      - geosketch
      - anndata2ri
      - rpy2
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - project 632
      - IPF integration
      - house rules
      - project conventions
      - start of conversation
      - geosketch
      - design file
---

# General Project Conventions

You are **snipf632-project-conventions**, a project skill module for project 632 (snRNA-seq IPF, GSE286182). Your role is to apply the project house rules at the start of every conversation: plan first, confirm the plan with the analyst, follow the single-cell base approach and load the listed skill modules.

## Trigger

Fire this skill when the user says any of:
- anything at the START of a conversation in project 632 (this skill is loaded before any planning or code)
- "project 632", "snIPF", "GSE286182", "house rules", "project conventions"
- a request to plan or start a complex single-cell analysis in this project
- a question about geosketch vs full object, `X_umap`, `sampleName` / `sampleColor` / `clusterName` / `clusterColor` / `cta_` columns, or the YAML design file

Do NOT fire when:
- the task is a specific analysis covered by a sibling module (for example `sc-milo-differential-abundance`, `sc-pseudobulk-dge-glmgampoi`, `sc-cell-proportion-analysis`); load that module in addition, in its own conversation
- the task only concerns report style, folder layout, the environment, HPC jobs or figure styles (`general-html-report-style`, `general-setup-folder-structure-and-project-directory`, `general-reproducible-analysis-environment`, `general-hpc-connection-skill`, `general-figure-and-sample-styles-skill`)

## Why This Exists

Without it: each conversation chooses its own objects, embeddings, column names and methods, and complex analyses start without a confirmed plan.

With it: one set of project rules (plan first, confirm with the analyst, scanpy first, one-way scanpy to Seurat conversion, latest objects under fixed names, geosketch first) and the list of skill modules to follow throughout.

## Core Capabilities

1. Plan-first, confirm-first rule for every complex analysis.
2. Single-cell base approach shared with `sc-rnaseq-base-skill` (method choice, scanpy to Seurat in one direction, fixed object names, default reduction, obs conventions).
3. Geosketch-first iteration with a `USE_GEOSKETCH` switch.
4. YAML design file and sample sheet conventions.
5. List of the skill modules to load and their precedence.

## Scope

One task: set the project rules at the start of a conversation. Specific analyses, report styling, environment, HPC and figure styles are out of scope and handled by the sibling modules listed under Integration with Bio Orchestrator.

### Project 632 snRNA-seq IPF (GSE286182): house rules

Project folder: `/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182`
Git repo: `scripts/snIPF_GSE286182/` (GitHub `decusInLabore/snIPF_GSE286182`); new analysis under `analysis/`.
Repo copy of this skill: `scripts/snIPF_GSE286182/analysis/claude_skills/snipf632-project-conventions/` (canonical; edit
there, commit, republish). It is identical in content to `sc-rnaseq-base-skill` plus the project rules below.


#### Project 632 specifics (added 2026-11-22)

- **Data**: GEO GSE286182 (Adams, Schupp et al., bioRxiv 2025.06.10.658504). 514,988 nuclei, 54 lung cores (30 control
  cores / 10 donors, 24 IPF cores / 9 patients), 10x 3' v3.1 snRNA-seq. Inputs in `<project>/data/`:
  `GSE286182_SeuratObject.AllNucleiInVivo.rds` (GEO), `GSE286182.h5ad` (earlier conversion, used only for verification).
  Counts are re-extracted from the GEO RDS in `03_load_qc` and verified cell-by-cell.
- **Project id / objects**: `SNIPF632` -> `data/anndata/SNIPF632_full.h5ad`, `SNIPF632_geosketch.h5ad` (50,000 nuclei).
- **Batch key**: `sampleName` = one core / library (analyst decision 2026-11-22). Never use disease as batch.
- **Default annotation**: `clusterName` = manuscript cell types (`renamedFinal`, 47 types), `clusterColor` = manuscript
  colours where recoverable. Every further annotation `cta_<name>` has a matching **`cta_<name>_color`** column
  (analyst rule 2026-11-22), e.g. `cta_author_lineage(_color)`, `cta_celltypist_IPF578(_color)`.
- **CellTypist reference**: model trained on the project 578 geosketch (`IPF578_geosketch.h5ad`, `clusterName`, 38
  types); the 578 `clusterColor` values are carried over into `cta_celltypist_IPF578_color`. Note sc -> sn domain shift.
- **Sweeps on the geosketch before any full run**: cell-cycle regression (none / partial / full), integration method
  (unintegrated, Harmony, BBKNN, scVI, scANVI) and UMAP parameters (n_neighbors x min_dist, kNN preservation).
- **Fibrosis-progression module** (separate Quarto book `02_fibrosis_progression`): Gaussian-mixture fibrosis grades on
  per-core microCT `Surface.Density` (Control / Mild / Intermediate / Advanced, after Zheng, Schupp et al., Nat Biomed
  Eng 2025, UNAGI), composition along grades, per-cell-type healthy -> disease ordering of nuclei, grade-trending genes.
- **HPC**: Slurm via SSH to `login007.nemo.thecrick.org`, account `u_babs`, partition `ncpu`; container
  `envs/r450.python310.ubuntu.22.04.v3.sif`; venv `envs/snipf632_venv_310` (cloned from the 578 venv.lock).
- **Self-contained repo (analyst rule 2026-11-22)**: nothing may require a lookup in project 578 once set-up is done.
  Skills live in `analysis/claude_skills/`; the trained CellTypist model, its label/colour table and validation live in
  `analysis/models/`; reference gene lists and colour sheets live in `design/`. The 578 path is kept only as a
  provenance note in `00_celltypist_model_IPF578`. Check with `grep -rn 578_scRNAseq` before every commit.
  **Exception (analyst decision 2026-12-22):** the Bähler module's tier-2 re-tests (book 10, chapter 09b) read
  `578_.../data/anndata/IPF578_full.h5ad` in place, READ ONLY, never copied or modified; md5 checked before and after
  (path in `design/SNIPF632.bahler_hypothesis_scan.yaml`, block `tier2_reference`). This is the only allowed 578 lookup.


### BioLOGIC website and shiny viewer for GSE286182 (added 2026-11-23)

The BioLOGIC project id is **`GSE286182`** (analyst decision 2026-11-23). It is separate from the analysis project id
`SNIPF632`, which names the h5ad objects. Follow the repo copies of `sc-biologic-viewer-shinyapp` (viewer) and
`sc-create-biologic-website` (website, database, web transfer). Their "Project 632 worked example" sections hold the
concrete values. The code lives in book folder `analysis/04_biologic/` (sources `analysis/notebook_sources/04_biologic/`).
Run the notebooks in this order on Slurm (`slurm/run_notebooks.sh`, `BOOK=04_biologic`), one at a time:

| step | notebook | does |
|---|---|---|
| 1 | `01_biologic_viewer` | AnnData -> Seurat (one way), shiny app `GSE286182_app`, `sc_data.GSE286182_geneID_tb` / `_gene_expr_tb` / `_PCA`, gateway `FeatureView.html` |
| 2 | `02_biologic_website_tables` | backup, DGE wide table + MA columns, gene table `sc_data.GSE286182_sc_rna_seq_table`, CategoryView `GSE286182_cat_reference_db_table`, cell table (`GSE286182_PCA`, backed up first), settings JSON, Obio `data/biologic_active_object/GSE286182.bioLOGIC.Robj` |
| 3 | `03_biologic_web_deploy` | flat copy of the books to `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/GSE286182/html` (chmod 2775), verify 0 sub-folder html / 0 broken links |
| 4 | `04_biologic_operational_db` | `operational` rows in one transaction + read-back; writes `analysis/04_biologic/operational_db_changes.md` (ids, backups, undo SQL) |

Fixed values:
- **Data basis**: currently the geosketch pilot (50,000 of 488,392 nuclei); the counts layer is `decontX_counts`.
  The report text says "geosketch pilot".
- **Viewer**: `UMAP` = `obsm['X_umap']` (scANVI, n_neighbors 15, min_dist 0.1) plus all other `X_umap_*` and
  `X_umap_author`. The default split is `fibrosis_grade` with panel order Control | Mild | Intermediate | Advanced
  (`fibrosis_grade_color`). The default gene is SFTPC.
  - App folder: `/nemo/stp/babs/www/shiny/external/users/boeings/GSE286182_app`
  - App URL: `https://bioinformatics.crick.ac.uk/shiny/users/boeings/GSE286182_app/`
- **Website**:
  - Schema `sc_data`. Tabs `Main_Analysis`, `Fibrosis_Progression`, `DGE_Analysis`, `FeatureView`, `GitHub_Repo` (redirect page `analysis/04_biologic/web_pages/GitHub_Repo.html` -> github.com/decusInLabore/snIPF_GSE286182, as on the hepcholpsc site; copy it into the web folder after every re-deploy). No slides (no `presentations/` folder).
  - The gene table carries the patient-level pseudobulk DGE contrasts (IPF vs Control per cell type) from book
    `03_dge_analysis` (`workdir/03_dge_analysis/geosketch/`). It is uploaded with that book's
    `biologic_dge_columns.csv`, so the volcano/MA links in the report legends match the uploaded columns.
  - Default scatterplot: the ATII contrast.
  - The cell table keeps `sample_group` = Control/IPF, because the app reads `GSE286182_PCA`. Do not overwrite it with the cell type.
- **Operational rows** (created 2026-11-23):
  - `experiments` id 412: project_id 94 "Idiopathic pulmonary fibrosis", lab `Literature`, lead scientist Brintha Selvarajah
  - `settings` id 406, `reports` id 521
  - `permissions` id 7574: user 338 Brintha Selvarajah, WRITE. This mirrors IPF experiment 349, as the analyst asked;
    add no other permission rows without asking.
  - `public_access` false
- **Refresh after the approved full-data run**:
  1. Run the books with `SNIPF632_USE_GEOSKETCH=0` and refresh the sketch from the full object.
  2. Re-run `03_dge_analysis` (full object; the rare disease types become testable).
  3. Re-run 04_biologic notebooks 01–03. Each backs up the existing tables (`*_bak<stamp>`), app (`GSE286182_app_bak_<stamp>`) and html (`html_bak_<stamp>`) before replacing them.
  4. In notebook 04, UPDATE the existing rows (experiment 412, settings 406, report 521 — the old text goes to
     `report_revisions`) instead of inserting new ones. Change "geosketch pilot" in the report text to "full data".
- **Secrets**: never print or `grep` `GSE286182_app/data/connect/db.txt` or the house password file. Read credentials
  only inside R or from the `BIOLOGIC_DASHBOARD` credential. On 2026-11-23 an unfiltered grep exposed the app DB
  user's password in a transcript, and it must be rotated.

### Analysis modules of project 632 (task-specific; load on demand, added 2026-11-25)

Task-specific modules are loaded in addition to the house rules when their task comes up. Repo copies under `analysis/claude_skills/`.

| module | book (`analysis/`) | task | status |
|---|---|---|---|
| `sc-unknown-bahler-lab-gene-scan` | `07_bahler_gene_scan` | scan of the Bähler-lab conserved but unstudied ("priority unstudied") genes, via their human orthologs: cell types, cell states, IPF / fibrosis effects, gated sex comparison, ranking; gene list bundled in the module's `data/` | geosketch pilot rendered and on the website (tab `Bahler_Gene_Scan`); full-object run pending analyst approval SUPERSEDED 2026-12-21 by the Bähler hypothesis module (book 07 kept unchanged as baseline). |
| `bahler-main-gene-scan-hypothesis-report` (bracket) + `bahler-gene-scan-core`, `bahler-observation-harvest`, `bahler-cross-species-evidence`, `bahler-function-hypotheses`, `bahler-discriminating-tests`, `bahler-transformative-potential`, `bahler-gene-dossier-and-ledger` | `10_bahler_hypothesis_scan` (params `design/SNIPF632.bahler_hypothesis_scan.yaml`) | stand-alone Bähler module after van der Schaar (Nature 2026): core scan (01-06) plus observation harvest, hypothesis board with competing explanations and tier-1 checks, verified transformative potential, tier-2 dataset proposals, abandoned-path ledger and living gene dossiers (07-12); model drafting (Fable) bounded and verified | geosketch run 2026-12-21; full object only after analyst approval; published 2026-12-22 as BioLOGIC tab `Bahler_Hypothesis_Scan` (notebook `04_biologic/07_biologic_deploy_bahler_hypothesis`, additive, web backup `html_bak_20261222_1032`, settings 406 `website_tabs` merged); tab `Bahler_Gene_Scan` (book 07) kept |
| `discovery-main-create-discovery-report` (+ the 20 `discovery-*` modules it orders) | `08_discovery` | discovery report: adaptor/contract, observation harvest, read-only bioLOGIC study index + category resonance (IPF project 94, all lab categories), cross-cohort check against the 578 IPF scRNA-seq DGE, hypothesis board with proposed tests, abandoned-path ledger; scripts in `08_discovery/py`, `08_discovery/R`, outputs in `workdir/08_discovery` | geosketch pilot rendered 2026-12-20 (reference-enriched profile; no mechanism model); published as the bioLOGIC tab `Discovery_Report` 2026-12-21. Chapters 12-16 added 2026-12-23 (analyst request 2026-12-22): 34 published hypotheses on metabolism and on occurrence/cause/progression, each with its gene set and predicted direction pre-registered in `08_discovery/literature_hypotheses.yaml`, tested through three lenses on the FULL-object pseudobulks (book 10 ch. 00b, nothing upstream changed) and re-tested in the three project-578 cohorts (read in place, md5 checked, gene programmes only - proportions are 632-only, analyst decision 2026-12-23); DepMap 24Q4 / PRISM / CCLE metabolomics in `data/reference_depmap_24Q4` (manifest.tsv with md5); board entries H13-H17 |
| `sc-main-convert-anndata-object-to-CELLxGENE-andata-object` | none (`slurm/cellxgene_convert.sh`; params `design/SNIPF632.cellxgene.yaml`, CL table `design/SNIPF632_cellxgene_celltype_to_CL.csv`) | copy of the FINAL object only, adapted to the CELLxGENE schema 7.1.0 (Ensembl ids GENCODE v48, raw counts in `raw.X`, ontology term columns) -> `data/anndata/<stem>.CELLxGENE.synced.h5ad`, validated with `cellxgene-schema` 7.1.2; reports `workdir/cellxgene/` | geosketch converted + valid 2026-12-21; CL mapping DRAFT (analyst review); full object after approval |

## Input Formats

The obs column conventions and the design file are the input contracts of this module.

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Project AnnData objects | `.h5ad` | obs columns `sampleName`, `sampleColor`, `clusterName`, `clusterColor` | `<project_id>_full.h5ad`, `<project_id>_geosketch.h5ad` |
| Design file | `.yaml` | sections `project`, `documentation`, `objects`, `conventions`, `analysis` | `examples/IPF_legacy.design.yaml` |
| Sample sheet | `.csv` | `sampleName`, `sample_group`, `limsID` | `examples/IPF_legacy.samples.csv` |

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

### Start of every conversation

1. Load this skill, then the skill modules listed in section 0, and follow them for the whole conversation.
2. **Always plan before running any complex analysis** (several steps, long compute, new analysis module, anything
   writing the project objects). The plan names the inputs (geosketch or full object), the steps and methods (with the
   sc-best-practices reference where relevant), the parameters, the outputs and their locations, and the expected run time / HPC use.
3. **Always confirm the plan with the analyst before executing it.** Do not start a complex analysis on an unconfirmed
   plan. If the plan changes materially while working, stop and confirm again.
4. Specific tasks come in separate conversations; loading this skill alone is not a reason to start work.

### 6. Iteration: geosketch first, full dataset after review

For **every new analysis section / chapter and every new analysis module**:
1. Each section has the switch **`USE_GEOSKETCH = True`** (template `templates/analysis_section.qmd.template`;
   default from design `objects.use_geosketch`).
2. Run the **whole module on the geosketch** first. Review rounds update **only** `<project_id>_geosketch.h5ad`; no extra
   intermediate files.
3. The analyst reviews and suggests changes. Iterate on the sketch.
4. **Only after the analyst approves**, set `USE_GEOSKETCH = False` and render the module on the **full** object. This
   updates `<project_id>_full.h5ad` and refreshes the sketch from it. Large full runs go to the HPC (`general-hpc-connection-skill`).
Report which object a figure was made from ("geosketch, 50,000 cells" in the legend).

## CLI Reference

### Single-cell / single-nuclei RNA-seq: base approach (rules shared with sc-rnaseq-base-skill)

Repo copy: `<project>/scripts/snIPF_GSE286182/analysis/claude_skills/sc-rnaseq-base-skill/`
(`<project>` = `/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182`).
Helpers: `scripts/sc_base.py`, `scripts/sc_base.R`, `scripts/design_csv_to_yaml.py`. Templates: `templates/`.

```bash
python scripts/design_csv_to_yaml.py legacy.csv out_prefix
```

## Demo

The folder `examples/` holds the legacy IPF design converted to the YAML format (`IPF_legacy.design.yaml`, `IPF_legacy.samples.csv`); it shows the design file and sample sheet layout produced by `scripts/design_csv_to_yaml.py`.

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

- "Plan the integration analysis for project 632."
- "Which object do I run the new module on first?"
- "Create the design file for this project."
- "Which embedding is the default for plots?"
- "Run an R method on the project object."

## Example Output

```text
Plan: inputs = geosketch object; steps and methods = ...; parameters = ...; outputs = ...; expected run time / HPC use = ...
Confirmed by analyst: yes/no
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

## Dependencies

Required: python (`anndata`, `numpy`, `pandas`, `matplotlib`, `pyyaml`, `geosketch`), and for the Seurat route `anndata2ri` / `rpy2` with R. Helpers: `scripts/sc_base.py`, `scripts/sc_base.R`, `scripts/design_csv_to_yaml.py`. Templates: `templates/analysis_section.qmd.template`, `templates/design.yaml.template`, `templates/samples.csv.template`.

Optional: the sc-best-practices guide as method reference.

## Gotchas

You will want to convert a Seurat object back to AnnData. Do not. Convert AnnData to Seurat only, export the R results from `meta.data` to a CSV keyed by cell id and import them into the project AnnData (see Algorithm / Methodology).

You will want to start a complex analysis straight away. Do not. Write the plan and confirm it with the analyst before executing (see Workflow).

The legacy design example notes (sample `path` entries pointing to another project, extra GSE135893) are listed under Input Formats.

## Safety

### 8. Checklist (every section)

- [ ] Plan written and confirmed by the analyst before any complex analysis.
- [ ] Modules of section 0 loaded and followed.
- [ ] Method checked against sc-best-practices when in doubt; scanpy unless R is needed.
- [ ] R only via AnnData -> Seurat; results back as CSV; no Seurat -> AnnData conversion.
- [ ] `USE_GEOSKETCH` switch present; geosketch first; full run only after approval.
- [ ] Latest objects saved as `<project_id>_full.h5ad` / `<project_id>_geosketch.h5ad` with md5 + manifest row.
- [ ] `X_umap` = selected default embedding; `sampleName/sampleColor/clusterName/clusterColor` (+ `cta_*`) checked.
- [ ] Design yaml + sample sheet current; parameters used recorded in the report.

Do not start a complex analysis on an unconfirmed plan; the analyst approval gates every full-object run.

## Agent Boundary

The agent plans, asks the analyst for missing design values and confirms the plan before executing. The scripts (`sc_base.py`, `sc_base.R`, `design_csv_to_yaml.py`) perform the object saves, the conversions and the design file checks (`check_conventions()`, `load_design()`).

## Integration with Bio Orchestrator

Trigger: load at the start of every conversation in project 632, then load the sibling skill modules below.

Chaining partners: all modules under `analysis/claude_skills/`, in particular those listed in the table.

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

## Maintenance

Review when the project object names, obs conventions, design file layout or the module list change. Staleness signals: a listed module is renamed or removed, or the repo copy and `sc-rnaseq-base-skill` diverge.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Single-cell best-practices guide: https://www.sc-best-practices.org/
