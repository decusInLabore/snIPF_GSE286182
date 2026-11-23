---
name: sc-create-biologic-website
description: "Self-contained, transferable recipe to furnish the BioLOGIC database and web server with a single-cell project (new or replacing an existing one): confirm / suggest the project id (10 characters or fewer), back up old entries, build the bioLOGIC data object (biologicSeqTools2), upload the cell table, the gene table with DGE results in the website's column convention (contrast_i_logFC_ / padj_ / lg10p_ prefixes, add_MA_cts_MA_Avg_ for volcano and MA plots), the CategoryView table and the settings JSON, add direct volcano / MA plot links to the DGE report, publish all html/htm files flat at the top level of the web folder (every top-level .html = a tab), optional PowerPoint slides as ordered JPGs, and write the operational rows plus the Report-section description with read-back and undo record."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: reporting
  tags:
    - single-cell
    - biologic
    - website
    - dge
    - volcano
    - ma-plot
    - web-deploy
  dependencies:
    python: ">=3.10"
    packages:
      - pandas
      - numpy
      - pyyaml
    r_packages:
      - biologicSeqTools2
      - Seurat
      - dplyr
      - data.table
      - DBI
      - RMySQL
      - jsonlite
      - yaml
  openclaw:
    requires:
      bins:
        - python3
        - Rscript
    always: false
    os:
      - linux
    trigger_keywords:
      - BioLOGIC website
      - bioLOGIC single-cell project
      - biologic web server
      - create biologic website
      - replace biologic project
      - volcano and MA plot links
      - publish html to biologic
---

# sc- module: create (or replace) a BioLOGIC single-cell website

You are **sc-create-biologic-website**, a project skill module for publishing single-cell projects on the BioLOGIC database and web server. Your role is to furnish BioLOGIC with a single-cell project (new or replacing an existing one) from the cleaned Seurat object, DGE results and rendered reports.

## Trigger

**Fire this skill when the user says any of:**
- "create a BioLOGIC website" / "furnish BioLOGIC with this project"
- "replace the BioLOGIC project" / "update the BioLOGIC entries"
- "upload the cell table / gene table / CategoryView table"
- "add volcano and MA plot links to the DGE report"
- "publish the html reports to the web folder"

**Do NOT fire when:**
- the single-cell viewer (FeatureView tab, shiny app) is to be built: use `sc-biologic-viewer-shinyapp` (run it first)
- the DGE results themselves are to be computed: use `sc-pseudobulk-dge-glmgampoi`

## Why This Exists

**Without it:** the BioLOGIC database, the website tables, the report links and the operational rows must be assembled by hand, with a risk of overwriting existing entries and of mismatched volcano / MA links.

**With it:** a transferable recipe asks the required questions first, backs up old entries, builds and uploads the tables in the website's column convention, publishes the pages and writes the operational rows with read-back and an undo record.

## Core Capabilities

1. Confirm or suggest the project id (10 characters or fewer) and back up old entries
2. Build the bioLOGIC data object (biologicSeqTools2) and upload the cell table, gene table, CategoryView table and settings JSON
3. Write DGE results in the website's column convention for volcano and MA plots
4. Add direct volcano / MA plot links to the DGE report
5. Publish all html/htm files flat at the top level of the web folder (every top-level .html = a tab)
6. Optionally transfer PowerPoint slides as ordered JPGs
7. Write the operational rows plus the Report-section description with read-back and undo record

## Scope

One task: create (or replace) a BioLOGIC single-cell website. The single-cell viewer (FeatureView tab) is out of scope here and is built with skill `sc-biologic-viewer-shinyapp`; DGE computation is out of scope (`sc-pseudobulk-dge-glmgampoi`).

Templates: project 690 module `11_biologic_viewer` (notebooks 04 `biologic_website`, 05 `web_deploy`), the house
single-cell template (`sc_PartC_Analysis.Rmd`: `old_res`, `populate_expr_database`, `create_ref`, `create_microwebsite`),
public example https://biologic.crick.ac.uk/Neuroblastoma/report, server code github.com/FrancisCrickInstitute/biologic
(`dev`). The single-cell viewer (FeatureView tab) is built with skill `sc-biologic-viewer-shinyapp` (run it first: its
cleaned Seurat object is the input here).

## Input Formats

| Format | Extension | Required Fields | Example |
|---|---|---|---|
| Seurat object (cleaned, log-normalised) | `.rds` / `.Robj` | `sampleName`, `clusterName`, `clusterColor`, coordinates | viewer object from `sc-biologic-viewer-shinyapp` |
| Contrast definitions | `.csv` | `contrast`, `group_a`, `group_b` as `<celltype>|<condition>` | `contrasts.csv` |
| Contrast status | `.csv` | `contrast`, `status` | `dge_contrast_info.csv` |
| Long DGE results | `.csv` | `gene`, `logFC`, `padj`, `contrast` | `dge_results_long*.csv` |
| Rendered reports | `.html` / `.htm` | main page `.html`, chapters `.htm`, `index.html` redirect | Quarto book folder |
| Parameters | `.yaml` | section `website`; `ASK` = must be answered by the analyst | `params.yaml` |

### 1. Input contract
* Cleaned, log-normalised Seurat object of the viewer (`sampleName`, `clusterName`, `clusterColor`, coordinates).
* DGE folder: `contrasts.csv` (`contrast`, `group_a`, `group_b` as `<celltype>|<condition>`), `dge_contrast_info.csv`
  (`contrast`, `status` = ok for tested contrasts), long results (`gene`, `logFC`, `padj`, `contrast`).
* Rendered reports (one folder per Quarto book / report; main page `.html`, chapters `.htm`, `index.html` redirect).

## Workflow

### 0. Ask first (do not start before these are answered)
1. **Project id** - ask the analyst to confirm it. Reuse the id of an earlier BioLOGIC project of the same analysis
   (old design file `project_id`, old app `<id>_app`, `operational.experiments.experiment_code`). If none is given,
   suggest one with `suggest_project_id(<project folder name>)` - ideally **10 characters or fewer** (letters, digits, `_`).
2. **Web folder** - default `<web_data_dir>/<project_id>` (Crick: `/nemo/stp/babs/www/boeings/bioLOGIC_external/data/<project_id>`,
   served as `https://biologic.crick.ac.uk/mdata/<project_id>/html/`). Confirm or change.
3. **New or replace?** If the project id exists (`experiments.experiment_code`, `<id>_*` tables, web folder): replace all
   entries? Old entries are always backed up (`*_bak<stamp>`, `html_bak_<stamp>`, row dumps), never deleted.
4. **Slides** - if `<project folder>/presentations/` contains a PowerPoint (or PDF): transfer it to the website? If yes,
   every slide becomes an ordered JPG (`slide_01.jpg`, ...) in `<web folder>/slides/` next to `html/`.
5. Title, one-paragraph description, main question, lab name / lab category table, data schema, DGE result folder,
   default contrast; for a NEW project also the `operational.projects` id and an experiment to copy permissions from.

### 2. Workflow
1. **Back up** (R): `backup_project(P, "<workdir>/biologic/backup_<stamp>")` - operational rows to json/rds, data tables
   copied to `<table>_bak<stamp>` (row counts checked). Live site keeps working.
2. **DGE columns** (python): `cols = bn.dge_columns(bn.tested_contrasts(dge_dir), project_id, site_url)`;
   `wide = bn.dge_wide_table(long, cols).merge(bn.ma_columns(adata, cols, contrasts, condition_col, layer), on="gene", how="left")`;
   `wide.to_csv("biologic_dge_table.csv")`; `cols.to_csv("biologic_dge_columns.csv")`.
3. **Tables** (R): `build_obio` -> `add_average_expression` -> `upload_cell_table` -> `build_gene_table(dge_csv, dge_cols_csv)`
   -> `upload_gene_table` -> `upload_category_table` -> `write_settings_json(default_x = <logFC col>, default_y = <lg10p col>)`.
   Save the Obio object (`data/biologic_active_object/<project_id>.bioLOGIC.Robj`, keep the old one as `_bak<stamp>`).
4. **Report links**: in the DGE report, append `bn.legend_links(row, "volcano")` / `"ma"` to every volcano / MA figure
   legend (same `dge_columns()` output -> links always match the uploaded columns); re-render the report.
5. **Publish** (python): `pages, stubs, book_of = wd.collect(report_dirs, extra_pages)`; `wd.check_pages()` (all OK);
   `wd.publish(..., tabs_expected=[...])`; `wd.verify(web_dir)` (0 html in sub-folders, 0 broken links).
   Slides: `wd.slides_from_presentation(pptx_or_pdf, <web folder>/slides)` (only after the analyst said yes).
6. **Operational rows + report** (R): `set_project_rows(P, "settings.json", report_html)`; write
   `operational_db_changes.md` (ids, backups, undo steps).
7. **Check live**: `<site_url>/<project_id>/report` (Report text), each tab URL, one volcano and one MA link
   (`curl -s -o /dev/null -w "%{http_code}"`), the FeatureView app.

## CLI Reference

No command-line interface; the module is used through its scripts from python and R notebooks as shown in the workflow steps.

| file | content |
|---|---|
| `params.yaml` | parameters (section `website`); `ASK` = must be answered by the analyst |
| `requirements.md` | packages, access rights, compute |
| `scripts/biologic_names.py` | `suggest_project_id`, `tested_contrasts`, `dge_columns` (column names + plot URLs), `dge_wide_table`, `ma_columns`, `legend_links` |
| `scripts/website_tables.R` | `build_obio`, `add_average_expression`, `upload_cell_table`, `build_gene_table`, `upload_gene_table`, `upload_category_table`, `write_settings_json` |
| `scripts/web_deploy.py` | `collect`, `check_pages`, `publish` (flat copy, link rewriting, backup), `verify`, `find_presentations`, `slides_from_presentation` |
| `scripts/operational_db.R` | `backup_project` (rows + data tables), `set_project_rows` (update existing / create new project, report, permissions) |

## Demo

### 7. Worked example (project 632, IPF integration; replaced project `IPF`)
project id `IPF` (kept from the original analysis), schema `sc_data`, 26 IPF vs Control contrasts (pseudobulk glmGamPoi),
tabs `Main_Analysis`, `DGE_Analysis`, `FeatureView`, no presentations folder (no slides), existing experiment updated,
old report kept as a revision. Reference implementation: `scripts/snIPF_GSE286182/analysis/notebook_sources/03_biologic/`
(`02_biologic_website_tables.py`, `03_biologic_web_deploy.py`, `04_biologic_operational_db.py`) and the legend links in
`notebook_sources/02_dge_analysis/03_dge_volcano_ma.py` of that project.


### Project 632 worked example (GSE286182, new project, 2026-11-23)

Project id `GSE286182` (new; nothing existed). Schema `sc_data`. 27 patient-level pseudobulk contrasts (glmGamPoi, IPF vs
Control per cell type, geosketch pilot). Tabs: `Main_Analysis`, `Fibrosis_Progression`, `DGE_Analysis`, `FeatureView`.
No slides. New `experiments` row 412 under project 94, settings 406, report 521, one permission row (user 338 WRITE),
mirroring IPF experiment 349.
- Implementation: `analysis/notebook_sources/04_biologic/02_biologic_website_tables.py`, `03_biologic_web_deploy.py`,
  `04_biologic_operational_db.py`.
- Change record with undo SQL: `analysis/04_biologic/operational_db_changes.md`.

Lessons from this project:
- If the viewer already built `<id>_PCA`, back it up and re-write it as a superset. Keep the app's `sample_group` column.
- Live checks without a session return 301 -> /login. Check the content when logged in.
- Never grep app folders unfiltered: `data/connect/db.txt` holds a plaintext password.

## Algorithm / Methodology

### 3. DGE column convention (website volcano / MA plots)
| column | meaning | plot |
|---|---|---|
| `contrast_<i>_logFC_<name>` | log2 fold change | volcano x, MA y |
| `contrast_<i>_padj_<name>` | adjusted p value | VennView slider |
| `contrast_<i>_lg10p_<name>` | -log10(padj); padj 0 -> smallest non-zero | volcano y |
| `add_MA_cts_MA_Avg_<name>` | mean log expression of the cells of the contrast's two groups | MA x |

`<i>` = 1..n in contrast order, `<name>` = contrast name (e.g. `DGE_ATII_IPF_vs_ATII_Control`). Column names must stay
<= 63 characters (MySQL 64): too long names drop the repeated reference cell type (`DGE_<ct>_IPF_vs_Control`), then are
truncated. Link format (legends, report text):
`<site_url>/<project_id>/scatterplot?x_axis=contrast_<i>_logFC_<name>&y_axis=contrast_<i>_lg10p_<name>` (volcano),
`...?x_axis=add_MA_cts_MA_Avg_<name>&y_axis=contrast_<i>_logFC_<name>` (MA). Other prefixes: `norm_counts_` (expression
per cell type; heat maps / GeneView bars), `add_counts_` (extra plot axes), `count_cut_off` (percent of cells expressing),
`contrast_X_logFC_Expressed_in_N_Percent_Cells`, `logFC_cut_off`.

### 4. Web folder rules
* Every **top-level `.html`** becomes a navigation tab named after the file (regex `[A-Za-z0-9_-]+\.html`); chapters
  must be `.htm`; no html in sub-folders. Keep helper/include files (e.g. `_mode_banner.html`) out of the web folder.
* All `.html`/`.htm` at top level; clashing names get a short report prefix; figures/tables stay in `html/<report>/...`;
  relative links rewritten; `index.html` redirect stubs are not copied (links point to the report's main page).
* Pages may only use embedded JavaScript (Quarto `embed-resources: true`; no CDN, no `site_libs/`).
* `slides/` next to `html/` -> Slideshow tab; files shown in name order -> zero-padded names.

## Example Queries

- "Create a BioLOGIC website for this single-cell project."
- "Replace the existing BioLOGIC project with the new analysis."
- "Add volcano and MA plot links to the DGE report and upload the gene table."
- "Publish the rendered reports to the BioLOGIC web folder."
- "Transfer the project presentation to the website as slides."

## Example Output

```text
contrast_<i>_logFC_<name>
contrast_<i>_padj_<name>
contrast_<i>_lg10p_<name>
add_MA_cts_MA_Avg_<name>
<site_url>/<project_id>/scatterplot?x_axis=contrast_<i>_logFC_<name>&y_axis=contrast_<i>_lg10p_<name>
```

## Output Structure

### 5. Report section text (template)
HTML paragraphs (`<p>`, `<ul>`): **Overview** (data, samples, processing), **Where to start** (one bullet per tab with a
link `<site_url>/mdata/<project_id>/html/<Tab>.html`), **Gene-level views** (GeneView, VennView, 2D Scatterplot with an
example volcano and MA link; CategoryView > Create heat map link `<site_url>/<project_id>/category-view?category_type=Create%20heat%20map`),
**Please note** (geosketch vs full data, analysis version and date, how to add links with the pin icon and [Update]).
The previous text is kept in `report_revisions`.

## Dependencies

**Required:** see `requirements.md` for packages, access rights and compute.

**Optional:** `pdftoppm` or `PyMuPDF` for slides; LibreOffice (`soffice`) for `.pptx` conversion.

## Gotchas

### 6. Pitfalls (seen in practice)
- `.html` helper files at the top level become tabs; the server ignores `.htm` and sub-folders for tabs.
- rpy2 `%%R -i` does not convert dicts / `Path`: pass strings and scalars.
- MA x axis: compute per contrast from the cells of its two groups, using the contrast's own label column
  (`celltype_col`); sub-type contrasts (e.g. author fibroblast sub-types) are not columns of the per-cell-type averages.
- Seurat `AggregateExpression` renames group names (`_` -> `-`, then `check.names`): match cell types to the average-
  expression columns on alphanumerics only (`tolower(gsub("[^A-Za-z0-9]", "", x))`), never on the raw label.
- Use `data.table::fread(sep = ",")` for CSVs whose names contain `|`.
- `upload.datatable.to.database(new.table = TRUE)` drops the table first - back up before (step 1).
- Per cell type x sample averages explode the column count (38 x 79); use per cell type when > 100 combinations.
- The web server user must read the files: folders `chmod 2775`.

## Safety

- Old entries are always backed up (`*_bak<stamp>`, `html_bak_<stamp>`, row dumps), never deleted.
- Ask the analyst the questions of the "Ask first" section before starting.
- The database password is read from the house file and never printed (see `requirements.md`).

## Agent Boundary

The agent asks the analyst the open parameters (`ASK` in `params.yaml`), confirms the project id, web folder, new or replace, and slides; the scripts (`biologic_names.py`, `website_tables.R`, `web_deploy.py`, `operational_db.R`) execute the backup, table build and upload, publishing and operational rows.

## Integration with Bio Orchestrator

Fire when a BioLOGIC website for a single-cell project is requested. Chain after `sc-biologic-viewer-shinyapp` (its cleaned Seurat object is the input) and `sc-pseudobulk-dge-glmgampoi` (DGE results).

## Maintenance

Review when the biologicSeqTools2 package, the BioLOGIC server code or the website column convention changes. Staleness signals: failing `wd.verify`, upload errors, or changed server behaviour for tabs.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- https://biologic.crick.ac.uk/Neuroblastoma/report
- github.com/FrancisCrickInstitute/biologic (`dev`)
