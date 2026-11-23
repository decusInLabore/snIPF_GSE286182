# title: BioLOGIC project entries (operational database) and report description
# %% [markdown]
# # BioLOGIC project entries (operational database) and report description
#
# Points the existing BioLOGIC project **`IPF`** at the new tables and writes the report description shown in the
# website's **Report** section. Database `operational`; the old rows were saved before
# (`workdir/analysis/biologic/backup_<stamp>/operational_*.json`, `R/00_backup_old_entries.R`).
#
# | table | change |
# |---|---|
# | `settings` | `experiment_settings` = settings JSON of notebook 02 (new gene, cell and category tables) |
# | `experiments` | name, main question and description of the new analysis |
# | `reports` | new report description; the previous text is kept as a row of `report_revisions` |
# | `permissions` | unchanged |
#
# Every change is read back; `03_biologic/operational_db_changes.md` documents the rows and how to undo the change.

# %%
import json, datetime
design, samples = load_ipf_design()
BIO = design["biologic"]; W = BIO["website"]; PROJECT_ID = BIO["project_id"]; STAMP = BIO["backup_stamp"]
MODE = W.get("viewer_mode") or ("geosketch" if geosketch_mode(design) else "full"); DGE_MODE = W.get("dge_mode") or MODE
BWORK = V2WORK / "biologic" / MODE; BAK = V2WORK / "biologic" / f"backup_{STAMP}"
SETTINGS_JSON = str(BWORK / f"{PROJECT_ID}_settings.json")
assert (BAK / "operational_settings.json").exists() and Path(SETTINGS_JSON).exists()
bcols = pd.read_csv(BWORK / "biologic_dge_columns.csv")
site, mdata = BIO["site_url"], f"{BIO['site_url']}/mdata/{PROJECT_ID}/html"
d0 = bcols.set_index("contrast").loc[W["default_contrast"]]
n_cells = {"geosketch": "a 50,000-cell geometric sketch (geosketch)", "full": "all cells"}
NOTE_DATA = (f"The FeatureView viewer and the cell table use {n_cells[MODE]}; the differential expression results of GeneView, "
             f"VennView and the 2D Scatterplot and the reports use {n_cells[DGE_MODE]}.")

# %% [markdown]
# ## 1 · Report description (Report section of the website)

# %%
REPORT = f"""<p><strong>Overview:</strong></p>
<p>This project presents an integrated re-analysis of three public single-cell RNA-seq studies of idiopathic pulmonary
fibrosis (IPF): GSE136831 (Adams et al. 2020), GSE135893 (Habermann et al. 2020) and GSE128033 (Morse et al. 2019).
79 lungs (45 Control, 34 IPF; COPD samples excluded) were processed with a common pipeline in python/scanpy: quality
control, ambient RNA removal (decontX), doublet removal, integration (scANVI, selected in a benchmark of scVI, scANVI,
Harmony and BBKNN), and annotation of 38 cell types in the nomenclature of GSE136831.</p>
<p><strong>Where to start:</strong></p>
<ul>
<li>[<a href="{mdata}/Main_Analysis.html">Main_Analysis</a>]: design and patient metadata, QC, ambient RNA and doublets,
integration benchmark, cell types, cell cycle, cell numbers, marker genes, heat maps, dot plots and violin plots.</li>
<li>[<a href="{mdata}/DGE_Analysis.html">DGE_Analysis</a>]: IPF vs Control differential gene expression per cell type
(pseudobulk, glmGamPoi, adjusted for dataset), enrichment analyses, cell-cell communication (LIANA+), differential
cell-type abundance (sccomp, propeller, scCODA, Milo) and multicellular factor analysis (MOFAcell). Every volcano and MA
plot links to its interactive version on this website.</li>
<li>[<a href="{mdata}/FeatureView.html">FeatureView</a>]: single-cell viewer. Plots open split into Control | IPF;
the UMAP is the scANVI integration.</li>
</ul>
<p><strong>Gene-level views:</strong> GeneView, VennView and the 2D Scatterplot use the IPF vs Control results of
{len(bcols)} cell types (columns <em>contrast_&lt;i&gt;_logFC</em>, <em>_padj</em> and <em>_lg10p</em>). Example:
<a href="{d0.volcano_url}">volcano plot</a> and <a href="{d0.ma_url}">MA plot</a> of {d0.celltype} cells.
Gene sets can be turned into heat maps in <a href="{site}/{PROJECT_ID}/category-view?category_type=Create%20heat%20map">[CategoryView] &gt; Create heat map</a>
(human gene symbols, separated by commas or pasted from Excel).</p>
<p><strong>Please note:</strong> {NOTE_DATA} (analysis version 2, {datetime.date.today().isoformat()}). All plots on this website have their own URL: to discuss an
observation, add a paragraph to this report, mark the words that should become a link, use the pin icon and paste the
URL of the plot; press [Update] below the report to save it.</p>"""
REPORT = re.sub(r"\s*\n\s*", " ", REPORT).strip()
EXP_NAME, EXP_Q, EXP_DESC = BIO["experiment"]["name"], BIO["experiment"]["main_question"], BIO["description"]
print(len(REPORT), "characters"); show(REPORT)

# %% [markdown]
# ## 2 · Write and read back

# %%
DB_HOST, DB_PORT, DB_USER, PW_FILE = BIO["db_host"], int(BIO["db_port"]), BIO["db_user"], BIO["db_password_file"]

# %%
%%R -i PROJECT_ID,SETTINGS_JSON,REPORT,EXP_NAME,EXP_Q,EXP_DESC,DB_HOST,DB_PORT,DB_USER,PW_FILE
suppressMessages({library(DBI); library(RMySQL); library(jsonlite)})
pw <- as.vector(read.delim(PW_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
con <- dbConnect(RMySQL::MySQL(), user = DB_USER, password = pw, host = DB_HOST, port = as.integer(DB_PORT), dbname = "operational"); rm(pw)
dbExecute(con, "SET NAMES utf8")
q <- function(x) as.character(dbQuoteString(con, x))
exp <- dbGetQuery(con, sprintf("SELECT id, experiment_code FROM experiments WHERE experiment_code = %s", q(PROJECT_ID)))
stopifnot(nrow(exp) == 1); eid <- exp$id
st <- dbGetQuery(con, sprintf("SELECT id FROM settings WHERE experiment_code = %s", q(PROJECT_ID))); stopifnot(nrow(st) == 1)
rp <- dbGetQuery(con, sprintf("SELECT id, content FROM reports WHERE experiment_id = %d", eid)); stopifnot(nrow(rp) == 1)
js <- paste(readLines(SETTINGS_JSON, warn = FALSE), collapse = "")
stopifnot(fromJSON(js)$rnaseq_db_table == paste0(PROJECT_ID, "_sc_rna_seq_table"))
dbBegin(con)
ok <- tryCatch({
  dbExecute(con, sprintf("UPDATE settings SET experiment_settings = %s, updated_at = NOW() WHERE id = %d", q(js), st$id))
  dbExecute(con, sprintf("UPDATE experiments SET name = %s, main_question = %s, description = %s, updated_at = NOW() WHERE id = %d",
                         q(EXP_NAME), q(EXP_Q), q(EXP_DESC), eid))
  if (rp$content != REPORT) {
    dbExecute(con, sprintf("INSERT INTO report_revisions (report_id, content, created_at, updated_at) VALUES (%d, %s, NOW(), NOW())", rp$id, q(rp$content)))
    dbExecute(con, sprintf("UPDATE reports SET content = %s, updated_at = NOW() WHERE id = %d", q(REPORT), rp$id))
  }
  dbCommit(con); TRUE
}, error = function(e) { dbRollback(con); message("rolled back: ", conditionMessage(e)); FALSE })
stopifnot(ok)
## read back
s2 <- fromJSON(dbGetQuery(con, sprintf("SELECT experiment_settings FROM settings WHERE id = %d", st$id))$experiment_settings)
e2 <- dbGetQuery(con, sprintf("SELECT id, name, experiment_code, updated_at FROM experiments WHERE id = %d", eid))
r2 <- dbGetQuery(con, sprintf("SELECT id, LENGTH(content) n, updated_at FROM reports WHERE id = %d", rp$id))
rv <- dbGetQuery(con, sprintf("SELECT id, created_at FROM report_revisions WHERE report_id = %d ORDER BY id", rp$id))
pm <- dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM permissions WHERE authable_type = 'experiments' AND authable_id = %d", eid))
dbDisconnect(con)
print(s2[c("data_db_name", "rnaseq_db_table", "pca")]); print(e2); print(r2); print(tail(rv, 2)); print(pm)
EXP_ID <- eid; SET_ID <- st$id; REP_ID <- rp$id; REV_ID <- max(rv$id)

# %% [markdown]
# ## 3 · Change record `03_biologic/operational_db_changes.md`

# %%
import rpy2.robjects as ro
eid, sid, rid, rev = (int(ro.r(x)[0]) for x in ("EXP_ID", "SET_ID", "REP_ID", "REV_ID"))
md = f"""# BioLOGIC operational database changes for project `{PROJECT_ID}`

Date: {datetime.datetime.now().isoformat(timespec='seconds')}. Database `operational` on `{DB_HOST}:{DB_PORT}`
(notebook `03_biologic/04_biologic_operational_db.ipynb`, analysis mode `{MODE}`).
Backups of the previous rows: `workdir/analysis/biologic/backup_{STAMP}/operational_*.json|rds`; previous data tables:
`{BIO['data_db']}.{PROJECT_ID}_*_bak{STAMP}`; previous app `{PROJECT_ID}_app_bak_{STAMP}`; previous web files
`bioLOGIC_external/data/{PROJECT_ID}/html_bak_{STAMP}`.

| table | id | change |
|---|---|---|
| `settings` | {sid} | `experiment_settings` = `workdir/analysis/biologic/{MODE}/{PROJECT_ID}_settings.json` |
| `experiments` | {eid} | name "{EXP_NAME}", main question, description |
| `reports` | {rid} | new report description (previous text saved as `report_revisions` id {rev}) |
| `permissions` | - | unchanged |

Data tables in `{BIO['data_db']}` replaced by notebooks 01-02: `{PROJECT_ID}_PCA`, `{PROJECT_ID}_sc_rna_seq_table`,
`{PROJECT_ID}_cat_reference_db_table`, `{PROJECT_ID}_geneID_tb`, `{PROJECT_ID}_gene_expr_tb`.

## Undo

1. Data tables (in `{BIO['data_db']}`), for each table T: `DROP TABLE T; RENAME TABLE T_bak{STAMP} TO T;`
2. Operational rows: restore `experiment_settings` (settings {sid}), name/main_question/description (experiments {eid}) and
   `content` (reports {rid}) from the backup JSON files, e.g. in R:
   `s <- readRDS("operational_settings.rds"); dbExecute(con, sprintf("UPDATE settings SET experiment_settings = %s WHERE id = {sid}", dbQuoteString(con, s$experiment_settings)))`
   and `DELETE FROM report_revisions WHERE id = {rev};`
3. Files: move `{PROJECT_ID}_app_bak_{STAMP}` back to `{PROJECT_ID}_app` and `html_bak_{STAMP}` back to `html`.
"""
(Path.cwd() / "operational_db_changes.md").write_text(md); print(md)
