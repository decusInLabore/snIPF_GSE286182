# title: BioLOGIC project entries (operational database) and report description
# %% [markdown]
# # BioLOGIC project entries (operational database) and report description - geosketch, 50,000 nuclei
#
# Creates the **new** BioLOGIC project **`GSE286182`** in the database `operational` (analyst-authorised; nothing existed under this
# id) and writes the report description shown in the website's **Report** section. Adapted from the project 578 notebook
# (which updated existing rows; here every row is new). One transaction, preconditions asserted, every row read back.
#
# | table | change |
# |---|---|
# | `experiments` | **new row**: code `GSE286182`, project_id 94 (Idiopathic pulmonary fibrosis), lab `Literature`, lead scientist Brintha Selvarajah |
# | `settings` | **new row**: `experiment_settings` = settings JSON of notebook 02 |
# | `reports` | **new row**: report description (Overview, Where to start, Gene-level views, Please note) |
# | `permissions` | **one new row**: user 338 (Brintha Selvarajah), type `WRITE`, `experiments`, the new experiment id - mirrors the IPF experiment 349 as requested by the analyst; no other permission row is copied |
#
# `04_biologic/operational_db_changes.md` documents the new ids, tables, backups and the undo statements.
#
# Run after notebooks 02 and 03: `sbatch --export=ALL,BOOK=04_biologic,NOTEBOOKS=04_biologic_operational_db --cpus-per-task=2 --mem=16G --time=02:00:00 slurm/run_notebooks.sh`

# %%
import json, datetime
design, samples = load_ipf_design()
BIO = design["biologic"]; W = BIO["website"]; EXPD = BIO["experiment"]; PROJECT_ID = BIO["project_id"]; STAMP = BIO["backup_stamp"]
MODE = W.get("viewer_mode") or ("geosketch" if geosketch_mode(design) else "full"); DGE_MODE = W.get("dge_mode") or MODE
BWORK = V2WORK / "biologic" / MODE; BAK = V2WORK / "biologic" / f"backup_{STAMP}"; BAK.mkdir(parents=True, exist_ok=True)
SETTINGS_JSON = str(BWORK / f"{PROJECT_ID}_settings.json"); BAK_S = str(BAK)
assert Path(SETTINGS_JSON).exists()
bcols = pd.read_csv(BWORK / "biologic_dge_columns.csv")
site, mdata = BIO["site_url"], f"{BIO['site_url']}/mdata/{PROJECT_ID}/html"
d0 = bcols.set_index("contrast").loc[W["default_contrast"]]
APP_URL = BIO["shiny_url"] + f"{PROJECT_ID}_app/"
assert d0.celltype == "ATII"

# %% [markdown]
# ## 1 · Report description (Report section of the website)

# %%
REPORT = f"""<p><strong>Overview:</strong></p>
<p>This project presents a re-analysis of the single-nuclei RNA-seq data of GSE286182 (Adams, Schupp et al., bioRxiv 2025):
514,988 nuclei from 54 lung cores of 19 subjects (30 Control cores from 10 donors, 24 IPF cores from 9 patients), 10x Genomics 3' v3.1,
with the micro-CT surface density of every core as a local measure of fibrosis. The data were processed in python/scanpy:
quality control, ambient RNA removal (decontX), doublet removal, integration (scANVI, one batch per core) and annotation with the 47
cell types of the original publication. The cores are grouped into the fibrosis grades Control, Mild, Intermediate and Advanced
(Gaussian mixture on the surface density).</p>
<p><strong>Where to start:</strong></p>
<ul>
<li>[<a href="{mdata}/Main_Analysis.html">Main_Analysis</a>]: design and core metadata, quality control, ambient RNA and doublets,
integration, cell types, cell cycle, cell numbers, marker genes, heat maps, dot plots and violin plots.</li>
<li>[<a href="{mdata}/Fibrosis_Progression.html">Fibrosis_Progression</a>]: fibrosis grades from micro-CT surface density, cell-type composition along
the grades, healthy-to-disease ordering of nuclei within each cell type and genes trending with the fibrosis grade.</li>
<li>[<a href="{mdata}/DGE_Analysis.html">DGE_Analysis</a>]: IPF vs Control differential gene expression per cell type
(pseudobulk per patient, glmGamPoi), enrichment analyses (over-representation, fgsea). Every volcano and MA plot links to its interactive version on this website.</li>
<li>[<a href="{mdata}/FeatureView.html">FeatureView</a>]: single-nucleus viewer (<a href="{APP_URL}">stand-alone app</a>). Plots open split into
Control | Mild | Intermediate | Advanced; the UMAP is the scANVI integration.</li>
</ul>
<p><strong>Gene-level views:</strong> GeneView, VennView and the 2D Scatterplot use the IPF vs Control results of
{len(bcols)} cell types (columns <em>contrast_&lt;i&gt;_logFC</em>, <em>_padj</em> and <em>_lg10p</em>). Example:
<a href="{d0.volcano_url}">volcano plot</a> and <a href="{d0.ma_url}">MA plot</a> of {d0.celltype} cells.
Gene sets can be turned into heat maps in <a href="{site}/{PROJECT_ID}/category-view?category_type=Create%20heat%20map">[CategoryView] &gt; Create heat map</a>
(human gene symbols, separated by commas or pasted from Excel).</p>
<p><strong>Please note:</strong> this is a <strong>GEOSKETCH PILOT</strong>: the FeatureView viewer, the cell table, the average expression and the
reports use a 50,000-nucleus geometric sketch of the 488,392 nuclei that passed quality control (the differential expression
is computed on the same sketch, {DGE_MODE}); the pilot choices (integration, UMAP, annotation, fibrosis grades) are pending confirmation by the analyst and the website will be
refreshed after the full-data run (analysis date {datetime.date.today().isoformat()}). All plots on this website have their own URL: to discuss an
observation, add a paragraph to this report, mark the words that should become a link, use the pin icon and paste the
URL of the plot; press [Update] below the report to save it.</p>"""
REPORT = re.sub(r"\s*\n\s*", " ", REPORT).strip()
EXP_NAME, EXP_Q, EXP_LEAD, EXP_PROJECT, EXP_USER = EXPD["name"], EXPD["main_question"], EXPD["lead_scientist"], int(EXPD["project_id"]), int(EXPD["permission_user_id"])
EXP_DESC = design["documentation"]["abstract"].strip().replace("\n", " ") if False else " ".join(str(design["documentation"]["abstract"]).split())
LABNAME = BIO["lab_name"]
assert EXP_NAME == "IPF snRNA-seq of microCT-graded lung cores (GSE286182)" and LABNAME == "Literature"
print(len(REPORT), "characters"); show(REPORT)

# %% [markdown]
# ## 2 · Back up, assert preconditions, write in ONE transaction, read back
#
# Backup (before any write): the IPF experiment row 349, its permissions and the highest ids of the four tables go to
# `workdir/biologic/backup_<stamp>/operational_before_new_project.json` (no `GSE286182` row existed).

# %%
DB_HOST, DB_PORT, DB_USER, PW_FILE = BIO["db_host"], int(BIO["db_port"]), BIO["db_user"], BIO["db_password_file"]

# %%
%%R -i PROJECT_ID,SETTINGS_JSON,REPORT,EXP_NAME,EXP_Q,EXP_DESC,EXP_LEAD,EXP_PROJECT,EXP_USER,LABNAME,DB_HOST,DB_PORT,DB_USER,PW_FILE,BAK_S
suppressMessages({library(DBI); library(RMySQL); library(jsonlite)})
pw <- as.vector(read.delim(PW_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
con <- dbConnect(RMySQL::MySQL(), user = DB_USER, password = pw, host = DB_HOST, port = as.integer(DB_PORT), dbname = "operational"); rm(pw)
dbExecute(con, "SET NAMES utf8")
q <- function(x) as.character(dbQuoteString(con, x))
## preconditions
ex0 <- dbGetQuery(con, sprintf("SELECT id FROM experiments WHERE LOWER(experiment_code) = LOWER(%s)", q(PROJECT_ID))); stopifnot(nrow(ex0) == 0)
st0 <- dbGetQuery(con, sprintf("SELECT id FROM settings WHERE LOWER(experiment_code) = LOWER(%s)", q(PROJECT_ID))); stopifnot(nrow(st0) == 0)
pj <- dbGetQuery(con, sprintf("SELECT id, name FROM projects WHERE id = %d", EXP_PROJECT)); stopifnot(nrow(pj) == 1)
us <- dbGetQuery(con, sprintf("SELECT id, name FROM users WHERE id = %d", EXP_USER)); stopifnot(nrow(us) == 1, us$name == EXP_LEAD)
ipf <- dbGetQuery(con, "SELECT * FROM experiments WHERE id = 349"); stopifnot(nrow(ipf) == 1, ipf$project_id == EXP_PROJECT)
ipf_perm <- dbGetQuery(con, "SELECT * FROM permissions WHERE authable_type = 'experiments' AND authable_id = 349")
mx <- sapply(c("experiments", "settings", "reports", "permissions"), function(tb) dbGetQuery(con, sprintf("SELECT COALESCE(MAX(id), 0) m FROM %s", tb))$m)
js <- paste(readLines(SETTINGS_JSON, warn = FALSE), collapse = "")
stopifnot(fromJSON(js)$rnaseq_db_table == paste0(PROJECT_ID, "_sc_rna_seq_table"), fromJSON(js)$data_db_name == "sc_data")
## backup (before the write)
writeLines(toJSON(list(date = format(Sys.time()), project_exists = FALSE, ipf_experiment_349 = ipf, ipf_permissions = ipf_perm, max_ids_before = as.list(mx)),
                  auto_unbox = TRUE, pretty = TRUE, dataframe = "rows"), file.path(BAK_S, "operational_before_new_project.json"))
## ONE transaction
dbBegin(con)
res <- tryCatch({
  n1 <- dbExecute(con, sprintf("INSERT INTO experiments (name, project_id, experiment_code, main_question, description, lab, lead_scientist, created_at, updated_at) VALUES (%s, %d, %s, %s, %s, %s, %s, NOW(), NOW())",
                               q(EXP_NAME), EXP_PROJECT, q(PROJECT_ID), q(EXP_Q), q(EXP_DESC), q(LABNAME), q(EXP_LEAD)))
  eid <- dbGetQuery(con, "SELECT LAST_INSERT_ID() id")$id
  n2 <- dbExecute(con, sprintf("INSERT INTO settings (experiment_code, experiment_settings, created_at, updated_at) VALUES (%s, %s, NOW(), NOW())", q(PROJECT_ID), q(js)))
  n3 <- dbExecute(con, sprintf("INSERT INTO reports (experiment_id, content, created_at, updated_at) VALUES (%d, %s, NOW(), NOW())", eid, q(REPORT)))
  n4 <- dbExecute(con, sprintf("INSERT INTO permissions (user_id, authable_id, authable_type, type, created_at, updated_at) VALUES (%d, %d, 'experiments', 'WRITE', NOW(), NOW())", EXP_USER, eid))
  stopifnot(n1 == 1, n2 == 1, n3 == 1, n4 == 1)
  dbCommit(con); eid
}, error = function(e) { dbRollback(con); message("rolled back: ", conditionMessage(e)); NULL })
stopifnot(!is.null(res)); eid <- res
## read back
e2 <- dbGetQuery(con, sprintf("SELECT id, name, project_id, experiment_code, lab, lead_scientist, LEFT(main_question, 60) mq, LENGTH(description) nd FROM experiments WHERE id = %d", eid))
s2 <- dbGetQuery(con, sprintf("SELECT id, experiment_code, LENGTH(experiment_settings) n FROM settings WHERE experiment_code = %s", q(PROJECT_ID)))
r2 <- dbGetQuery(con, sprintf("SELECT id, experiment_id, LENGTH(content) n FROM reports WHERE experiment_id = %d", eid))
p2 <- dbGetQuery(con, sprintf("SELECT id, user_id, authable_id, authable_type, type FROM permissions WHERE authable_type = 'experiments' AND authable_id = %d", eid))
sj <- fromJSON(dbGetQuery(con, sprintf("SELECT experiment_settings FROM settings WHERE id = %d", s2$id))$experiment_settings)
rc <- dbGetQuery(con, sprintf("SELECT content FROM reports WHERE id = %d", r2$id))$content
dbDisconnect(con)
print(e2); print(s2); print(r2); print(p2)
print(sj[c("public_access", "data_db_name", "rnaseq_db_table", "pca", "primary_gene_symbol")]); print(sj$lab)
stopifnot(nrow(p2) == 1, p2$user_id == EXP_USER, p2$type == "WRITE", identical(rc, REPORT), nrow(s2) == 1, nrow(r2) == 1, nrow(e2) == 1)
EXP_ID <- eid; SET_ID <- s2$id; REP_ID <- r2$id; PERM_ID <- p2$id

# %% [markdown]
# ## 3 · Change record `operational_db_changes.md`

# %%
import rpy2.robjects as ro
eid, sid, rid, pid = (int(ro.r(x)[0]) for x in ("EXP_ID", "SET_ID", "REP_ID", "PERM_ID"))
md = f"""# BioLOGIC operational database changes for project `{PROJECT_ID}`

Date: {datetime.datetime.now().isoformat(timespec='seconds')}. Database `operational` on `{DB_HOST}:{DB_PORT}`
(notebook `04_biologic/04_biologic_operational_db.ipynb`; label for all outputs: geosketch, 50,000 nuclei, pilot pending analyst confirmation).
All rows are NEW (nothing existed under `{PROJECT_ID}`; preconditions asserted, one transaction, read back).
Backup record (before the write): `workdir/biologic/backup_{STAMP}/operational_before_new_project.json` (IPF experiment 349 row and its
permissions, highest ids per table before the insert).

## New rows (database `operational`)

| table | id | content |
|---|---|---|
| `experiments` | {eid} | code `{PROJECT_ID}`, name "{EXP_NAME}", project_id {EXP_PROJECT}, lab `{LABNAME}`, lead scientist {EXP_LEAD} |
| `settings` | {sid} | `experiment_code` = `{PROJECT_ID}`, `experiment_settings` = `workdir/biologic/{MODE}/{PROJECT_ID}_settings.json` |
| `reports` | {rid} | report description for experiment {eid} |
| `permissions` | {pid} | user_id {EXP_USER} (Brintha Selvarajah), type WRITE, authable_type `experiments`, authable_id {eid}; mirrors IPF experiment 349 (analyst request); no other permission row |

## Undo

1. Operational rows (one transaction; run as the admin account, check the ids first):
   ```sql
   START TRANSACTION;
   DELETE FROM permissions WHERE id = {pid} AND authable_type = 'experiments' AND authable_id = {eid} AND user_id = {EXP_USER};
   DELETE FROM report_revisions WHERE report_id = {rid};
   DELETE FROM reports WHERE id = {rid} AND experiment_id = {eid};
   DELETE FROM settings WHERE id = {sid} AND experiment_code = '{PROJECT_ID}';
   DELETE FROM experiments WHERE id = {eid} AND experiment_code = '{PROJECT_ID}';
   COMMIT;
   ```
   (`report_revisions` has no rows unless the report was edited on the website.)
2. Website tables in `sc_data` (written by notebook 02): `DROP TABLE sc_data.{PROJECT_ID}_sc_rna_seq_table; DROP TABLE sc_data.{PROJECT_ID}_cat_reference_db_table;`
   The cell table `sc_data.{PROJECT_ID}_PCA` was re-written (it pre-existed from the viewer builder, notebook 01): restore the original with
   `DROP TABLE sc_data.{PROJECT_ID}_PCA; RENAME TABLE sc_data.{PROJECT_ID}_PCA_bak{STAMP} TO sc_data.{PROJECT_ID}_PCA;`
   (the shiny app user keeps its table-level SELECT grants across DROP / RENAME of the name).
3. Files: remove `bioLOGIC_external/data/{PROJECT_ID}/` (web folder, new), `data/biologic_active_object/{PROJECT_ID}.bioLOGIC.Robj` (new).
"""
(Path.cwd() / "operational_db_changes.md").write_text(md); print(md)
