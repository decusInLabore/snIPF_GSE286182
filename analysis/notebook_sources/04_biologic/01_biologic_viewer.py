# title: BioLOGIC single-cell viewer (shiny app)
# %% [markdown]
# # BioLOGIC single-cell viewer (shiny app) - geosketch, 50,000 nuclei
#
# Builds the BioLOGIC single-cell viewer (`biologicViewerSC`, golem/shiny app with a MySQL back end) for the new
# project id **`GSE286182`** (nothing existed under this id; an existing app folder would be moved to
# `GSE286182_app_bak_<stamp>`). Skill `sc-biologic-viewer-shinyapp`; adapted from the project 578 viewer notebook
# (provenance only, not needed at run time).
#
# * **Cells shown:** the 50,000-nucleus geometric sketch (**geosketch pilot, choices pending analyst confirmation**); the
#   central switch (`SNIPF632_USE_GEOSKETCH=0`) builds the app from the full object without code changes.
# * **Counts:** ambient-corrected `decontX_counts`, log-normalised in the app (`NormalizeData`, scale factor 10,000).
# * **Default plot split:** `fibrosis_grade` with panels **Control | Mild | Intermediate | Advanced** (colours
#   `fibrosis_grade_color`), design `biologic.viewer`.
# * **Coordinates:** `UMAP_1/2` = `X_umap` (scANVI, no cell-cycle regression, n_neighbors 15, min_dist 0.1; the app opens
#   on it); further UMAPs (`X_umap_author`, authorparams, unintegrated, the n_neighbors x min_dist grid) as
#   `UMAP_<name>_1/2` and `tSNE_1/2` as cell metadata; the PCA stays a reduction (the app builder needs at least one).
# * **Colours:** `clusterName`/`clusterColor`, `sampleName`/`sampleColor`, `sample_group`/`groupColor`, every `cta_*` with
#   its `cta_*_color`.
# * Data tables written by the app builder in `sc_data`: `GSE286182_geneID_tb`, `GSE286182_gene_expr_tb`.
#
# Run on the Crick HPC from `analysis`:
# `sbatch --export=ALL,BOOK=04_biologic,NOTEBOOKS=01_biologic_viewer --cpus-per-task=8 --mem=256G --time=12:00:00 slurm/run_notebooks.sh`

# %%
import shutil, datetime
import anndata as ad
design, samples = load_ipf_design()
BIO = design["biologic"]; V = BIO["viewer"]; PROJECT_ID = BIO["project_id"]; STAMP = BIO["backup_stamp"]
VMODE = BIO["website"].get("viewer_mode")       # analyst decision (design biologic.website.viewer_mode); null = central switch
adata, use_gs = load_input(design, ROOT, force=VMODE)
MODE = "geosketch" if use_gs else "full"
BWORK = V2WORK / "biologic" / MODE; BWORK.mkdir(parents=True, exist_ok=True)
RDS = str(BWORK / f"{PROJECT_ID}_viewer_input.rds")      # AnnData -> Seurat (anndata2ri)
RDS_CLEAN = str(BWORK / f"{PROJECT_ID}_viewer_seurat.rds")  # cleaned object used by the app and the website tables
APP_DIR = Path(BIO["shiny_base_path"]) / f"{PROJECT_ID}_app"
APP_BAK = Path(BIO["shiny_base_path"]) / f"{PROJECT_ID}_app_bak_{STAMP}"
FEATUREVIEW_HTML = HTML / "analysis" / "04_biologic" / BIO["website"]["featureview_html"]; FEATUREVIEW_HTML.parent.mkdir(parents=True, exist_ok=True)
print(f"mode {MODE} | project_id {PROJECT_ID} | app {APP_DIR} | default split {V['default_split']} {V['split_levels']}")

# %% [markdown]
# ## 1 · Viewer object
#
# Every 2-D embedding becomes a pair of metadata columns; an embedding identical to another one is written once only.
# Columns not useful in the viewer (cell ids, QC flags, per-cell probabilities) are dropped.

# %%
a = ad.AnnData(X=adata.layers[V["counts_layer"]].copy(), obs=adata.obs.copy(), var=pd.DataFrame(index=adata.var_names))
a.layers["counts"] = a.X.copy()
written = {}
for name, key in V["umaps"].items():
    if key not in adata.obsm:
        print("not in object:", key); continue
    emb = np.asarray(adata.obsm[key])[:, :2]
    dup = [n for n, e in written.items() if np.allclose(e, emb)]
    if dup:
        print(f"{key} identical to {dup[0]} - not written twice"); continue
    a.obs[f"{name}_1"], a.obs[f"{name}_2"] = emb[:, 0], emb[:, 1]; written[name] = emb
if V.get("tsne") in adata.obsm:
    a.obs["tSNE_1"], a.obs["tSNE_2"] = np.asarray(adata.obsm[V["tsne"]])[:, 0], np.asarray(adata.obsm[V["tsne"]])[:, 1]
a.obsm["X_pca"] = np.asarray(adata.obsm["X_pca"])   # kept as a reduction: seuratObjectToViewer needs >= 1 reduction
print("X_umap == X_umap_scANVI_none:", np.allclose(adata.obsm["X_umap"], adata.obsm["X_umap_scANVI_none"]))
a.obs = a.obs.drop(columns=[c for c in V["drop_obs"] if c in a.obs.columns])
a.obs["cellID"] = a.obs_names.astype(str)
print(f"{a.n_obs:,} cells x {a.n_vars:,} genes; {a.obs.shape[1]} metadata columns")
print([c for c in a.obs.columns if re.match(r"^(UMAP|tSNE|PC)_", c)])
del adata
anndata_to_seurat_rds(a, RDS, counts_layer="counts", keep_obsm=("X_pca",))
del a

# %% [markdown]
# ## 2 · Clean the cell metadata (template)
#
# Numeric text becomes numeric; label text: spaces → `_`, `+` → `pos`, `-` → `neg`, other special characters → `_`
# (colour and id columns unchanged); numeric NA → 0, text NA → `NA`; `.` in column names → `_`. Reductions with more than
# 50 dimensions are removed (template; the PCA is kept), counts are log-normalised.

# %%
%%R -i RDS,RDS_CLEAN
suppressMessages({library(Seurat); library(dplyr)})
OsC <- readRDS(RDS)
if ("originalexp" %in% names(OsC@assays)) OsC <- RenameAssays(OsC, assay.name = "originalexp", new.assay.name = "RNA")
DefaultAssay(OsC) <- "RNA"
for (a in setdiff(names(OsC@assays), "RNA")) OsC[[a]] <- NULL
red_dims <- sapply(Reductions(OsC), function(r) ncol(Embeddings(OsC, r)))   # template: drop reductions > 50 dims
for (r in names(red_dims)[red_dims > 50]) OsC[[r]] <- NULL
stopifnot(length(Reductions(OsC)) >= 1)          # seuratObjectToViewer loops over 1:length(reductions)
print(Reductions(OsC))
md <- OsC@meta.data
for (i in seq_len(ncol(md))) {
  col_data <- as.character(md[, i]); num_data <- suppressWarnings(as.numeric(col_data))
  if (!all(is.na(num_data)) && sum(is.na(num_data)) == sum(is.na(col_data) | col_data %in% c("NA", "nan", "NaN"))) md[, i] <- num_data else md[, i] <- col_data
}
keep_as_is <- grep("(Color$|_color$|^cellID$|_key$|Colors$)", names(md), value = TRUE)
clean_label <- function(x) { x <- gsub(" ", "_", x); x <- gsub("\\+", "pos", x); x <- gsub("-", "neg", x)
  x <- gsub("[^A-Za-z0-9_]", "_", x); x <- gsub("_+", "_", x); gsub("^_|_$", "", x) }
for (cn in names(md)) {
  if (is.character(md[[cn]])) {
    md[[cn]][is.na(md[[cn]]) | md[[cn]] %in% c("nan", "NaN")] <- "NA"
    if (!(cn %in% keep_as_is)) md[[cn]] <- clean_label(md[[cn]])
  } else md[[cn]][is.na(md[[cn]])] <- 0
}
names(md) <- gsub("\\.", "_", names(md)); md <- md[, !duplicated(names(md))]
md$all <- "all"; md$cellID <- rownames(md)
OsC@meta.data <- md
OsC <- NormalizeData(OsC, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
print(OsC)
print(c(min_counts = min(OsC[["RNA"]]$counts), max_counts = max(OsC[["RNA"]]$counts), max_data = max(OsC[["RNA"]]$data)))
print(table(OsC$fibrosis_grade))
saveRDS(OsC, RDS_CLEAN)

# %% [markdown]
# ## 3 · Viewer parameters: default split and colours
#
# `scanObjParams` lists the split options; the app opens with the **first** split option, and orders the panels by the
# order of that column's entries in the colour list. `fibrosis_grade` is therefore moved to the first place and its
# colours are set in the order Control, Mild, Intermediate, Advanced. Colours: `clusterColor`, `sampleColor` and every other label column with a
# one-to-one colour column (e.g. `fibrosis_grade` ↔ `fibrosis_grade_color`).

# %%
SPLIT, LEVELS = V["default_split"], ",".join(V["split_levels"])

# %%
%%R -i SPLIT,LEVELS
suppressMessages(library(biologicViewerSC))
params <- scanObjParams(obj = OsC, NmaxSplit = 42, NcatColorMax = 42)
md <- OsC@meta.data
colour_cols <- grep("(Color$|_color$)", names(md), value = TRUE)
partner <- function(cn) {
  pref <- intersect(c(paste0(cn, "Color"), paste0(cn, "_color"), sub("Name$", "Color", cn)), colour_cols)
  for (pc in unique(c(pref, colour_cols))) {
    if (pc == cn) next
    d <- unique(md[, c(cn, pc)])
    if (nrow(d) == length(unique(md[[cn]])) && all(grepl("^#[0-9A-Fa-f]{6}", d[[pc]]))) return(pc)
  }
  NA
}
set_from <- c()
for (cn in names(params$catColorList)) {
  pc <- partner(cn)
  if (!is.na(pc)) { d <- unique(md[, c(cn, pc)]); params$catColorList[[cn]] <- setNames(as.vector(d[[pc]]), as.vector(d[[cn]])); set_from <- c(set_from, paste0(cn, " <- ", pc)) }
}
print(set_from)
## default split + panel order
LEVELS <- strsplit(LEVELS, ",")[[1]]
stopifnot(SPLIT %in% params$splitPlotsBy, all(LEVELS %in% unique(md[[SPLIT]])))
lv <- c(LEVELS, setdiff(unique(md[[SPLIT]]), LEVELS))
params$catColorList[[SPLIT]] <- params$catColorList[[SPLIT]][lv]
params$splitPlotsBy <- c(params$splitPlotsBy[params$splitPlotsBy == SPLIT], params$splitPlotsBy[params$splitPlotsBy != SPLIT])
print(head(params$splitPlotsBy, 6))
print(params$catColorList[[SPLIT]])
print(head(params$x_axis, 8))

# %% [markdown]
# ## 4 · Replace the app: back up the old folder, build the new app
#
# The old app folder is moved to `GSE286182_app_bak_<stamp>` if it exists (new project: none); `seuratObjectToViewer` writes the new app, its parameter
# files and the expression tables `GSE286182_geneID_tb` / `GSE286182_gene_expr_tb` (database `sc_data`; new, nothing replaced). The database password is read from the house
# location and never printed.

# %%
if APP_DIR.exists() and not APP_BAK.exists():
    shutil.move(str(APP_DIR), str(APP_BAK)); print("old app moved to", APP_BAK)
else:
    print("backup present:", APP_BAK.exists(), "| app folder present:", APP_DIR.exists())
DB_HOST, DB_PORT, DB_USER, DATA_DB = BIO["db_host"], int(BIO["db_port"]), BIO["db_user"], BIO["data_db"]
PW_FILE, SHINY_BASE, GENE_DEFAULT = BIO["db_password_file"], BIO["shiny_base_path"], V["gene_default"]

# %%
%%R -i PROJECT_ID,DB_HOST,DB_PORT,DB_USER,DATA_DB,PW_FILE,SHINY_BASE,GENE_DEFAULT
db.pwd <- as.vector(read.delim(PW_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
stopifnot(GENE_DEFAULT %in% rownames(OsC))
biologicViewerSC::seuratObjectToViewer(
  params = params, project_id = PROJECT_ID, projectPath = SHINY_BASE, OsC = OsC,
  dataMode = "MySQL", host = DB_HOST, port = as.integer(DB_PORT), dbname = DATA_DB,
  db.pwd = db.pwd, db.user = DB_USER, appDomains = c("bioinformatics.crick.ac.uk", "10.%"),
  geneDefault = GENE_DEFAULT, defaultSplitOption = SPLIT
)
rm(db.pwd)
app <- file.path(SHINY_BASE, paste0(PROJECT_ID, "_app"))
print(list.files(app))
mp <- read.delim(file.path(app, "parameters", "menuParameters.txt"))
print(head(mp[mp$menuName == "splitPlotsBy", c("colOption", "displayOrder")], 4))
cp <- read.delim(file.path(app, "parameters", "colorParameters.txt"))
print(cp[cp$menuName == SPLIT, ])
stopifnot(identical(as.character(cp$colOption[cp$menuName == SPLIT]), LEVELS[LEVELS %in% cp$colOption[cp$menuName == SPLIT]]))

# %%
(APP_DIR / "restart.txt").touch()     # shiny server: start new sessions with the new app
print("app URL:", BIO["shiny_url"] + f"{PROJECT_ID}_app/")

# %% [markdown]
# ## 5 · Gateway page `html_local/analysis/04_biologic/FeatureView.html`
#
# A plain iframe page (no JavaScript); on the BioLOGIC website every top-level `.html` file becomes a navigation tab,
# so this page is the **FeatureView** tab.

# %%
old_fv = FEATUREVIEW_HTML.read_text() if FEATUREVIEW_HTML.exists() else ""
bak_dir = V2WORK / "biologic" / f"backup_{STAMP}"
if old_fv and not (bak_dir / "FeatureView.html").exists():
    bak_dir.mkdir(parents=True, exist_ok=True); (bak_dir / "FeatureView.html").write_text(old_fv)
url = BIO["shiny_url"] + f"{PROJECT_ID}_app/"
FEATUREVIEW_HTML.write_text(f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>{PROJECT_ID} single-cell viewer</title>
<style>
body {{ margin: 0; }}
iframe {{ display: block; background: #000; border: none; height: 100vh; width: 100vw; }}
</style>
</head>
<body>
<iframe src="{url}" title="{PROJECT_ID} single-cell viewer"></iframe>
</body>
</html>
""")
(HTML / "FeatureView.html").write_text(FEATUREVIEW_HTML.read_text())   # also at the html_local top level
print(FEATUREVIEW_HTML.read_text())
