# title: BioLOGIC data object and website tables
# %% [markdown]
# # BioLOGIC data object and website tables
#
# Creates the BioLOGIC data object (`Obio`, class `bioLOGIC`, package `biologicSeqTools2`) for project_id **`IPF`** and
# **replaces** the website tables of the old project in the database `sc_data` (backups `*_bak<stamp>`):
#
# | table | content | template section |
# |---|---|---|
# | `IPF_PCA` | cell metadata and coordinates (the website's cell plots) | `sc_PartC_Analysis.Rmd`, chunk `old_res` |
# | `IPF_sc_rna_seq_table` | one row per gene: average expression per cell type, percent of cells expressing, **IPF vs Control DGE results** | `populate_expr_database` |
# | `IPF_cat_reference_db_table` | gene-set categories of CategoryView, restricted to the project genes | `create_ref` |
# | settings JSON | website settings (written to `operational.settings` by notebook 04) | `create_microwebsite` |
#
# **DGE columns.** The volcano and MA plots of the website's 2D scatterplot read the gene-table columns by prefix:
# `contrast_<i>_logFC_<name>` (log2 fold change), `contrast_<i>_padj_<name>` (adjusted p value),
# `contrast_<i>_lg10p_<name>` (−log10 padj) and `add_MA_cts_MA_Avg_<name>` (mean log expression of the cells of the
# contrast's two groups, MA x axis). Volcano plot: x = logFC, y = lg10p; MA plot: x = add_MA_cts_MA_Avg, y = logFC. The names come from
# `biologic_dge_columns()` (`lib/snipf632.py`), the same function that writes the links under the volcano and MA plots
# of the DGE report, so report links and table columns always agree. Source: pseudobulk glmGamPoi results of the DGE
# book (`workdir/analysis/dge/<dge_mode>/`; design `biologic.website.dge_mode`, independent of the viewer object).
#
# Run after notebook 01 (it uses the cleaned viewer object):
# `sbatch --export=ALL,BOOK=03_biologic,NOTEBOOKS=02_biologic_website_tables --cpus-per-task=8 --mem=256G --time=12:00:00 slurm/run_notebooks.sh`

# %%
design, samples = load_ipf_design()
BIO = design["biologic"]; W = BIO["website"]; PROJECT_ID = BIO["project_id"]; STAMP = BIO["backup_stamp"]
VIEW_MODE = W.get("viewer_mode") or ("geosketch" if geosketch_mode(design) else "full")   # viewer object (cell table, averages)
DGE_MODE = W.get("dge_mode") or VIEW_MODE                                                   # DGE results + MA cells
MODE = VIEW_MODE
BWORK = V2WORK / "biologic" / MODE
RDS_CLEAN = str(BWORK / f"{PROJECT_ID}_viewer_seurat.rds")
DGE_DIR = V2WORK / "dge" / DGE_MODE
SETTINGS_JSON = str(BWORK / f"{PROJECT_ID}_settings.json")
OBIO_FN = str(BWORK / f"{PROJECT_ID}.bioLOGIC.Robj")
OBIO_ACTIVE = DATA / "biologic_active_object" / f"{PROJECT_ID}.bioLOGIC.Robj"   # house location of the active object
WORK_DIR = str(BWORK) + "/"; ROOT_DIR = str(ROOT) + "/"; HTML_DIR = str(HTML) + "/"
print("viewer object:", VIEW_MODE, RDS_CLEAN, Path(RDS_CLEAN).exists(), "| DGE results:", DGE_MODE, DGE_DIR)

# %% [markdown]
# ## 1 · DGE result columns
#
# One block of four columns per tested contrast (26 cell types, IPF vs Control). padj = 0 is replaced by the smallest
# non-zero padj before −log10; genes not tested in a contrast get logFC 0, padj 1, lg10p 0.

# %%
bcols = biologic_dge_columns(DGE_DIR, PROJECT_ID, BIO["site_url"], W["max_colname"])
bcols.to_csv(BWORK / "biologic_dge_columns.csv", index=False)
res = pd.read_csv(DGE_DIR / "dge_results_long_annotated.csv")
print(res.columns.tolist()[:12])
wide = None
for r in bcols.itertuples(index=False):
    d = res[res.contrast == r.contrast][["gene", "logFC", "padj"]].dropna(subset=["logFC"]).copy()
    pmin = d.loc[d.padj > 0, "padj"].min()
    d["padj"] = d["padj"].fillna(1.0).clip(lower=pmin)
    d["lg10p"] = -np.log10(d["padj"])
    d = d.rename(columns={"logFC": r.logFC, "padj": r.padj, "lg10p": r.lg10p})
    wide = d if wide is None else wide.merge(d, on="gene", how="outer")
for r in bcols.itertuples(index=False):
    wide[r.logFC] = wide[r.logFC].fillna(0); wide[r.padj] = wide[r.padj].fillna(1); wide[r.lg10p] = wide[r.lg10p].fillna(0)
# MA x axis: mean log expression of the cells of the two groups of each contrast (celltype_col of contrasts.csv; legacy
# fibroblast sub-type contrasts use the GSE135893 author labels), log1p(mean(expm1(lognorm))) = Seurat AggregateExpression
import scipy.sparse as sp
adata, _ = load_input(design, ROOT, force=DGE_MODE)   # cells of the object the DGE was computed on
con = pd.read_csv(DGE_DIR / "contrasts.csv").set_index("contrast")
X = adata.layers["lognorm"]; X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
E = X.copy(); E.data = np.expm1(E.data)
ma = pd.DataFrame({"gene": adata.var_names.astype(str)})
for r in bcols.itertuples(index=False):
    c = con.loc[r.contrast]; m = np.zeros(adata.n_obs, bool)
    for grp in (c.group_a, c.group_b):
        ct, dx = grp.split("|")
        m |= ((adata.obs[c.celltype_col].astype(str) == ct) & (adata.obs.meta_Diagnosis.astype(str) == dx)).values
    ma[r.ma] = np.log1p(np.asarray(E[m].mean(axis=0)).ravel())
    print(f"{r.db_name}: {m.sum()} cells ({c.celltype_col})")
del adata, E, X
wide = wide.merge(ma, on="gene", how="left")
wide[bcols.ma.tolist()] = wide[bcols.ma.tolist()].fillna(0)
DGE_CSV = str(BWORK / "biologic_dge_table.csv"); wide.to_csv(DGE_CSV, index=False)
print(f"{len(bcols)} contrasts, {wide.shape[0]:,} genes, {wide.shape[1] - 1} DGE columns")
print(bcols[["index", "contrast", "db_name"]].to_string(index=False))

# %% [markdown]
# ## 2 · Obio object
#
# Parameters as in the original `IPF` object (lab `Literature`, lab category table `sc_lab_categories`, database
# `sc_data`, human Ensembl release 89 annotation, gene id column `hgnc_symbol`); title and description from the design
# file. Table names are set by `setDataBaseParameters` from the project id.

# %%
TITLE, SUBTITLE, DESCRIPTION = BIO["title"], BIO["subtitle"], BIO["description"]
LABNAME, LABCAT, DATA_DB, REF_DB = BIO["lab_name"], BIO["lab_categories_table"], BIO["data_db"], BIO["ref_cat_db"]
DB_HOST, DB_PORT, DB_USER, PW_FILE = BIO["db_host"], int(BIO["db_port"]), BIO["db_user"], BIO["db_password_file"]
SPECIES, RELEASE = BIO["species"], BIO["release"]
REF_NAMES, REF_TABLES = list(BIO["reference_tables"].keys()), list(BIO["reference_tables"].values())

# %%
%%R -i RDS_CLEAN,PROJECT_ID,TITLE,SUBTITLE,DESCRIPTION,LABNAME,LABCAT,DATA_DB,REF_DB,DB_HOST,DB_PORT,DB_USER,PW_FILE,SPECIES,RELEASE,WORK_DIR,ROOT_DIR,HTML_DIR,REF_NAMES,REF_TABLES
suppressMessages({library(Seurat); library(dplyr); library(biologicSeqTools2)})
options(future.globals.maxSize = 14 * 1024^3)
OsC <- readRDS(RDS_CLEAN)
db.pwd <- as.vector(read.delim(PW_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
dbDetailList <- list(primDataDB = DATA_DB, ref.cat.db = REF_DB, db.user = DB_USER, host = DB_HOST, port = as.integer(DB_PORT))
projectDetailList <- list(folder = ROOT_DIR, lab.categories.table = LABCAT, experiment.type = "sc_rna_seq", species = SPECIES,
  release = RELEASE, project_id = PROJECT_ID, labname = LABNAME, count.table.headline = "lg10 Expr for all Samples",
  count.table.sidelabel = "lg10 Expr", heamap.headline.text = "Heatmap: Row-averaged Expr")
sampleNames <- sort(unique(OsC$sampleName))
refList <- setNames(as.list(unlist(REF_TABLES)), unlist(REF_NAMES))
Obio <- new("bioLOGIC",
  clusterSigEnrichmentList = list("Cell Type Signatures" = "cibersort_L22", "GO-MF" = "mysigdb_c5_MF",
    "Pathways" = "mysigdb_c2_1329_canonical_pathways", "Hallmarks" = "mysigdb_h_hallmarks"),
  documentationParams = list(title = TITLE, subtitle = SUBTITLE, abstract = DESCRIPTION),
  dbDetailList = dbDetailList, projectDetailList = projectDetailList,
  sampleDetailList = setNames(lapply(sampleNames, function(s) list(type = "scRNAseq_10X")), sampleNames),
  referenceTableList = refList,
  scDetailList = list(scIntegrationMethod = "scANVI", primReduction = "umap"),
  parameterList = c(projectDetailList[c("lab.categories.table", "folder", "experiment.type", "species", "release", "project_id",
      "labname", "count.table.headline", "count.table.sidelabel", "heamap.headline.text")],
    list(db.user = DB_USER, host = DB_HOST, scIntegrationMethod = "scANVI", singleCellPercExpressedMinCutOff = 2,
         localWorkDir = WORK_DIR, workdir = WORK_DIR, html_local = HTML_DIR, html_local_dir = HTML_DIR)))
Obio <- setMountingPoint(Obio); Obio <- setAnalysisPaths(Obio)
Obio <- setCrickGenomeAndGeneNameTable(Obio); Obio <- setDataBaseParameters(Obio)
for (x in c("geneIDcolumn", "rnaseqdbTableName", "PCAdbTableName", "cat.ref.db.table")) cat(x, ":", Obio@parameterList[[x]], "\n")
stopifnot(all(startsWith(c(Obio@parameterList$rnaseqdbTableName, Obio@parameterList$PCAdbTableName, Obio@parameterList$cat.ref.db.table), paste0(PROJECT_ID, "_"))))

# %% [markdown]
# ## 3 · Average expression (template 06)
#
# Aggregated (pseudobulk, log-normalised) expression for all cells, per cell type and per sample; per cell type x sample
# only if that gives at most 100 columns (template rule; here 38 x 79, so per cell type is used).

# %%
%%R
avg_by <- function(obj, ident) {
  Idents(obj) <- ident
  ca <- AggregateExpression(obj, return.seurat = TRUE, verbose = FALSE)
  df <- data.frame(ca@assays$RNA$data, check.names = TRUE)
  df <- df[, sort(names(df)), drop = FALSE]; df[["gene"]] <- rownames(df)
  names(df) <- gsub("\\.", "_", names(df)); df
}
OsC$all <- "all"; OsC@meta.data[1:2, "all"] <- "fix"
dfAll <- avg_by(OsC, "all"); dfAll$fix <- NULL; OsC$all <- "all"
Obio@dataTableList[["dfAvglg10ExprAll"]] <- dfAll
Obio@dataTableList[["dfAvglg10ExprPerCluster"]] <- avg_by(OsC, "clusterName")
Obio@dataTableList[["dfAvglg10ExprBySample"]] <- avg_by(OsC, "sampleName")
n_cs <- length(unique(paste(OsC$clusterName, OsC$sampleName)))
if (n_cs <= 100) {
  OsC$cluster_sample <- paste0(OsC$clusterName, "_", OsC$sampleName)
  Obio@dataTableList[["dfAvglg10ExprByClusterBySample"]] <- avg_by(OsC, "cluster_sample"); OsC$cluster_sample <- NULL
} else Obio@dataTableList[["dfAvglg10ExprByClusterBySample"]] <- Obio@dataTableList[["dfAvglg10ExprPerCluster"]]
OsC <- FindVariableFeatures(OsC, nfeatures = 2000, verbose = FALSE)
Obio@dataTableList$referenceList <- list(integrated_top2000var = VariableFeatures(OsC))
print(sapply(Obio@dataTableList[c("dfAvglg10ExprAll", "dfAvglg10ExprPerCluster", "dfAvglg10ExprBySample")], dim))

# %% [markdown]
# ## 4 · Cell table `IPF_PCA`

# %%
%%R
dfdbTable <- OsC@meta.data
dfdbTable[["sample_group"]] <- dfdbTable$clusterName
dfdbTable[["sample_group_colors"]] <- dfdbTable$clusterColor
pos <- grep("integrated_|snn_", names(dfdbTable)); if (length(pos) > 0) dfdbTable <- dfdbTable[, -pos]
names(dfdbTable) <- gsub("\\.", "_", names(dfdbTable)); dfdbTable <- dfdbTable[, !duplicated(names(dfdbTable))]
stopifnot(Obio@parameterList$PCAdbTableName == paste0(PROJECT_ID, "_PCA"))
upload.datatable.to.database(host = Obio@dbDetailList$host, port = Obio@dbDetailList$port, user = Obio@dbDetailList$db.user,
  password = db.pwd, prim.data.db = Obio@dbDetailList$primDataDB, dbTableName = Obio@parameterList$PCAdbTableName,
  df.data = dfdbTable, db.col.parameter.list = inferDBcategories(dfdbTable), new.table = TRUE)
killDbConnections()
cat("uploaded", nrow(dfdbTable), "rows x", ncol(dfdbTable), "columns to", Obio@parameterList$PCAdbTableName, "\n")

# %% [markdown]
# ## 5 · Gene table `IPF_sc_rna_seq_table` with the DGE columns

# %%
%%R -i DGE_CSV
Obio <- addGeneAnnotation(Obio)
dfAnno <- Obio@dfGeneAnnotation; col <- Obio@parameterList$geneIDcolumn
join_gene <- function(a, b, bcol = "gene") { a <- dplyr::full_join(a, b, by = setNames(bcol, col)); a[is.na(a)] <- 0; a }
dfNormCounts <- Obio@dataTableList$dfAvglg10ExprPerCluster
names(dfNormCounts) <- paste0("norm_counts_Avg_log10_Expr_", names(dfNormCounts))
names(dfNormCounts) <- gsub("norm_counts_Avg_log10_Expr_gene", "gene", names(dfNormCounts))
dfAnno <- unique(dfAnno[dfAnno[, col] %in% unique(dfNormCounts$gene), ])
database.table <- join_gene(dfAnno, dfNormCounts)
## log2 ratio to the row average (heatmap precursor)
dflg2Avg <- Obio@dataTableList$dfAvglg10ExprPerCluster; row.names(dflg2Avg) <- dflg2Avg$gene; dflg2Avg$gene <- NULL
dflg2Avg <- dflg2Avg[apply(dflg2Avg, 1, mean) != 0, ]
dflg2Avg <- data.frame(t(apply(dflg2Avg, 1, function(x) log2(x / mean(x))))); dflg2Avg[dflg2Avg == -Inf] <- 0
names(dflg2Avg) <- paste0("Avg_log10_Expr_Sc_", names(dflg2Avg)); dflg2Avg[["gene"]] <- row.names(dflg2Avg)
database.table <- join_gene(database.table, dflg2Avg)
## percent of cells expressing each gene
mat <- OsC[["RNA"]]$data
dfPerc <- data.frame(gene = rownames(mat), count_cut_off = round(Matrix::rowSums(mat > 0) / ncol(mat) * 100, 1))
database.table <- dplyr::full_join(database.table, dfPerc, by = setNames("gene", col))
## additional plotting columns: all cells, per sample
for (nm in c("dfAvglg10ExprAll", "dfAvglg10ExprBySample")) {
  dfAdd <- Obio@dataTableList[[nm]]
  names(dfAdd) <- paste0("add_counts_Avg_log10_Expr_", names(dfAdd))
  names(dfAdd) <- gsub("add_counts_Avg_log10_Expr_gene", "gene", names(dfAdd))
  database.table <- join_gene(database.table, dfAdd)
}
## DGE: contrast_<i>_logFC_/padj_/lg10p_ + add_MA_cts_MA_Avg_ (mean log expression of the contrast's cell type)
dge <- as.data.frame(data.table::fread(DGE_CSV, sep = ","))
bc <- as.data.frame(data.table::fread(file.path(dirname(DGE_CSV), "biologic_dge_columns.csv"), sep = ","))
stopifnot(all(bc$ma %in% names(dge)))      # MA columns computed per contrast in python (section 1)
dge[is.na(dge)] <- 0
padj_cols <- grep("_padj_", names(dge), value = TRUE)
database.table <- dplyr::left_join(database.table, dge, by = setNames("gene", col))
for (p in padj_cols) database.table[[p]][is.na(database.table[[p]])] <- 1
database.table[is.na(database.table)] <- 0
database.table[["contrast_X_logFC_Expressed_in_N_Percent_Cells"]] <- database.table$count_cut_off
database.table[["logFC_cut_off"]] <- 0
logCO <- as.vector(Obio@dataTableList$referenceList$integrated_top2000var)
logCO <- logCO[logCO %in% database.table[database.table$count_cut_off > Obio@parameterList$singleCellPercExpressedMinCutOff, col]]
database.table[database.table[, col] %in% logCO, "logFC_cut_off"] <- 1
database.table <- database.table[database.table[, col] != 0 & database.table[, col] != "", ]
Obio@databaseTable <- datatable.to.website.ptm(df.data = database.table, gene.id.column = col, heatmap.genes = "",
  n.cluster.genes = 2000, count.data = FALSE, logFC.cut.off = 1, selector4heatmap.cols = "Avg_log10_Expr_Sc",
  heatmap.preprocessing = "none", hm.cut.off = 3, n.hm.cluster = 10, count.cut.off.filter = 0)
rmVec <- grep("^Avg_log10_Expr_Sc_", names(Obio@databaseTable)); if (length(rmVec) > 0) Obio@databaseTable <- Obio@databaseTable[, -rmVec]
Obio@databaseTable$Gene_description <- NULL
dbt <- names(Obio@databaseTable)
cat("gene table:", nrow(Obio@databaseTable), "genes x", length(dbt), "columns;",
    length(grep("^contrast_[0-9]+_logFC_", dbt)), "logFC,", length(grep("^contrast_[0-9]+_lg10p_", dbt)), "lg10p,",
    length(grep("^add_MA_cts_MA_Avg_", dbt)), "MA columns; longest name", max(nchar(dbt)), "\n")
stopifnot(all(c(bc$logFC, bc$padj, bc$lg10p, bc$ma) %in% dbt), max(nchar(dbt)) <= 64)

# %%
%%R
stopifnot(Obio@parameterList$rnaseqdbTableName == paste0(PROJECT_ID, "_sc_rna_seq_table"))
upload.datatable.to.database(host = Obio@dbDetailList$host, port = Obio@dbDetailList$port, user = Obio@dbDetailList$db.user,
  password = db.pwd, prim.data.db = Obio@dbDetailList$primDataDB, dbTableName = Obio@parameterList$rnaseqdbTableName,
  df.data = Obio@databaseTable, db.col.parameter.list = inferDBcategories(Obio@databaseTable), new.table = TRUE,
  cols2Index = c(Obio@parameterList$geneIDcolumn))
killDbConnections()

# %% [markdown]
# ## 6 · Category table `IPF_cat_reference_db_table`

# %%
%%R
queryGS <- Obio@parameterList$geneIDcolumn
refList <- Obio@referenceTableList
refList[[paste0(Obio@parameterList$labname, " Lab")]] <- Obio@parameterList$lab.categories.table
relevant.genes <- as.vector(unique(Obio@databaseTable[Obio@databaseTable$cluster_order, queryGS]))
cat("relevant genes:", length(relevant.genes), "\n")
df.db.table <- NULL
for (i in seq_along(refList)) {
  df.ref <- try(import.db.table.from.db(dbname = Obio@dbDetailList$ref.cat.db, dbtable = refList[[i]], user = Obio@dbDetailList$db.user,
    password = db.pwd, host = Obio@dbDetailList$host, port = Obio@dbDetailList$port), silent = TRUE)
  if (inherits(df.ref, "try-error") || is.null(df.ref) || nrow(df.ref) == 0) { cat(names(refList)[i], ": table not available - skipped\n"); next }
  temPos <- grep("temp_", df.ref$cat_type); if (length(temPos) > 0) df.ref <- df.ref[-temPos, ]
  df.temp <- add2labCatSelectionDBtable(df.ref = df.ref, cat_group_name = names(refList)[i],
    reference.gene.vector = relevant.genes, ref.gene.vec.id = queryGS, cat_views = NA)
  df.db.table <- if (is.null(df.db.table)) df.temp else rbind(df.temp, df.db.table)
  cat(names(refList)[i], ":", nrow(df.temp), "categories\n")
}
stopifnot(Obio@parameterList$cat.ref.db.table == paste0(PROJECT_ID, "_cat_reference_db_table"))
upload.datatable.to.database(host = Obio@dbDetailList$host, port = Obio@dbDetailList$port, user = Obio@dbDetailList$db.user,
  password = db.pwd, prim.data.db = Obio@dbDetailList$primDataDB, dbTableName = Obio@parameterList$cat.ref.db.table,
  df.data = df.db.table, db.col.parameter.list = inferDBcategories(df.db.table), new.table = TRUE, cols2Index = c("cat_id"))
killDbConnections()

# %% [markdown]
# ## 7 · Website settings JSON
#
# Default 2D scatterplot: volcano plot of the default contrast (design `biologic.website.default_contrast`). All DGE
# columns (`_logFC_`, `_lg10p_`, `_padj_`), the MA columns (`add_MA_cts_`) and the expression columns are selectable
# plot axes; VennView sliders use the `contrast_` columns.

# %%
dflt = bcols.set_index("contrast").loc[W["default_contrast"]]
DEFAULT_X, DEFAULT_Y = dflt.logFC, dflt.lg10p
print(DEFAULT_X, DEFAULT_Y)

# %%
%%R -i SETTINGS_JSON,DEFAULT_X,DEFAULT_Y
dbt <- names(Obio@databaseTable)
sample.order <- dbt[grep("norm_counts_", dbt)]
lg2Avg.order <- dbt[grep("lg2_avg", dbt)]
Obio@databaseTable <- Obio@databaseTable[, c(dbt[!(dbt %in% c(sample.order, lg2Avg.order))], sample.order, lg2Avg.order)]
clCol <- unique(OsC@meta.data[, c("clusterName", "clusterColor")])
key <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x))
clCol <- setNames(clCol$clusterColor, key(clCol$clusterName))
sample.colors <- unname(clCol[key(gsub("^norm_counts_Avg_log10_Expr_", "", sample.order))]); sample.colors[is.na(sample.colors)] <- "#707173"
dbt <- names(Obio@databaseTable)
stopifnot(DEFAULT_X %in% dbt, DEFAULT_Y %in% dbt)
plotSelection <- unique(c(DEFAULT_X, DEFAULT_Y, dbt[grep("_logFC_", dbt)], dbt[grep("_lg10p_", dbt)], dbt[grep("_padj_", dbt)],
  dbt[grep("add_MA_cts_", dbt)], sort(dbt[grep("Avg_log10_Expr", dbt)]), dbt[grep("add_counts", dbt)], dbt[grep("norm_counts", dbt)]))
defaultVennSel <- c(dbt[grep("contrast_", dbt)], dbt[grep("add_venn_", dbt)])
defaultVennSel <- defaultVennSel[!grepl("contrast_P_|_lg2BaseMean_|_padj_LRT_|_lg10p_|_stat_|pValueCor_", defaultVennSel)]
projectJSON <- createSettingsJSON(obj = Obio, df.data = Obio@databaseTable, defaultXcolName = DEFAULT_X, defaultYcolName = DEFAULT_Y,
  primDataTable = Obio@parameterList$rnaseqdbTableName, pcaDbTable = Obio@parameterList$PCAdbTableName,
  sample.order = sample.order, heatmapSampleOrder = "", sample.names = "", count.sample.colors = sample.colors, ptm.colum = "",
  count.table.headline = Obio@parameterList$count.table.headline, count.table.sidelabel = Obio@parameterList$count.table.sidelabel,
  venn.slider.selector.strings = defaultVennSel, plot.selection.strings = plotSelection, upper_heatmap_limit = 3,
  lower_heatmap_limit = -3, heamap.headline.text = Obio@parameterList$heamap.headline.text,
  project_id = Obio@parameterList$project_id, publicDataset = FALSE)
projectJSONstring <- gsub(" ", "", gsub("[\n]", "", toString(projectJSON)))
writeLines(projectJSONstring, SETTINGS_JSON)
j <- jsonlite::fromJSON(projectJSONstring)
cat("settings JSON:", nchar(projectJSONstring), "characters\n"); print(j[c("data_db_name", "rnaseq_db_table", "pca", "primary_gene_symbol")])

# %% [markdown]
# ## 8 · Save the Obio object
#
# Written to the module work folder and to the house location `data/biologic_active_object/IPF.bioLOGIC.Robj`; the old
# object there is kept once as `IPF.bioLOGIC.Robj_bak<stamp>`.

# %%
import shutil
bak = OBIO_ACTIVE.with_name(OBIO_ACTIVE.name + f"_bak{STAMP}")
if OBIO_ACTIVE.exists() and not bak.exists():
    shutil.copy2(OBIO_ACTIVE, bak); print("old Obio kept as", bak.name)
OBIO_ACTIVE.parent.mkdir(parents=True, exist_ok=True); OBIO_ACTIVE_S = str(OBIO_ACTIVE)

# %%
%%R -i OBIO_FN,OBIO_ACTIVE_S
rm(db.pwd)
save(Obio, file = OBIO_FN); file.copy(OBIO_FN, OBIO_ACTIVE_S, overwrite = TRUE)
cat("Obio saved:", OBIO_FN, round(file.size(OBIO_FN) / 1e6, 1), "MB\n")
